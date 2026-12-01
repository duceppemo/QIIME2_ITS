"""How many `classify-sklearn` workers fit in the memory there is.

Taxonomy classification is the one step whose memory grows with the thread
count: the classifier is loaded once, shared with the workers, and each
worker then makes working copies of its own. Asking for as many workers as
there are threads is what a run did until now, and on a machine with many
cores and less memory to match the step is killed -- after the hours of
ITSxpress and DADA2 before it.

The numbers below are an estimate, fitted to measurements and rounded up;
they are not a guarantee. Measured on QIIME2 2026.7 with a full UNITE
classifier (11.9 GB once unpacked) and 8752 sequences, as the step's peak of
memory that cannot be reclaimed (GB of 2^30 bytes, here and in what the
user is told):

    workers       1     2     8    20    40
    measured     51    60    75   133   230    (191 in another run of 40)
    estimate     56    70   104   175   293

One worker is not much cheaper than two: without workers the whole
classification happens at once in the one process.

What the estimate takes for granted: a naive-Bayes classifier built with
q2-feature-classifier's default feature extraction (see _FEATURES), which
is what the qiime2-its-train-* commands and the pre-trained classifiers
are. For another kind it can be far off, in either direction.

Whoever knows better than the estimate says so with --classifier-jobs.
"""
import math
import tempfile
import zipfile
from pathlib import Path

# The classifier a .qza holds, as q2-feature-classifier stores it.
_PIPELINE_MEMBER = 'data/sklearn_pipeline.tar'
_SEQUENCES_MEMBER = 'data/dna-sequences.fasta'

# A naive-Bayes classifier is, to within a percent, two tables of one float64
# per (taxon, k-mer feature), and q2-feature-classifier hashes k-mers into
# 8192 features. So a table is half the classifier, and one row of
# probabilities -- one float64 per taxon, what classifying one sequence
# takes -- is 1/8192 of a table.
_TABLES = 2
_FEATURES = 8192

# q2-feature-classifier hands each worker the sequences in batches of
# (sequences / workers), and never more than this many.
_LARGEST_BATCH = 20000

# Copies of the probabilities held at the same moment: by one process
# (measured), and by workers with small batches (fitted to what was measured).
_COPIES_AT_ONCE = 7
_COPIES_STAGGERED = 5

# The share of the available memory the step may be planned into. The
# estimate is some 10% over what was measured with one or two workers, the
# measurements themselves vary by as much from run to run, and the machine
# is rarely doing nothing else.
_USABLE = 0.9

# cgroup v1 writes "no limit" as the largest page-aligned 64-bit number.
_NO_LIMIT = 1 << 60

GB = 1024 ** 3


def classifier_size(classifier_qza):
    """Bytes the classifier in `classifier_qza` takes once loaded, or None
    if the file is not a classifier artifact this knows how to read. Read
    from the zip directory: nothing is unpacked."""
    return _member_size(classifier_qza, _PIPELINE_MEMBER)


def count_sequences(sequences_qza):
    """Number of sequences in a FeatureData[Sequence] artifact, or None."""
    try:
        with zipfile.ZipFile(sequences_qza) as archive:
            name = _find_member(archive, _SEQUENCES_MEMBER)
            if name is None:
                return None
            with archive.open(name) as fasta:
                return sum(1 for line in fasta if line.startswith(b'>'))
    except (OSError, zipfile.BadZipFile):
        return None


def estimate(n_jobs, classifier_bytes, n_sequences, temp_in_memory=False):
    """Bytes of memory `n_jobs` workers are expected to need, at most.

    `temp_in_memory`: the temporary folder is a tmpfs (see
    temp_is_in_memory()), where the classifier QIIME2 unpacks to read it
    takes memory too.
    """
    return _estimate(n_jobs, classifier_bytes, n_sequences) + (classifier_bytes if temp_in_memory else 0)


def _estimate(n_jobs, classifier_bytes, n_sequences):
    n_jobs = max(n_jobs, 1)
    table = classifier_bytes / _TABLES
    # One row per sequence being classified at that moment. The sequences
    # are split between the workers, so this does not grow with their
    # number until the batches reach their largest size.
    probabilities = min(n_sequences, n_jobs * _LARGEST_BATCH) * table / _FEATURES
    if n_jobs == 1:
        # One process: the classifier, and the probabilities with every
        # copy made while they are normalised, all at the same moment.
        return int(classifier_bytes + _COPIES_AT_ONCE * probabilities)
    # The classifier in the parent and the copy the workers share; a working
    # copy of a table per worker; and the probabilities. With the small
    # batches of the measurements the workers were not all holding every
    # copy of theirs at the same moment (5 of the 7 fit what was measured).
    # Nothing was measured with batches of the largest size, where each
    # worker is at its peak for as long as the single process is: all 7 are
    # counted there, and in proportion in between.
    batch = min(math.ceil(n_sequences / n_jobs), _LARGEST_BATCH)
    copies = _COPIES_STAGGERED + (_COPIES_AT_ONCE - _COPIES_STAGGERED) * batch / _LARGEST_BATCH
    return int(2 * classifier_bytes + copies * probabilities + n_jobs * table)


def available_memory(proc='/proc', cgroup_root='/sys/fs/cgroup'):
    """Bytes of memory a new process can expect to get, or None where that
    cannot be told (anything but Linux).

    The smaller of what the kernel calls available and what is left under
    the memory limit of the cgroup this process is in (v1 or v2) -- inside
    a container or a batch job, the machine's memory is not what the job
    may use.
    """
    limits = [_meminfo_available(Path(proc) / 'meminfo'), _cgroup_headroom(Path(proc), Path(cgroup_root))]
    limits = [limit for limit in limits if limit is not None]
    return min(limits) if limits else None


def temp_is_in_memory(folder=None, mounts='/proc/mounts'):
    """Whether `folder` (default: where temporary files go, which is where
    QIIME2 unpacks an artifact to read it) is on a tmpfs: /tmp is one on
    Fedora, on Debian 13 and on many cluster nodes, and what is written
    there is memory, not disk."""
    try:
        folder = Path(folder if folder is not None else tempfile.gettempdir()).resolve()
        filesystem, longest = None, -1
        for line in _text(Path(mounts)).splitlines():
            fields = line.split()
            if len(fields) < 3:
                continue
            mount_point = Path(fields[1].replace('\\040', ' '))
            # >=: of two filesystems mounted on the same folder, the one in
            # effect is the one mounted last, which is listed last.
            if (mount_point == folder or mount_point in folder.parents) and len(mount_point.parts) >= longest:
                filesystem, longest = fields[2], len(mount_point.parts)
        return filesystem == 'tmpfs'
    except (OSError, ValueError):
        return False


def fit_jobs(requested, classifier_qza, sequences_qza, available=None, temp_in_memory=None):
    """The number of workers to classify with: `requested`, or fewer if the
    estimate for `requested` is more than can be counted on -- nine tenths
    of the memory available.

    Returns (n_jobs, note): `note` is what to tell the user when the number
    was lowered, or when no number of workers fits (the step is then run
    with the number that needs least, and may run out of memory); None
    otherwise. With nothing to estimate from (an unreadable classifier, no
    way to tell the available memory), `requested` is returned as is.
    """
    classifier_bytes = classifier_size(classifier_qza)
    n_sequences = count_sequences(sequences_qza)
    if available is None:
        available = available_memory()
    if requested < 1 or not classifier_bytes or n_sequences is None or available is None:
        return requested, None
    if temp_in_memory is None:
        temp_in_memory = temp_is_in_memory()

    def needed(n_jobs):
        return estimate(n_jobs, classifier_bytes, n_sequences, temp_in_memory)

    usable = _USABLE * available
    if needed(requested) <= usable:
        return requested, None

    # The most workers that fit; if none does, the number that needs least
    # (not always one: with enough sequences, one process holding them all
    # at once is estimated above two that share them).
    fitting = [n_jobs for n_jobs in range(requested, 0, -1) if needed(n_jobs) <= usable]
    n_jobs = fitting[0] if fitting else min(range(1, requested + 1), key=needed)

    def workers(count):
        return f'{count} worker{"" if count == 1 else "s"}'

    # What the estimates were compared with, said: "needs 293 GB, 300 GB is
    # available, so fewer workers" reads as a mistake.
    counted_on = f'{_gb(available)} is available, of which {_gb(usable)} is counted on'
    if n_jobs < requested:
        note = (f'Taxonomy classification: {workers(n_jobs)} instead of the {requested} that -t allows. With '
                f'this classifier {workers(requested)} are estimated to need {_gb(needed(requested))} of '
                f'memory; {counted_on}, and {workers(n_jobs)} {"is" if n_jobs == 1 else "are"} estimated at '
                f'{_gb(needed(n_jobs))}.')
    else:
        note = (f'Taxonomy classification: {workers(n_jobs)}, estimated to need {_gb(needed(n_jobs))} of memory '
                f'with this classifier; {counted_on}.')
    if not fitting:
        note += (' That is more than can be counted on: the step may run out of memory. A classifier built '
                 'from fewer taxa needs less.')
    return n_jobs, note + ' --classifier-jobs sets the number yourself.'


def _text(path):
    """A /proc or cgroup file, whatever bytes a mount point or a cgroup
    name in it is made of: an estimate must not be what fails on them."""
    return path.read_text(encoding='utf-8', errors='replace')


def _gb(n_bytes):
    return f'{n_bytes / GB:.0f} GB'


def _find_member(archive, suffix):
    """A .qza is a zip of <uuid>/...: the member whose path under the uuid
    folder is `suffix`."""
    for name in archive.namelist():
        if name.partition('/')[2] == suffix:
            return name
    return None


def _member_size(qza, suffix):
    try:
        with zipfile.ZipFile(qza) as archive:
            name = _find_member(archive, suffix)
            return archive.getinfo(name).file_size if name is not None else None
    except (OSError, zipfile.BadZipFile):
        return None


def _meminfo_available(meminfo):
    try:
        for line in _text(meminfo).splitlines():
            if line.startswith('MemAvailable:'):
                return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    return None


def _cgroup_headroom(proc, cgroup_root):
    """What is left under the tightest memory limit between this process's
    cgroup and the root, or None if there is no limit. Both cgroup v2 (one
    hierarchy) and v1 (a hierarchy for memory, still the default on RHEL 8
    and older cluster nodes) are read."""
    try:
        entries = [entry.split(':', 2) for entry in _text(proc / 'self' / 'cgroup').splitlines()]
    except (OSError, ValueError):
        return None
    headroom = None
    for entry in entries:
        if len(entry) != 3:
            continue
        _hierarchy, controllers, relative = entry
        if controllers == '':
            root, left = cgroup_root, _cgroup_v2_left
        elif 'memory' in controllers.split(','):
            root, left = cgroup_root / 'memory', _cgroup_v1_left
        else:
            continue
        folder = root / relative.lstrip('/')
        while True:
            here = left(folder)
            if here is not None:
                headroom = here if headroom is None else min(headroom, here)
            if folder == root or root not in folder.parents:
                break
            folder = folder.parent
    return headroom


def _read_int(path):
    """The number in a cgroup file; None for "max", a missing file or a
    limit so large that it is none."""
    try:
        text = _text(path).strip()
        value = None if text == 'max' else int(text)
    except (OSError, ValueError):
        return None
    return None if value is None or value >= _NO_LIMIT else value


def _stat(path):
    try:
        return {key: int(value) for key, value in (line.split() for line in _text(path).splitlines())}
    except (OSError, ValueError):
        return {}


def _cgroup_v2_left(folder):
    # memory.high is a limit too: above it the cgroup is not killed but
    # throttled into reclaiming, which for this step comes to the same.
    limits = [limit for limit in (_read_int(folder / 'memory.max'), _read_int(folder / 'memory.high'))
              if limit is not None]
    used = _read_int(folder / 'memory.current')
    if not limits or used is None:
        return None
    stat = _stat(folder / 'memory.stat')
    # The page cache counts as used, and is given back when asked for.
    return max(min(limits) - used + stat.get('inactive_file', 0) + stat.get('active_file', 0), 0)


def _cgroup_v1_left(folder):
    limit = _read_int(folder / 'memory.limit_in_bytes')
    used = _read_int(folder / 'memory.usage_in_bytes')
    if limit is None or used is None:
        return None
    stat = _stat(folder / 'memory.stat')
    return max(limit - used + stat.get('total_inactive_file', 0) + stat.get('total_active_file', 0), 0)
