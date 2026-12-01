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
    estimate     56    68   103   175   293

One worker is not much cheaper than two: without workers the whole
classification happens at once in the one process.

Whoever knows better than the estimate says so with --classifier-jobs.
"""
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


def estimate(n_jobs, classifier_bytes, n_sequences):
    """Bytes of memory `n_jobs` workers are expected to need, at most."""
    n_jobs = max(n_jobs, 1)
    table = classifier_bytes / _TABLES
    # One row per sequence being classified at that moment. The sequences
    # are split between the workers, so this does not grow with their
    # number until the batches reach their largest size.
    probabilities = min(n_sequences, n_jobs * _LARGEST_BATCH) * table / _FEATURES
    if n_jobs == 1:
        # One process: the classifier, and the probabilities with every
        # copy made while they are normalised, all at the same moment.
        return int(classifier_bytes + 7 * probabilities)
    # The classifier in the parent and the copy the workers share; the
    # probabilities, whose copies the workers do not all hold at the same
    # moment; and a working copy of a table per worker.
    return int(2 * classifier_bytes + 5 * probabilities + n_jobs * table)


def available_memory(proc='/proc', cgroup_root='/sys/fs/cgroup'):
    """Bytes of memory a new process can expect to get, or None where that
    cannot be told (anything but Linux).

    The smaller of what the kernel calls available and what is left under
    the memory limit of the cgroup this process is in -- inside a container
    or a batch job, the machine's memory is not what the job may use.
    """
    limits = [_meminfo_available(Path(proc) / 'meminfo'), _cgroup_headroom(Path(proc), Path(cgroup_root))]
    limits = [limit for limit in limits if limit is not None]
    return min(limits) if limits else None


def fit_jobs(requested, classifier_qza, sequences_qza, available=None):
    """The number of workers to classify with: `requested`, or fewer if the
    estimate for `requested` is more than the memory available.

    Returns (n_jobs, note): `note` is what to tell the user when the number
    was lowered, or when even one worker looks like too much; None
    otherwise. With nothing to estimate from (an unreadable classifier, no
    way to tell the available memory), `requested` is returned as is.
    """
    classifier_bytes = classifier_size(classifier_qza)
    n_sequences = count_sequences(sequences_qza)
    if available is None:
        available = available_memory()
    if requested <= 1 or not classifier_bytes or n_sequences is None or available is None:
        return requested, None
    if estimate(requested, classifier_bytes, n_sequences) <= available:
        return requested, None

    n_jobs = requested
    while n_jobs > 1 and estimate(n_jobs, classifier_bytes, n_sequences) > available:
        n_jobs -= 1
    needed = estimate(n_jobs, classifier_bytes, n_sequences)
    note = (f'Taxonomy classification: {n_jobs} worker{"s" if n_jobs > 1 else ""} instead of the {requested} '
            f'that -t allows. With this classifier {requested} workers are estimated to need '
            f'{_gb(estimate(requested, classifier_bytes, n_sequences))} of memory, and {_gb(available)} is '
            f'available; {n_jobs} need{"s" if n_jobs == 1 else ""} about {_gb(needed)}.')
    if needed > available:
        note += ' That is still more than is available: the step may run out of memory.'
    note += ' --classifier-jobs sets the number yourself.'
    return n_jobs, note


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
        for line in meminfo.read_text().splitlines():
            if line.startswith('MemAvailable:'):
                return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    return None


def _cgroup_headroom(proc, cgroup_root):
    """What is left under the tightest memory.max between this process's
    cgroup and the root (cgroup v2), or None if there is no limit."""
    try:
        entries = (proc / 'self' / 'cgroup').read_text().splitlines()
    except OSError:
        return None
    relative = next((entry[3:] for entry in entries if entry.startswith('0::')), None)
    if relative is None:
        return None
    headroom = None
    folder = cgroup_root / relative.lstrip('/')
    while True:
        left = _cgroup_left(folder)
        if left is not None:
            headroom = left if headroom is None else min(headroom, left)
        if folder == cgroup_root or cgroup_root not in folder.parents:
            return headroom
        folder = folder.parent


def _cgroup_left(folder):
    try:
        limit = (folder / 'memory.max').read_text().strip()
        if limit == 'max':
            return None
        used = int((folder / 'memory.current').read_text())
        stat = dict(line.split() for line in (folder / 'memory.stat').read_text().splitlines())
        # The page cache counts as used, and is given back when asked for.
        reclaimable = int(stat.get('inactive_file', 0)) + int(stat.get('active_file', 0))
        return max(int(limit) - used + reclaimable, 0)
    except (OSError, ValueError):
        return None
