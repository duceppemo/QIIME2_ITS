"""ITS extraction with the standalone `itsxpress` command (ITSxpress >= 2.0),
one sample per process and several samples at a time.

ITSxpress is also a QIIME2 plugin (`qiime itsxpress`), and the plugin is what
the pipeline used through 0.4.1: one call on the imported reads, which then
trims the samples one after the other. Its slow part, the HMM search, makes
little of many threads -- measured on a 157,000-pair sample: 860 s on one
thread, 293 s on four, 164 s on forty -- so forty threads spent a sample at a
time took 2 h 33 min for 53 samples that ten samples at a time, four threads
each, finish in 34 min. Both ways run the same ITSxpress code and write the
same reads: byte for byte, checked on all 106 files of that run.

Working on fastq files rather than on an artifact also spares the pipeline
an import before and an export after.
"""
import gzip
import os
import re
import shlex
import shutil
import subprocess
import sys
from concurrent import futures
from pathlib import Path

from qiime2_its import fastq_utils, steplog

# The taxa ITSxpress has HMM profiles for, as this pipeline's --taxa spells
# them, with the letter of the profile each one stands for.
TAXA_CODES = {
    'Alveolata': 'A',
    'Bryophyta': 'B',
    'Bacillariophyta': 'C',
    'Amoebozoa': 'D',
    'Euglenozoa': 'E',
    'Fungi': 'F',
    'Chlorophyta': 'G',
    'Rhodophyta': 'H',
    'Phaeophyceae': 'I',
    'Marchantiophyta': 'L',
    'Metazoa': 'M',
    'Oomycota': 'O',
    'Haptophyceae': 'P',
    'Raphidophyceae': 'Q',
    'Rhizaria': 'R',
    'Synurophyceae': 'S',
    'Tracheophyta': 'T',
    'Eustigmatophyceae': 'U',
    'Parabasalia': 'Y',
    'All': 'ALL',
}

# "ITSxpress version: 2.2.0"
_VERSION_RE = re.compile(r'itsxpress(?:\s+version)?\s*:?\s*v?(\d+(?:\.\d+)+)', re.IGNORECASE)

# What ITSxpress (through 2.2.0, at least) dies of when it has nothing to
# search: none of a sample's read pairs merges -- a negative control, mostly,
# its few reads being primer dimers or contamination -- so the file of
# sequences it hands to hmmsearch is empty, and hmmsearch's refusal of it,
#   Error: Sequence file /.../itsxpress_x1/rep.fa is empty or misformatted
# ends ITSxpress. No read with an ITS region is a result, not a failure.
_NOTHING_TO_SEARCH_RE = re.compile(r'Sequence file \S*rep\.fa is empty or misformatted')


def version():
    """The installed ITSxpress version ("2.2.0"), or None if the `itsxpress`
    command isn't there or doesn't say."""
    try:
        result = subprocess.run(['itsxpress', '--version'], capture_output=True, text=True, errors='replace')
    except OSError:
        return None
    if result.returncode:
        # There, and broken: its traceback is full of numbers that look like
        # versions (".../envs/rachis-qiime2-2026.7/bin/itsxpress").
        return None
    match = _VERSION_RE.search(result.stdout + result.stderr)
    return match.group(1) if match else None


def _taxon_argument(taxa):
    """`taxa` as the installed `itsxpress --taxa` wants it. ITSxpress 2.2.0
    only knows Rhizaria as " Rhizaria", with a leading space (a typo in its
    list of choices); asking the installed version, rather than repeating
    the typo here, keeps this right once it is fixed."""
    try:
        from itsxpress.definitions import taxa_choices
    except Exception:  # not importable from here: the name as it should be
        return taxa
    return next((choice for choice in taxa_choices if choice.strip() == taxa), taxa)


def output_path(fastq_path, out_folder):
    """Where the trimmed copy of `fastq_path` goes: same name, always
    gzipped (`qiime tools import` only takes .fastq.gz)."""
    name = Path(fastq_path).name
    return Path(out_folder) / (name if name.endswith('.gz') else name + '.gz')


def _without_reads(reads):
    try:
        return any(fastq_utils.is_empty_fastq(fastq) for fastq in reads)
    except OSError:  # not there, not a gzip file: for ITSxpress to say
        return False


def _write_without_reads(outputs):
    for path in outputs:
        with gzip.open(path, 'wb'):
            pass


def trim(reads, out_folder, region, taxa, threads=1, cluster_id=1.0, temp_folder=None, paired=None):
    """Trim one sample to `region`: `reads` is [R1] (single-end) or [R1, R2]
    (paired-end, written back unmerged, as DADA2 wants them). Returns the
    path(s) written into `out_folder`.

    A sample ITSxpress has nothing to find a region in -- no reads at all,
    or not one pair that merges -- gets its file(s) all the same, without a
    read in them: it stays in the run, as the negative control it probably
    is, rather than end it (see _NOTHING_TO_SEARCH_RE).

    `paired` says which of the two it is meant to be, and anything else is
    refused: left to the number of files, a single-end run on a folder that
    also holds R2 files would be trimmed as paired-end without a word.

    `taxa` is a full name (see TAXA_CODES). ITSxpress reports on a sample in
    several dozen lines: they go to the step's log in one piece, and to the
    terminal only if it fails -- several samples run at once (trim_parallel())
    and their lines would otherwise interleave with no telling whose is whose.
    """
    if paired is None:
        paired = len(reads) > 1
    if len(reads) != (2 if paired else 1):
        raise ValueError(f'{"Paired" if paired else "Single"}-end ITS extraction takes {2 if paired else 1} '
                         f'fastq file{"s" if paired else ""} per sample, not {len(reads)}: '
                         f'{", ".join(Path(fastq).name for fastq in reads)}')
    outputs = [output_path(fastq, out_folder) for fastq in reads]
    if _without_reads(reads):
        _write_without_reads(outputs)
        steplog.note(f'{Path(reads[0]).name}: no reads, ITSxpress not run.')
        return outputs
    cmd = ['itsxpress', '--fastq', str(reads[0])]
    if paired:
        cmd += ['--fastq2', str(reads[1]), '--outfile', str(outputs[0]), '--outfile2', str(outputs[1])]
    else:
        cmd += ['--single_end', '--outfile', str(outputs[0])]
    cmd += ['--region', region,
            '--taxa', _taxon_argument(taxa),
            '--cluster_id', str(cluster_id),
            '--threads', str(threads),
            # Everything it logs it also prints, which is what is kept (below);
            # its default is a file named ITSxpress.log in the current folder,
            # one for all the samples running at once.
            '--log', os.devnull]
    if temp_folder is not None:
        cmd += ['--tempdir', str(temp_folder)]

    # errors='replace': whatever ITSxpress prints, reading it must not be what fails.
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace')
    report = f'$ {shlex.join(cmd)}\n{result.stdout}'.rstrip()
    if result.returncode and _NOTHING_TO_SEARCH_RE.search(result.stdout):
        _write_without_reads(outputs)  # (it stopped before writing any)
        steplog.note(f'{report}\n{Path(reads[0]).name}: ITSxpress had no sequence to search for the ITS region '
                     f'in{" (no read pair merged)" if paired else ""}; kept, without reads.')
        return outputs
    if result.returncode:
        print(report, file=sys.stderr)  # which, during a step, is logged too
    else:
        steplog.note(report)
    result.check_returncode()
    return outputs


def trim_parallel(sample_dict, out_folder, region, taxa, cpu, parallel, cluster_id=1.0, paired=None):
    """trim() every sample of `sample_dict` ({sample: [R1] or [R1, R2]}),
    `parallel` samples at a time with cpu/parallel threads each.

    The largest samples go first: started last, one of them would run on
    alone, on its few threads, long after the others have finished. When a
    sample fails, those not started yet are not started: the step fails
    once the ones already running are done, not after all of them.
    """
    out_folder = Path(out_folder)
    out_folder.mkdir(parents=True, exist_ok=True)
    per_sample_cpu = max(1, int(cpu / parallel))
    # ITSxpress's working files (the merged and the dereplicated reads) are
    # several times the sample's own size. Next to the output rather than in
    # the system's temporary folder, which is small on some machines and
    # memory on others; removed below, as the folder is then imported and
    # `qiime tools import` refuses one with a subfolder in it.
    temp_folder = out_folder / 'itsxpress_tmp'
    temp_folder.mkdir(exist_ok=True)

    def size(reads):
        try:
            return os.path.getsize(reads[0])
        except OSError:
            return 0

    def one(item):
        sample, reads = item
        trim(reads, out_folder, region, taxa, threads=per_sample_cpu, cluster_id=cluster_id,
             temp_folder=temp_folder, paired=paired)
        print(f'\t{sample}')

    try:
        with futures.ThreadPoolExecutor(max_workers=max(1, int(parallel))) as executor:
            started = [executor.submit(one, item)
                       for item in sorted(sample_dict.items(), key=lambda item: size(item[1]), reverse=True)]
            try:
                for future in futures.as_completed(started):
                    future.result()
            except BaseException:
                for future in started:
                    future.cancel()
                raise
    finally:
        shutil.rmtree(temp_folder, ignore_errors=True)
