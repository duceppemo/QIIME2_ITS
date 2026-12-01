"""Read-length filtering via BBDuk (BBTools)."""
import shlex
import subprocess
import sys
from concurrent import futures
from pathlib import Path

from qiime2_its import steplog


def bbduk_version():
    """Returns `bbduk.sh --version`'s raw stderr text (BBTools writes its
    version banner there, not stdout), or None if bbduk.sh isn't installed
    -- it's optional, only needed for --min-len/--max-len. Used for the
    report's QA/provenance page (provenance.parse_bbduk_version() does the
    actual parsing).
    """
    try:
        result = subprocess.run(['bbduk.sh', '--version'], capture_output=True, text=True)
    except FileNotFoundError:
        return None
    return result.stderr


def _run_bbduk(cmd):
    """BBDuk's own report (a dozen lines per sample) goes to the step's log
    file rather than the terminal -- and, unlike when it was simply
    discarded, is shown if BBDuk fails.

    Command and report in one piece: several samples are filtered at once
    (see the *_parallel() functions), and written separately their lines
    would interleave in the log with no telling whose is whose."""
    # errors='replace': whatever BBDuk prints, reading it must not be what fails.
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace')
    report = f'$ {shlex.join(str(part) for part in cmd)}\n{result.stdout}'.rstrip()
    if result.returncode:
        print(report, file=sys.stderr)  # which, during a step, is logged too
    else:
        steplog.note(report)
    result.check_returncode()


def _output_path(fastq_in, out_folder):
    """Same name, always gzipped: the reads used to reach BBDuk through a
    `qiime tools export`, which writes .fastq.gz whatever was imported, and
    .fastq.gz is all `qiime tools import` takes afterwards."""
    name = Path(fastq_in).name
    return Path(out_folder) / (name if name.endswith('.gz') else name + '.gz')


def size_select_se(fastq_in, out_folder, min_len, max_len, threads):
    out_path = _output_path(fastq_in, out_folder)
    cmd = ['bbduk.sh', 'overwrite=t',
           f'in={fastq_in}', f'out={out_path}']
    if min_len > 0:
        cmd.append(f'minlength={min_len}')
    if max_len > 0:
        cmd.append(f'maxlength={max_len}')
    cmd.append(f'threads={threads}')
    _run_bbduk(cmd)


def size_select_pe(fastq_r1, fastq_r2, out_folder, min_len, max_len, threads):
    out_r1 = _output_path(fastq_r1, out_folder)
    out_r2 = _output_path(fastq_r2, out_folder)
    cmd = ['bbduk.sh', 'overwrite=t',
           f'in={fastq_r1}', f'in2={fastq_r2}',
           f'out={out_r1}', f'out2={out_r2}']
    if min_len > 0:
        cmd.append(f'minlength={min_len}')
    if max_len > 0:
        cmd.append(f'maxlength={max_len}')
    cmd.append(f'threads={threads}')
    _run_bbduk(cmd)


def size_select_se_parallel(fastq_list, out_folder, min_len, max_len, cpu, parallel):
    per_sample_cpu = max(1, int(cpu / parallel))
    with futures.ThreadPoolExecutor(max_workers=int(parallel)) as executor:
        list(executor.map(
            lambda fq: size_select_se(fq, out_folder, min_len, max_len, per_sample_cpu),
            fastq_list))


def size_select_pe_parallel(sample_dict, out_folder, min_len, max_len, cpu, parallel):
    per_sample_cpu = max(1, int(cpu / parallel))
    with futures.ThreadPoolExecutor(max_workers=int(parallel)) as executor:
        pairs = ((reads[0], reads[1]) for reads in sample_dict.values())
        list(executor.map(
            lambda p: size_select_pe(p[0], p[1], out_folder, min_len, max_len, per_sample_cpu),
            pairs))
