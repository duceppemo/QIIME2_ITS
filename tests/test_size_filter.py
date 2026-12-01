import subprocess

import pytest

from qiime2_its import size_filter


@pytest.fixture
def mock_run(mocker):
    return mocker.patch('qiime2_its.size_filter.subprocess.run')


def test_min_and_max_len_both_included(mock_run):
    size_filter.size_select_se('r1.fastq.gz', 'out', min_len=100, max_len=300, threads=4)
    cmd = mock_run.call_args.args[0]
    assert 'minlength=100' in cmd
    assert 'maxlength=300' in cmd
    assert 'out=out/r1.fastq.gz' in cmd  # not just that filtering flags exist -- the output path itself


def test_the_output_is_always_gzipped(mock_run):
    """BBDuk now reads the input files themselves (it used to get them
    through a `qiime tools export`, always .fastq.gz), and what it writes
    is imported: `qiime tools import` takes .fastq.gz only."""
    size_filter.size_select_se('in/s_bc_L001_R1_001.fastq', 'out', min_len=100, max_len=0, threads=1)
    assert 'out=out/s_bc_L001_R1_001.fastq.gz' in mock_run.call_args.args[0]
    size_filter.size_select_pe('in/s_bc_L001_R1_001.fastq', 'in/s_bc_L001_R2_001.fastq', 'out', 100, 0, 1)
    cmd = mock_run.call_args.args[0]
    assert 'out=out/s_bc_L001_R1_001.fastq.gz' in cmd and 'out2=out/s_bc_L001_R2_001.fastq.gz' in cmd


def test_max_len_zero_omits_maxlength_flag(mock_run):
    """Regression test: the original code deleted --maxlength by a hardcoded
    list index, which broke if the argument order ever changed."""
    size_filter.size_select_se('r1.fastq.gz', 'out', min_len=100, max_len=0, threads=4)
    cmd = mock_run.call_args.args[0]
    assert 'minlength=100' in cmd
    assert not any(arg.startswith('maxlength=') for arg in cmd)
    assert 'out=out/r1.fastq.gz' in cmd


def test_min_len_zero_omits_minlength_flag(mock_run):
    size_filter.size_select_se('r1.fastq.gz', 'out', min_len=0, max_len=300, threads=4)
    cmd = mock_run.call_args.args[0]
    assert not any(arg.startswith('minlength=') for arg in cmd)
    assert 'maxlength=300' in cmd
    assert 'out=out/r1.fastq.gz' in cmd


def test_size_select_pe_includes_both_mates(mock_run):
    size_filter.size_select_pe('r1.fastq.gz', 'r2.fastq.gz', 'out', min_len=50, max_len=0, threads=2)
    cmd = mock_run.call_args.args[0]
    # Full-list equality, not "an out2= flag exists somewhere": out=/out2=
    # swapped (R1 reads written under the R2 filename and vice versa) would
    # still satisfy `any(arg.startswith('out2='))`, since that only checks a
    # flag with that prefix exists, not which file it points at.
    assert cmd == ['bbduk.sh', 'overwrite=t',
                    'in=r1.fastq.gz', 'in2=r2.fastq.gz',
                    'out=out/r1.fastq.gz', 'out2=out/r2.fastq.gz',
                    'minlength=50', 'threads=2']


def test_bbduk_version_returns_stderr(mock_run):
    mock_run.return_value.stderr = 'BBTools version 39.80\n'
    assert size_filter.bbduk_version() == 'BBTools version 39.80\n'
    mock_run.assert_called_once_with(['bbduk.sh', '--version'], capture_output=True, text=True)


def test_bbduk_version_none_when_not_installed(mocker):
    mocker.patch('qiime2_its.size_filter.subprocess.run', side_effect=FileNotFoundError)
    assert size_filter.bbduk_version() is None


def test_bbduk_output_is_captured_rather_than_thrown_away(mock_run):
    """It used to go to /dev/null: a BBDuk failure then said nothing more
    than "returned non-zero exit status 1"."""
    mock_run.return_value.returncode = 0
    size_filter.size_select_se('in.fastq.gz', 'out', 100, 0, 2)
    assert mock_run.call_args.kwargs == {'stdout': subprocess.PIPE, 'stderr': subprocess.STDOUT, 'text': True,
                                         'errors': 'replace'}


def test_bbduk_command_and_report_go_to_the_step_log_in_one_piece(mocker):
    """Several samples are filtered at once: a command noted on its own
    would be followed by some other sample's report."""
    mocker.patch('qiime2_its.size_filter.subprocess.run',
                 return_value=subprocess.CompletedProcess(['bbduk.sh'], 0, stdout='Input: 100 reads\n'))
    note = mocker.patch('qiime2_its.size_filter.steplog.note')
    size_filter.size_select_se('in.fastq.gz', 'out', 100, 0, 2)
    note.assert_called_once()
    logged = note.call_args.args[0]
    assert logged.startswith('$ bbduk.sh overwrite=t in=in.fastq.gz') and logged.endswith('Input: 100 reads')


def test_a_bbduk_failure_shows_what_bbduk_said_and_raises(mocker, capsys):
    mocker.patch('qiime2_its.size_filter.subprocess.run',
                 return_value=subprocess.CompletedProcess(['bbduk.sh'], 1, stdout='java.lang.OutOfMemoryError\n'))
    with pytest.raises(subprocess.CalledProcessError):
        size_filter.size_select_se('in.fastq.gz', 'out', 100, 0, 2)
    shown = capsys.readouterr().err
    assert 'OutOfMemoryError' in shown and '$ bbduk.sh' in shown
