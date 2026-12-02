import gzip
import subprocess
import sys
import types

import pytest

from qiime2_its import fastq_utils, itsxpress_wrapper


def _completed(returncode=0, stdout=''):
    return subprocess.CompletedProcess(args=[], returncode=returncode, stdout=stdout)


@pytest.fixture
def mock_run(mocker):
    return mocker.patch('qiime2_its.itsxpress_wrapper.subprocess.run', return_value=_completed())


@pytest.fixture(autouse=True)
def taxa_as_named(monkeypatch):
    """--taxa as the pipeline names them, whatever the installed ITSxpress
    (if any) calls them: see TestTaxonArgument for that."""
    monkeypatch.setitem(sys.modules, 'itsxpress', None)
    monkeypatch.setitem(sys.modules, 'itsxpress.definitions', None)


def test_taxa_cover_fungi_and_all():
    assert {'Fungi', 'All', 'Oomycota'} <= set(itsxpress_wrapper.TAXA_CODES)


class TestVersion:
    def test_from_what_itsxpress_prints(self, mock_run):
        mock_run.return_value = subprocess.CompletedProcess([], 0, stdout='ITSxpress version: 2.2.0\n', stderr='')
        assert itsxpress_wrapper.version() == '2.2.0'
        assert mock_run.call_args.args[0] == ['itsxpress', '--version']

    def test_none_when_not_installed(self, mocker):
        mocker.patch('qiime2_its.itsxpress_wrapper.subprocess.run', side_effect=FileNotFoundError)
        assert itsxpress_wrapper.version() is None

    def test_none_when_it_does_not_say(self, mock_run):
        mock_run.return_value = subprocess.CompletedProcess([], 0, stdout='itsxpress\n', stderr='')
        assert itsxpress_wrapper.version() is None

    def test_a_broken_install_has_no_version(self, mock_run):
        """Its traceback is full of numbers that look like one: the report
        would give "ITSxpress version: 2026.7"."""
        traceback = ('Traceback (most recent call last):\n'
                     '  File "/home/u/miniconda3/envs/rachis-qiime2-2026.7/bin/itsxpress", line 6, in <module>\n'
                     "ModuleNotFoundError: No module named 'pyzstd'\n")
        mock_run.return_value = subprocess.CompletedProcess([], 1, stdout='', stderr=traceback)
        assert itsxpress_wrapper.version() is None
        # Not even with a zero exit status: only what follows its name counts.
        mock_run.return_value = subprocess.CompletedProcess([], 0, stdout='', stderr=traceback)
        assert itsxpress_wrapper.version() is None


class TestTaxonArgument:
    def _installed(self, monkeypatch, choices):
        definitions = types.ModuleType('itsxpress.definitions')
        definitions.taxa_choices = choices
        monkeypatch.setitem(sys.modules, 'itsxpress', types.ModuleType('itsxpress'))
        monkeypatch.setitem(sys.modules, 'itsxpress.definitions', definitions)

    def test_the_name_itself_when_itsxpress_cannot_be_asked(self):
        assert itsxpress_wrapper._taxon_argument('Rhizaria') == 'Rhizaria'

    def test_rhizaria_as_itsxpress_2_2_0_misspells_it(self, monkeypatch):
        """Its list of choices has " Rhizaria", with a leading space:
        `--taxa Rhizaria` is refused, by argparse, before anything runs."""
        self._installed(monkeypatch, ['Fungi', 'Raphidophyceae', ' Rhizaria', 'All'])
        assert itsxpress_wrapper._taxon_argument('Rhizaria') == ' Rhizaria'
        assert itsxpress_wrapper._taxon_argument('Fungi') == 'Fungi'

    def test_and_as_a_fixed_itsxpress_spells_it(self, monkeypatch):
        self._installed(monkeypatch, ['Fungi', 'Rhizaria', 'All'])
        assert itsxpress_wrapper._taxon_argument('Rhizaria') == 'Rhizaria'


class TestTrim:
    def test_paired_end_command(self, mock_run):
        outputs = itsxpress_wrapper.trim(['in/s_bc_L001_R1_001.fastq.gz', 'in/s_bc_L001_R2_001.fastq.gz'], 'out',
                                         'ITS2', 'Oomycota', threads=8, temp_folder='out/tmp')
        assert mock_run.call_args.args[0] == [
            'itsxpress', '--fastq', 'in/s_bc_L001_R1_001.fastq.gz', '--fastq2', 'in/s_bc_L001_R2_001.fastq.gz',
            '--outfile', 'out/s_bc_L001_R1_001.fastq.gz', '--outfile2', 'out/s_bc_L001_R2_001.fastq.gz',
            '--region', 'ITS2', '--taxa', 'Oomycota', '--cluster_id', '1.0', '--threads', '8',
            '--log', '/dev/null', '--tempdir', 'out/tmp']
        assert [str(path) for path in outputs] == ['out/s_bc_L001_R1_001.fastq.gz', 'out/s_bc_L001_R2_001.fastq.gz']

    def test_single_end_command(self, mock_run):
        itsxpress_wrapper.trim(['in/s_bc_L001_R1_001.fastq.gz'], 'out', 'ITS1', 'Fungi', threads=4, cluster_id=0.99)
        cmd = mock_run.call_args.args[0]
        assert cmd == ['itsxpress', '--fastq', 'in/s_bc_L001_R1_001.fastq.gz', '--single_end',
                       '--outfile', 'out/s_bc_L001_R1_001.fastq.gz',
                       '--region', 'ITS1', '--taxa', 'Fungi', '--cluster_id', '0.99', '--threads', '4',
                       '--log', '/dev/null']
        assert '--fastq2' not in cmd and '--outfile2' not in cmd

    def test_single_end_is_not_guessed_from_the_number_of_files(self, mock_run):
        """A -se run on a folder that also holds R2 files was trimmed as
        paired-end, on the strength of the two files, and went on to
        DADA2 with the forward reads of the merged pairs."""
        pair = ['in/s_bc_L001_R1_001.fastq.gz', 'in/s_bc_L001_R2_001.fastq.gz']
        with pytest.raises(ValueError, match='Single-end ITS extraction takes 1 fastq file per sample, not 2'):
            itsxpress_wrapper.trim(pair, 'out', 'ITS2', 'Fungi', paired=False)
        with pytest.raises(ValueError, match='Paired-end ITS extraction takes 2 fastq files per sample, not 1'):
            itsxpress_wrapper.trim(pair[:1], 'out', 'ITS2', 'Fungi', paired=True)
        mock_run.assert_not_called()
        itsxpress_wrapper.trim(pair[:1], 'out', 'ITS2', 'Fungi', paired=False)
        assert '--single_end' in mock_run.call_args.args[0]

    def test_the_output_is_always_gzipped(self, mock_run):
        """`qiime tools import` takes .fastq.gz only, and ITSxpress
        compresses by the name it is given."""
        outputs = itsxpress_wrapper.trim(['in/s_bc_L001_R1_001.fastq'], 'out', 'ITS2', 'Fungi')
        assert [path.name for path in outputs] == ['s_bc_L001_R1_001.fastq.gz']

    def test_what_itsxpress_printed_goes_to_the_step_log_in_one_piece(self, mocker):
        """Several samples are trimmed at once: written as it comes, their
        output would interleave in the log, and flood the terminal."""
        mocker.patch('qiime2_its.itsxpress_wrapper.subprocess.run',
                     return_value=_completed(stdout='Merging reads 100%\n   117772  Merged (75.1%)\n'))
        noted = mocker.patch('qiime2_its.itsxpress_wrapper.steplog.note')
        itsxpress_wrapper.trim(['in/a file_bc_L001_R1_001.fastq.gz'], 'out', 'ITS2', 'Fungi')
        (report,), _ = noted.call_args
        assert report.startswith("$ itsxpress --fastq 'in/a file_bc_L001_R1_001.fastq.gz' --single_end")
        assert report.endswith('117772  Merged (75.1%)')

    def test_a_failure_shows_what_itsxpress_said_and_raises(self, mocker, capsys):
        mocker.patch('qiime2_its.itsxpress_wrapper.subprocess.run',
                     return_value=_completed(returncode=1, stdout='ValueError: BBmerge error\n'))
        noted = mocker.patch('qiime2_its.itsxpress_wrapper.steplog.note')
        with pytest.raises(subprocess.CalledProcessError):
            itsxpress_wrapper.trim(['in/s_bc_L001_R1_001.fastq.gz'], 'out', 'ITS2', 'Fungi')
        assert 'ValueError: BBmerge error' in capsys.readouterr().err
        noted.assert_not_called()


class TestTrimASampleWithNothingToSearch:
    """A negative control, mostly. It ended the run of every sample."""

    # What ITSxpress 2.2.0 printed for 20 read pairs of which none merged.
    NO_PAIR_MERGED = (
        '2026-12-01 18:13:09,589: INFO     Sequences are paired-end in two files. They will be merged using Vsearch.\n'
        'Merging reads 100%\n        20  Pairs\n         0  Merged (0.0%)\n        20  Not merged (100.0%)\n'
        'Dereplicating file /out/its_reads/itsxpress_tmp/itsxpress_qnb_rdp_/seq.fq 100%\n0 nt in 0 seqs\n'
        '2026-12-01 18:13:09,605: INFO     Searching for ITS start and stop sites using HMMSearch. This step takes '
        'a while.\n'
        '2026-12-01 18:13:09,639: ERROR    Could not perform ITS identification with hmmsearch. The error was:\n'
        'Error: Sequence file /out/its_reads/itsxpress_tmp/itsxpress_qnb_rdp_/rep.fa is empty or misformatted\n'
        "subprocess.CalledProcessError: Command '['hmmsearch', '--domtblout', ...]' returned non-zero exit status 1.\n"
        '2026-12-01 18:13:09,642: ERROR    ITSxpress terminated with errors. See the log file for details.\n')

    @pytest.fixture
    def pair(self, tmp_path, write_fastq):
        (tmp_path / 'out').mkdir()
        return [write_fastq(tmp_path / f'blank_bc_L001_R{mate}_001.fastq.gz', [('@r', 'ACGT', 'IIII')], gz=True)
                for mate in (1, 2)]

    def _are_gzip_files_without_reads(self, outputs):
        return all(path.stat().st_size > 0 and fastq_utils.is_empty_fastq(path) and gzip.open(path).read() == b''
                   for path in outputs)

    def test_no_read_pair_merging_is_a_sample_without_reads_not_a_failure(self, mocker, pair, tmp_path, capsys):
        mocker.patch('qiime2_its.itsxpress_wrapper.subprocess.run',
                     return_value=_completed(returncode=1, stdout=self.NO_PAIR_MERGED))
        noted = mocker.patch('qiime2_its.itsxpress_wrapper.steplog.note')

        outputs = itsxpress_wrapper.trim(pair, tmp_path / 'out', 'ITS2', 'Fungi')

        assert [path.name for path in outputs] == [path.name for path in pair]
        # QIIME2 imports a gzip file without reads, and refuses one of zero bytes.
        assert self._are_gzip_files_without_reads(outputs)
        (report,), _ = noted.call_args
        assert 'rep.fa is empty or misformatted' in report  # what ITSxpress said is still in the log
        assert report.endswith('ITSxpress had no sequence to search for the ITS region in '
                               '(no read pair merged); kept, without reads.')
        assert capsys.readouterr().err == ''

    def test_any_other_failure_is_still_one(self, mocker, pair, tmp_path):
        """Not every hmmsearch error: only that of having been given nothing."""
        mocker.patch('qiime2_its.itsxpress_wrapper.subprocess.run', return_value=_completed(
            returncode=1, stdout='Error: Sequence file /out/rep.fa is not in FASTA format\n'))
        with pytest.raises(subprocess.CalledProcessError):
            itsxpress_wrapper.trim(pair, tmp_path / 'out', 'ITS2', 'Fungi')
        assert not list((tmp_path / 'out').iterdir())

    def test_that_message_from_a_run_that_succeeded_changes_nothing(self, mocker, pair, tmp_path):
        mocker.patch('qiime2_its.itsxpress_wrapper.subprocess.run',
                     return_value=_completed(stdout=self.NO_PAIR_MERGED))
        itsxpress_wrapper.trim(pair, tmp_path / 'out', 'ITS2', 'Fungi')
        assert not list((tmp_path / 'out').iterdir())  # ITSxpress wrote its own (here: mocked, none)

    @pytest.mark.parametrize('content', ['gzip', 'zero bytes'])
    def test_a_sample_without_reads_is_not_given_to_itsxpress(self, mock_run, mocker, tmp_path, content):
        """It dies of it the same way, a few seconds later."""
        (tmp_path / 'out').mkdir()
        pair = [tmp_path / f'blank_bc_L001_R{mate}_001.fastq.gz' for mate in (1, 2)]
        for path in pair:
            path.write_bytes(gzip.compress(b'') if content == 'gzip' else b'')
        noted = mocker.patch('qiime2_its.itsxpress_wrapper.steplog.note')

        outputs = itsxpress_wrapper.trim(pair, tmp_path / 'out', 'ITS2', 'Fungi')

        mock_run.assert_not_called()
        assert self._are_gzip_files_without_reads(outputs)
        noted.assert_called_once_with('blank_bc_L001_R1_001.fastq.gz: no reads, ITSxpress not run.')


class TestTrimParallel:
    @pytest.fixture
    def samples(self, tmp_path):
        folder = tmp_path / 'in'
        folder.mkdir()
        sizes = {'small': 10, 'large': 3000, 'medium': 200}
        samples = {}
        for sample, size in sizes.items():
            reads = [folder / f'{sample}_bc_L001_R{mate}_001.fastq.gz' for mate in (1, 2)]
            for path in reads:
                path.write_bytes(b'x' * size)
            samples[sample] = reads
        return samples

    def test_every_sample_with_its_share_of_the_threads(self, mocker, samples, tmp_path):
        """ITSxpress's HMM search makes little of many threads: 164 s for a
        sample on 40 of them, 293 s on 4 -- so ten samples at once on 4
        threads each do in 34 min what one at a time on 40 did in 2 h 33."""
        trim = mocker.patch('qiime2_its.itsxpress_wrapper.trim')
        out = tmp_path / 'out' / 'its_reads'
        itsxpress_wrapper.trim_parallel(samples, out, 'ITS2', 'Fungi', cpu=40, parallel=10, paired=True)

        assert trim.call_count == 3
        assert {call.args[0][0].name.split('_')[0] for call in trim.call_args_list} == set(samples)
        for call in trim.call_args_list:
            assert call.args[1:] == (out, 'ITS2', 'Fungi')
            assert call.kwargs['threads'] == 4 and call.kwargs['cluster_id'] == 1.0
            assert call.kwargs['paired'] is True

    def test_never_fewer_than_one_thread_each(self, mocker, samples, tmp_path):
        trim = mocker.patch('qiime2_its.itsxpress_wrapper.trim')
        itsxpress_wrapper.trim_parallel(samples, tmp_path / 'out', 'ITS2', 'Fungi', cpu=1, parallel=2)
        assert {call.kwargs['threads'] for call in trim.call_args_list} == {1}  # not 0: 1/2 rounded down

    def test_the_largest_samples_are_started_first(self, mocker, samples, tmp_path):
        """Started last, the largest would run on alone, on its few
        threads, long after every other sample is done."""
        trim = mocker.patch('qiime2_its.itsxpress_wrapper.trim')
        itsxpress_wrapper.trim_parallel(samples, tmp_path / 'out', 'ITS2', 'Fungi', cpu=4, parallel=1)
        assert [call.args[0][0].name.split('_')[0] for call in trim.call_args_list] == ['large', 'medium', 'small']

    def test_working_files_go_next_to_the_output_and_are_removed(self, mocker, samples, tmp_path):
        """Not in /tmp, small on some machines and memory on others -- and
        not left behind: `qiime tools import` refuses a folder with a
        subfolder in it."""
        out = tmp_path / 'out'
        seen = []

        def fake_trim(reads, out_folder, region, taxa, threads, cluster_id, temp_folder, paired):
            seen.append((temp_folder, temp_folder.is_dir()))
            (temp_folder / 'itsxpress_abc').mkdir(exist_ok=True)
        mocker.patch('qiime2_its.itsxpress_wrapper.trim', side_effect=fake_trim)
        itsxpress_wrapper.trim_parallel(samples, out, 'ITS2', 'Fungi', cpu=4, parallel=2)

        assert seen and all(folder.parent == out and existed for folder, existed in seen)
        assert list(out.iterdir()) == []

    def test_a_failed_sample_stops_the_ones_not_started_yet(self, mocker, tmp_path):
        """Not after every other sample has been trimmed too: with 53
        samples that was most of the step's half hour, for a run that had
        already failed."""
        folder = tmp_path / 'in'
        folder.mkdir()
        samples = {}
        for n in range(12):
            path = folder / f's{n:02d}_bc_L001_R1_001.fastq.gz'
            path.write_bytes(b'x' * (1000 - n))  # s00 is the largest: started first
            samples[f's{n:02d}'] = [path]
        seen = []

        def fake_trim(reads, *args, **kwargs):
            seen.append(reads[0].name[:3])
            if reads[0].name.startswith('s00'):
                raise subprocess.CalledProcessError(1, ['itsxpress'])
        mocker.patch('qiime2_its.itsxpress_wrapper.trim', side_effect=fake_trim)

        with pytest.raises(subprocess.CalledProcessError):
            itsxpress_wrapper.trim_parallel(samples, tmp_path / 'out', 'ITS2', 'Fungi', cpu=1, parallel=1)
        assert seen[0] == 's00' and len(seen) < 12

    def test_a_failed_sample_fails_the_step_and_still_cleans_up(self, mocker, samples, tmp_path):
        out = tmp_path / 'out'
        mocker.patch('qiime2_its.itsxpress_wrapper.trim',
                     side_effect=subprocess.CalledProcessError(1, ['itsxpress']))
        with pytest.raises(subprocess.CalledProcessError):
            itsxpress_wrapper.trim_parallel(samples, out, 'ITS2', 'Fungi', cpu=4, parallel=2)
        assert not (out / 'itsxpress_tmp').exists()
