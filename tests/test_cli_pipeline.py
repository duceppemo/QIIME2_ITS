import dataclasses
import gzip
import json
import subprocess
from pathlib import Path

import pytest

from qiime2_its import report_tables, resume
from qiime2_its.cli import pipeline as pipeline_module
from qiime2_its.cli.pipeline import Pipeline, Settings, _safe_filename_component, build_parser

REQUIRED = ['-q', 'rachis-qiime2-2026.7', '-i', 'in/', '-o', 'out/', '-m', 'meta.tsv', '-c', 'clf.qza']


@pytest.fixture(autouse=True)
def itsxpress_version(mocker):
    """Every run records the ITSxpress version: not by starting the real
    `itsxpress` (seconds each time, where it is installed at all)."""
    return mocker.patch('qiime2_its.cli.pipeline.itsxpress_wrapper.version', return_value='2.2.0')


def test_requires_se_or_pe():
    parser = build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(REQUIRED)


def test_se_and_pe_are_mutually_exclusive():
    parser = build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(REQUIRED + ['-se', '-pe'])


def test_se_alone_parses():
    parser = build_parser()
    args = parser.parse_args(REQUIRED + ['-se'])
    assert args.se is True
    assert args.pe is False


def test_extract_its1_and_its2_are_mutually_exclusive():
    parser = build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(REQUIRED + ['-se', '--extract-its1', '--extract-its2'])


def test_defaults():
    parser = build_parser()
    args = parser.parse_args(REQUIRED + ['-se'])
    assert args.threads == 4
    assert args.parallel_processes == 1
    assert args.min_len == 0
    assert args.max_len == 0
    assert args.taxa == 'Fungi'
    assert args.reverse_complement is False
    assert args.max_ee == 2.0
    assert args.max_ee_r is None
    assert args.allow_one_off is False
    assert args.pooling_method == 'independent'
    assert args.chimera_method == 'consensus'
    assert args.sampling_depth == 1000
    assert args.max_rarefaction_depth == 4000
    assert args.skip_advanced_stats is False
    assert args.skip_report is False
    assert args.report_metadata_column is None
    assert args.restart is False


def test_advanced_stats_and_report_flags_parse():
    parser = build_parser()
    args = parser.parse_args(REQUIRED + ['-se', '--skip-advanced-stats', '--skip-report',
                                          '--report-metadata-column', 'site'])
    assert args.skip_advanced_stats is True
    assert args.skip_report is True
    assert args.report_metadata_column == 'site'


def test_dada2_overrides_parse():
    parser = build_parser()
    args = parser.parse_args(REQUIRED + ['-se', '--max-ee', '5', '--allow-one-off',
                                          '--pooling-method', 'pseudo', '--sampling-depth', '50'])
    assert args.max_ee == 5.0
    assert args.allow_one_off is True
    assert args.pooling_method == 'pseudo'
    assert args.sampling_depth == 50


def test_the_environment_name_is_no_longer_required():
    args = build_parser().parse_args(['-i', 'in/', '-o', 'out/', '-m', 'meta.tsv', '-c', 'clf.qza', '-se'])
    assert args.qiime2 is None


def test_seed_defaults_to_a_fixed_value_so_that_a_rerun_gives_the_same_numbers():
    assert build_parser().parse_args(REQUIRED + ['-se']).seed == 42
    assert build_parser().parse_args(REQUIRED + ['-se', '--seed', '7']).seed == 7


class TestSettings:
    def _settings(self, *extra):
        return Settings.from_args(build_parser().parse_args(REQUIRED + ['-se', *extra]))

    def test_building_settings_and_a_pipeline_runs_nothing(self, mocker, tmp_path):
        """Pipeline.__init__ used to run the whole pipeline: every test had
        to stub run() out to get hold of one."""
        subprocess_run = mocker.patch('subprocess.run')
        args = build_parser().parse_args(['-i', str(tmp_path / 'in'), '-o', str(tmp_path / 'out'),
                                          '-m', 'meta.tsv', '-c', 'clf.qza', '-pe'])
        pipeline = Pipeline(Settings.from_args(args))
        subprocess_run.assert_not_called()
        assert not (tmp_path / 'out').exists()
        assert pipeline.settings.paired is True

    def test_no_option_was_made_ambiguous_by_jobs_taxonomy(self):
        """It was first named --classifier-jobs, which made every
        abbreviation of --classifier (--cl ... --classifie) ambiguous: a
        command that had one stopped parsing. No other option starts with
        --j."""
        args = build_parser().parse_args(['-i', 'in/', '-o', 'out/', '-m', 'meta.tsv', '--classif', 'clf.qza',
                                          '-se', '--ta', 'Oomycota', '--j', '3'])
        assert (args.classifier, args.taxa, args.jobs_taxonomy) == ('clf.qza', 'Oomycota', 3)

    def test_jobs_taxonomy(self):
        assert self._settings().jobs_taxonomy is None  # as many as fit: decided when the step runs
        assert self._settings('--jobs-taxonomy', '6').jobs_taxonomy == 6
        with pytest.raises(ValueError, match='--jobs-taxonomy must be at least 1'):
            self._settings('--jobs-taxonomy', '0')

    def test_derived_values(self):
        settings = self._settings('--extract-its2', '--max-ee', '4', '-t', '1', '-p', '8')
        assert settings.paired is False
        assert settings.region == 'ITS2'
        assert settings.max_ee_r == 4.0  # follows --max-ee unless given
        assert settings.parallel == 1  # never more processes than threads
        assert self._settings().region is None
        assert self._settings('--max-ee', '4', '--max-ee-r', '6').max_ee_r == 6.0

    def test_settings_cannot_be_changed_once_built(self):
        with pytest.raises(dataclasses.FrozenInstanceError):
            self._settings().seed = 1

    def test_every_argument_is_kept_for_the_provenance_record(self):
        cli_args = self._settings('--seed', '7').cli_args
        assert cli_args['seed'] == 7 and cli_args['restart'] is False and 'sampling_depth' in cli_args

    @pytest.mark.parametrize('seed', ['-1', str(2**32)])
    def test_a_seed_the_random_steps_would_refuse_is_rejected_up_front(self, seed):
        """scikit-learn takes 0 to 2**32 - 1. Refused there, it would be
        hours into the run -- and since the sample classifiers are
        best-effort, as "Skipping classifier" for every column rather
        than as an error."""
        with pytest.raises(ValueError, match='--seed must be between 0 and 4294967295'):
            self._settings('--seed', seed)

    def test_the_largest_seed_is_accepted(self):
        assert self._settings('--seed', str(2**32 - 1)).seed == 2**32 - 1

    def test_settings_can_be_compared_and_hashed(self):
        assert self._settings() == self._settings()
        assert self._settings() != self._settings('--seed', '7')
        assert len({self._settings(), self._settings()}) == 1

    def test_a_pipeline_handed_parsed_arguments_says_so_instead_of_doing_nothing(self):
        """Pipeline(args) used to run everything. Accepting it now, and
        running nothing, would look exactly like a run that worked."""
        with pytest.raises(TypeError, match=r'Settings\.from_args'):
            Pipeline(build_parser().parse_args(REQUIRED + ['-se']))


class TestMain:
    @pytest.fixture
    def argv(self, mocker):
        mocker.patch('sys.argv', ['qiime2-its', *REQUIRED, '-pe', '--seed', '7'])

    def test_runs_the_pipeline_the_arguments_describe(self, mocker, argv):
        ran = []
        mocker.patch.object(Pipeline, 'run', lambda self: ran.append(self.settings))
        pipeline_module.main()
        (settings,) = ran
        assert settings.paired is True and settings.seed == 7

    def test_its_own_messages_are_not_held_back_in_a_buffer(self, mocker, argv):
        """Redirected to a file, Python block-buffers its output while the
        tools it runs write straight through: a log then has every
        "Denoising..." line after the output it announced."""
        mocker.patch.object(Pipeline, 'run', lambda self: None)
        stdout = mocker.patch('sys.stdout')
        pipeline_module.main()
        stdout.reconfigure.assert_called_once_with(line_buffering=True)

    def test_a_failed_tool_ends_with_where_to_look_and_no_traceback(self, mocker, argv, capsys):
        """The tool's own error is already on screen; a Python traceback
        through this program's wrappers would bury it, and the last line
        left on the terminal should be the log to open."""
        def run(self):
            try:
                raise subprocess.CalledProcessError(1, ['/env/bin/qiime', 'dada2', 'denoise-paired'])
            except subprocess.CalledProcessError as error:
                raise resume.StepFailed('dada2', Path('/out/logs/dada2.log')) from error
        mocker.patch.object(Pipeline, 'run', run)

        with pytest.raises(SystemExit) as exit_info:
            pipeline_module.main()

        assert exit_info.value.code == ('The "dada2" step failed (qiime exited with status 1). '
                                        'Its complete output is in /out/logs/dada2.log')
        assert 'Traceback' not in capsys.readouterr().err

    def test_a_killed_tool_is_reported_as_killed_not_as_having_said_why(self, mocker, argv):
        """DADA2 running out of memory is the commonest QIIME2 failure
        there is, and the one where the tool prints nothing at all: "exited
        with status -9, see its error above" sends people looking for a
        message that doesn't exist."""
        def run(self):
            try:
                raise subprocess.CalledProcessError(-9, ['qiime', 'dada2', 'denoise-paired'])
            except subprocess.CalledProcessError as error:
                raise resume.StepFailed('dada2', Path('/out/logs/dada2.log')) from error
        mocker.patch.object(Pipeline, 'run', run)

        with pytest.raises(SystemExit) as exit_info:
            pipeline_module.main()

        assert exit_info.value.code == ('The "dada2" step failed (qiime was killed by SIGKILL -- usually the system '
                                        'running out of memory). Its complete output is in /out/logs/dada2.log')

    def test_a_failure_that_could_not_be_logged_does_not_name_a_log(self, mocker, argv):
        def run(self):
            try:
                raise subprocess.CalledProcessError(1, ['qiime', 'dada2'])
            except subprocess.CalledProcessError as error:
                raise resume.StepFailed('dada2', None) from error
        mocker.patch.object(Pipeline, 'run', run)
        with pytest.raises(SystemExit) as exit_info:
            pipeline_module.main()
        assert exit_info.value.code == 'The "dada2" step failed (qiime exited with status 1).'

    def test_a_failure_of_this_program_keeps_its_traceback_and_still_ends_with_the_log(self, mocker, argv, capsys):
        def run(self):
            try:
                raise KeyError('a bug in qiime2-its')
            except KeyError as error:
                raise resume.StepFailed('report', Path('/out/logs/report.log')) from error
        mocker.patch.object(Pipeline, 'run', run)

        with pytest.raises(SystemExit) as exit_info:
            pipeline_module.main()

        assert exit_info.value.code == ('The "report" step failed (KeyError). '
                                        'Its complete output is in /out/logs/report.log')
        shown = capsys.readouterr().err
        assert 'Traceback' in shown and 'a bug in qiime2-its' in shown

    def test_an_error_before_any_step_is_not_swallowed(self, mocker, argv):
        """checks() refusing the input, for one: raised as it always was."""
        mocker.patch.object(Pipeline, 'run', side_effect=ValueError('No fastq files found'))
        with pytest.raises(ValueError, match='No fastq files found'):
            pipeline_module.main()


def test_missing_required_argument_exits():
    parser = build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(['-se'])


def test_invalid_taxa_choice_exits():
    parser = build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(REQUIRED + ['-se', '--taxa', 'NotARealTaxon'])


def _make_pipeline(mocker, tmp_path, **overrides):
    """Build a Pipeline (not run) whose checks() pass as it stands."""
    parser = build_parser()
    argv = REQUIRED + ['-se']
    args = parser.parse_args(argv)
    args.input = str(tmp_path)
    args.output = str(tmp_path.parent / (tmp_path.name + '_out'))
    # Real files: checks() verifies both exist and that every fastq sample
    # has a metadata row.
    metadata = tmp_path / 'meta.tsv'
    metadata.write_text('sample-id\tsite\nsample\tA\nsiteC-rep3\tA\nsiteD-rep9\tB\n')
    classifier = tmp_path / 'clf.qza'
    classifier.write_bytes(b'')
    args.metadata = str(metadata)
    args.classifier = str(classifier)
    for key, value in overrides.items():
        setattr(args, key, value)
    pipeline = Pipeline(Settings.from_args(args))
    fq = tmp_path / 'sample_bc_L001_R1_001.fastq.gz'
    with gzip.open(fq, 'wt') as f:
        f.write('@r1\nACGT\n+\nIIII\n')
    pipeline.fastq_list = [fq]
    return pipeline


class TestSafeFilenameComponent:
    def test_leaves_ordinary_column_names_unchanged(self):
        assert _safe_filename_component('host-plant') == 'host-plant'

    def test_replaces_path_separators(self):
        """Regression test: QIIME2 doesn't restrict metadata column names
        from containing '/' (e.g. a real column named "site/plot"), and
        _run_advanced_stats builds output paths directly from the column
        name -- unsanitized, '/' would be interpreted as a subdirectory
        separator instead of a literal character in the filename."""
        assert _safe_filename_component('site/plot') == 'site_plot'
        assert _safe_filename_component('../../etc/passwd') == '.._.._etc_passwd'

    def test_replaces_other_filesystem_significant_characters(self):
        assert _safe_filename_component('treatment (mg/L)') == 'treatment__mg_L_'


class TestPipelineChecks:
    def test_min_len_requires_bbduk_on_path(self, mocker, tmp_path, monkeypatch):
        """Regression test: --min-len/--max-len depend on bbduk.sh, which the
        QIIME2 environment does not install by default -- this must fail
        early with a clear message, not deep inside a subprocess call."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        mocker.patch('qiime2_its.env_checks.shutil.which', return_value=None)
        pipeline = _make_pipeline(mocker, tmp_path, min_len=100)

        with pytest.raises(EnvironmentError, match='bbduk.sh'):
            pipeline.checks()

    def test_min_len_rejects_an_equals_sign_in_the_output_path(self, mocker, tmp_path, monkeypatch):
        """Regression test: BBDuk parses its own arguments as key=value
        pairs -- confirmed empirically against the real bbduk.sh (39.80) --
        so an output path containing "=" (e.g. a date-stamped folder like
        "run=2026-09-18") truncates the out= argument at the "=" and BBDuk
        dies with a cryptic "Can't read file" error deep inside a
        ThreadPoolExecutor worker instead of a clear message here."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        mocker.patch('qiime2_its.env_checks.shutil.which', return_value='/usr/bin/bbduk.sh')
        pipeline = _make_pipeline(mocker, tmp_path, min_len=100, output=str(tmp_path.parent / 'run=2' / 'out'))

        with pytest.raises(ValueError, match='run=2'):
            pipeline.checks()

    def test_its_extraction_requires_itsxpress_on_path(self, mocker, tmp_path, monkeypatch):
        """ITSxpress is installed separately from QIIME2: without this, a
        missing one fails inside a worker thread, once per sample."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        mocker.patch('qiime2_its.env_checks.shutil.which', return_value=None)
        pipeline = _make_pipeline(mocker, tmp_path, extract_its2=True)

        with pytest.raises(EnvironmentError, match='"itsxpress" not found.*conda install'):
            pipeline.checks()

    def test_single_end_refuses_a_sample_with_two_files(self, mocker, tmp_path, monkeypatch):
        """QIIME2's import used to say so first ("Forward and reverse reads
        found"); now that ITS extraction and size filtering come before
        it, they would work through a paired-end folder given with -se."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        r2 = tmp_path / 'sample_bc_L001_R2_001.fastq.gz'
        with gzip.open(r2, 'wt') as f:
            f.write('@r1\nACGT\n+\nIIII\n')
        pipeline.fastq_list = [*pipeline.fastq_list, r2]

        with pytest.raises(ValueError, match=r'more than one fastq file: sample\. Single-end mode.*use "-pe"'):
            pipeline.checks()

    def test_no_itsxpress_check_without_its_extraction(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        mocker.patch('qiime2_its.env_checks.shutil.which', return_value=None)
        _make_pipeline(mocker, tmp_path).checks()  # a 16S run needs neither ITSxpress nor BBDuk

    def test_no_bbduk_check_when_no_size_filtering_requested(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        mocker.patch('qiime2_its.env_checks.shutil.which', return_value=None)
        pipeline = _make_pipeline(mocker, tmp_path)  # min_len/max_len default to 0

        pipeline.checks()  # should not raise despite bbduk.sh being "missing"

    def test_warns_when_declared_env_does_not_match_the_active_one(self, mocker, tmp_path, monkeypatch, capsys):
        """Regression test: -q/--qiime2 was accepted and recorded (for
        provenance) but never actually cross-checked against the real active
        environment -- so declaring one env while a different one was
        actually active went unnoticed, same class of bug already fixed for
        train_unite.py's -q."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path, qiime2='some-other-env')

        pipeline.checks()

        assert 'some-other-env' in capsys.readouterr().out

    def test_no_warning_and_the_active_env_recorded_when_none_is_declared(self, mocker, tmp_path, monkeypatch,
                                                                         capsys):
        """-q is optional now: the active environment is what runs, so it
        is what there is to know."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path, qiime2=None)

        pipeline.checks()

        assert 'Warning' not in capsys.readouterr().out
        assert pipeline.active_env == 'rachis-qiime2-2026.7'

    def test_no_warning_when_declared_env_matches_the_active_one(self, mocker, tmp_path, monkeypatch, capsys):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)  # qiime2 defaults to rachis-qiime2-2026.7 (REQUIRED)

        pipeline.checks()

        assert 'Warning' not in capsys.readouterr().out

    @staticmethod
    def _without_reads(path):
        with gzip.open(path, 'wt'):
            pass
        return path

    def test_a_sample_without_reads_is_kept_with_a_warning(self, mocker, tmp_path, monkeypatch, capsys):
        """A negative control. Through 0.5.0 it was refused here, to be
        taken out of the input folder and the metadata file by hand --
        and before that, ended the run at ITSxpress."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        pipeline.fastq_list.append(self._without_reads(tmp_path / 'siteC-rep3_S7_L001_R1_001.fastq.gz'))

        pipeline.checks()

        assert ('Warning: 1 sample is without a single read: siteC-rep3. Kept in the run, with 0 reads.'
                in capsys.readouterr().out)

    def test_no_warning_when_every_sample_has_reads(self, mocker, tmp_path, monkeypatch, capsys):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        _make_pipeline(mocker, tmp_path).checks()
        assert 'without a single read' not in capsys.readouterr().out

    def test_reads_in_one_file_of_a_pair_only_are_refused(self, mocker, tmp_path, monkeypatch):
        """Not a sample without reads: a pair of files that isn't one."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path, se=False, pe=True)
        pipeline.fastq_list.append(self._without_reads(tmp_path / 'sample_bc_L001_R2_001.fastq.gz'))

        with pytest.raises(ValueError, match=r'reads in one of their two fastq files and none in the other: sample\.'):
            pipeline.checks()

    def test_a_run_in_which_no_sample_has_a_read_is_refused(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        pipeline.fastq_list = [self._without_reads(pipeline.fastq_list[0])]

        with pytest.raises(ValueError, match='None of the fastq files in .* holds a read'):
            pipeline.checks()

    def test_a_zero_byte_file_is_refused_when_qiime2_is_what_reads_it(self, mocker, tmp_path, monkeypatch):
        """QIIME2 imports a gzip file without reads, not a file of zero
        bytes named .gz ("File is uncompressed") -- found out at the import
        unless said here. ITSxpress, BBDuk and -rc write files of their own."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        mocker.patch('qiime2_its.cli.pipeline.env_checks.check_executable')
        zero_bytes = tmp_path / 'siteC-rep3_S7_L001_R1_001.fastq.gz'
        zero_bytes.write_bytes(b'')

        pipeline = _make_pipeline(mocker, tmp_path)
        pipeline.fastq_list.append(zero_bytes)
        with pytest.raises(ValueError, match=r'zero bytes long.*siteC-rep3_S7_L001_R1_001\.fastq\.gz.*'
                                             r'gzip -c /dev/null > FILE'):
            pipeline.checks()

        for processed_first in ({'extract_its2': True}, {'min_len': 100}, {'reverse_complement': True}):
            pipeline = _make_pipeline(mocker, tmp_path, **processed_first)
            pipeline.fastq_list.append(zero_bytes)
            pipeline.checks()

    def test_unpaired_sample_rejected_with_clear_message(self, mocker, tmp_path, monkeypatch):
        """Regression test: a paired-end sample missing its R2 mate used to
        go undetected here and crash later with a bare IndexError inside a
        ThreadPoolExecutor worker (remove_empties_pe_parallel /
        size_select_pe_parallel both index reads[1] with no length check)."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path, se=False, pe=True)
        # Replace the fixture's generic R1-only "sample" with a distinctively
        # named one, so the assertion below can verify the *offending sample
        # id* made it into the message -- not just that the word "sample"
        # (present in the message's own generic wording, "sample(s)") shows
        # up somewhere, which would pass even if the id list were dropped
        # from the message entirely.
        r1 = tmp_path / 'siteD-rep9_S9_L001_R1_001.fastq.gz'
        with gzip.open(r1, 'wt') as f:
            f.write('@r1\nACGT\n+\nIIII\n')
        pipeline.fastq_list = [r1]

        with pytest.raises(ValueError, match='siteD-rep9'):
            pipeline.checks()

    def test_complete_pairs_are_not_rejected(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path, se=False, pe=True)
        r2 = tmp_path / 'sample_bc_L001_R2_001.fastq.gz'
        with gzip.open(r2, 'wt') as f:
            f.write('@r1\nACGT\n+\nIIII\n')
        pipeline.fastq_list.append(r2)

        pipeline.checks()  # should not raise: every sample has both mates

    def test_pairing_check_only_applies_in_paired_end_mode(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)  # se=True (default), single R1-only fastq

        pipeline.checks()  # should not raise: single-end mode doesn't require R2s


    @pytest.mark.parametrize('argument, label', [('metadata', 'metadata'), ('classifier', 'classifier')])
    def test_missing_metadata_or_classifier_file_rejected_up_front(self, mocker, tmp_path, monkeypatch,
                                                                   argument, label):
        """Neither file is read until after DADA2 (metadata) or after
        phylogeny + diversity (classifier) -- a typo in the path used to
        surface only hours into a real run."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path, **{argument: str(tmp_path / 'typo')})

        with pytest.raises(ValueError, match=f'{label} file does not exist'):
            pipeline.checks()

    def test_output_folder_inside_the_input_folder_rejected(self, mocker, tmp_path, monkeypatch):
        """QIIME2's Casava importer refuses an input folder containing any
        subfolder, and a nested output folder's exported_reads/ would be
        picked up as input on a re-run."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path, output=str(tmp_path / 'qiime2_out'))

        with pytest.raises(ValueError, match='must not be the input folder or inside'):
            pipeline.checks()

    def test_output_folder_equal_to_the_input_folder_rejected(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path, output=str(tmp_path))

        with pytest.raises(ValueError, match='must not be the input folder or inside'):
            pipeline.checks()

    def test_symlinked_fastq_files_are_not_mistaken_for_subfolder_files(self, mocker, tmp_path, monkeypatch):
        """Regression test (0.3.1): the subfolder check resolved each *file*,
        following its symlink, so a flat input folder of symlinks to fastq
        files stored elsewhere -- a common layout QIIME2 imports fine, and
        what the error message itself recommends -- was rejected."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        storage = tmp_path.parent / (tmp_path.name + '_storage')
        storage.mkdir()
        real = storage / 'siteC-rep3_S7_L001_R1_001.fastq.gz'
        with gzip.open(real, 'wt') as f:
            f.write('@r1\nACGT\n+\nIIII\n')
        link = tmp_path / real.name
        link.symlink_to(real)
        pipeline.fastq_list.append(link)

        pipeline.checks()  # should not raise

    def test_columns_colliding_once_sanitized_for_file_names_rejected(self, mocker, tmp_path, monkeypatch):
        """ "Host Plant" and "Host_Plant" would both write
        beta-group-significance-Host_Plant-*.qzv, overwriting each other."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        Path(pipeline.settings.metadata_file).write_text('sample-id\tHost Plant\tHost_Plant\nsample\tA\tB\n')

        with pytest.raises(ValueError, match='"Host Plant" / "Host_Plant"'):
            pipeline.checks()

    def test_fastq_in_a_subfolder_rejected_unless_reverse_complementing(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        nested = tmp_path / 'run1' / 'siteC-rep3_S7_L001_R1_001.fastq.gz'
        nested.parent.mkdir()
        with gzip.open(nested, 'wt') as f:
            f.write('@r1\nACGT\n+\nIIII\n')
        pipeline.fastq_list.append(nested)

        with pytest.raises(ValueError, match='run1'):
            pipeline.checks()

        pipeline.settings = dataclasses.replace(pipeline.settings, reverse_complement=True)
        pipeline.checks()  # -rc flattens every file into rc_reads/ first

    def test_sample_missing_from_metadata_rejected_up_front(self, mocker, tmp_path, monkeypatch):
        """QIIME2 refuses a feature table with sample IDs absent from the
        metadata, but only at `feature-table summarize` -- after DADA2."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        extra = tmp_path / 'notInMetadata_S3_L001_R1_001.fastq.gz'
        with gzip.open(extra, 'wt') as f:
            f.write('@r1\nACGT\n+\nIIII\n')
        pipeline.fastq_list.append(extra)

        with pytest.raises(ValueError, match='notInMetadata'):
            pipeline.checks()


class TestAdvancedStatsAreBestEffort:
    def test_a_failing_beta_group_significance_column_does_not_abort_the_run(self, mocker, tmp_path, monkeypatch,
                                                                                 capsys):
        """Eligibility is computed from the metadata file; QIIME2 decides
        for itself (e.g. after dropping samples below the sampling depth).
        One refused column used to kill a run that was already past DADA2."""
        import subprocess
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        pipeline.settings.output_folder.mkdir(parents=True)
        core = pipeline.settings.output_folder / 'core-metrics-results'
        core.mkdir()
        (core / 'bray_curtis_distance_matrix.qza').write_bytes(b'')
        Path(pipeline.settings.metadata_file).write_text(
            'sample-id\tsite\ns1\tA\ns2\tA\ns3\tB\ns4\tB\n')
        pipeline.sample_dict = {f's{i}': [] for i in range(1, 5)}
        pipeline.steps = resume.StepRunner(pipeline.settings.output_folder, 'test', environment='env')
        for upstream in ('core_diversity', 'metadata', 'export_frequencies', 'dada2', 'taxonomy', 'taxonomy_biom'):
            pipeline.steps.add_input(upstream, 'token')
        wrapper = mocker.patch('qiime2_its.cli.pipeline.qiime_wrapper')
        wrapper.beta_group_significance.side_effect = subprocess.CalledProcessError(1, 'qiime')

        pipeline._run_advanced_stats('table.qza', 'taxonomy.qza')

        assert 'Skipping bray_curtis group significance for "site"' in capsys.readouterr().out
        wrapper.taxa_collapse.assert_called_once()  # carried on past the failure


    def test_beta_group_significance_is_given_values_without_slashes(self, mocker, tmp_path, monkeypatch):
        """QIIME2 fails on a date like "5/26/2024" (see metadata_utils.
        write_column_without_slashes()); other columns get the user's file."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        out = pipeline.settings.output_folder
        (out / 'core-metrics-results').mkdir(parents=True)
        (out / 'core-metrics-results' / 'bray_curtis_distance_matrix.qza').write_bytes(b'')
        metadata = Path(pipeline.settings.metadata_file)
        metadata.write_text('sample-id\tsite\tdate\ns1\tA\t5/26/2024\ns2\tA\t5/26/2024\n'
                            's3\tB\t6/2/2024\ns4\tB\t6/2/2024\n')
        pipeline.sample_dict = {f's{i}': [] for i in range(1, 5)}
        pipeline.steps = resume.StepRunner(out, 'test', environment='env')
        for upstream in ('core_diversity', 'metadata', 'export_frequencies', 'dada2', 'taxonomy', 'taxonomy_biom'):
            pipeline.steps.add_input(upstream, 'token')
        wrapper = mocker.patch('qiime2_its.cli.pipeline.qiime_wrapper')
        given = {}
        wrapper.beta_group_significance.side_effect = (
            lambda _distances, metadata_file, column, _output: given.update({column: Path(metadata_file).read_text()}))

        pipeline._run_advanced_stats('table.qza', 'taxonomy.qza')

        assert given['site'] == metadata.read_text()
        assert '5-26-2024' in given['date'] and '/' not in given['date']


class TestAdvancedStatsFeedTheReportTables:
    """`qiime tools export` is faked to write, where the pipeline asks it
    to, the file each kind of artifact exports to; the tables are then
    computed for real. What's tested is that the pipeline puts every
    export where report_tables.py looks for it: with QIIME2 mocked away
    everywhere else, renaming a folder on one side only would pass every
    other unit test and leave the report without its statistics."""

    EXPORTED_AS = {
        '_vector.qza': ('alpha-diversity.tsv', '\tvalue\ns1\t1.0\ns2\t2.0\ns3\t3.0\ns4\t4.0\n'),
        '_distance_matrix.qza': ('distance-matrix.tsv', '\ts1\ts2\ts3\ts4\ns1\t0\t1\t2\t2\ns2\t1\t0\t2\t2\n'
                                                        's3\t2\t2\t0\t1\ns4\t2\t2\t1\t0\n'),
        '_pcoa_results.qza': ('ordination.txt', 'Eigvals\t0\n'),
        'predictions.qza': ('predictions.tsv', 'SampleID\tprediction\ns1\tA\ns3\tA\n'),
        'test_targets.qza': ('true_targets.tsv', 'sample-id\tsite\ns1\tA\ns3\tB\n'),
    }

    @pytest.fixture
    def pipeline(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        pipeline = _make_pipeline(mocker, tmp_path)
        out = pipeline.settings.output_folder
        core = out / 'core-metrics-results'
        core.mkdir(parents=True)
        for metric in report_tables.ALPHA_METRICS:
            (core / f'{metric}_vector.qza').write_bytes(b'')
        for metric in report_tables.BETA_METRICS:
            (core / f'{metric}_distance_matrix.qza').write_bytes(b'')
            (core / f'{metric}_pcoa_results.qza').write_bytes(b'')
        Path(pipeline.settings.metadata_file).write_text('sample-id\tsite\ns1\tA\ns2\tA\ns3\tB\ns4\tB\n')
        pipeline.sample_dict = {f's{i}': [] for i in range(1, 5)}
        pipeline.steps = resume.StepRunner(out, 'test', environment='env')
        for upstream in ('core_diversity', 'metadata', 'export_frequencies', 'dada2', 'taxonomy', 'taxonomy_biom'):
            pipeline.steps.add_input(upstream, 'token')

        def export(qza, folder):
            name, content = next(exported for suffix, exported in self.EXPORTED_AS.items()
                                 if str(qza).endswith(suffix))
            Path(folder).mkdir(parents=True, exist_ok=True)
            (Path(folder) / name).write_text(content)
        pipeline.wrapper = mocker.patch('qiime2_its.cli.pipeline.qiime_wrapper')
        pipeline.wrapper.export.side_effect = export
        return pipeline

    def test_every_table_gets_its_rows(self, pipeline):
        out = pipeline.settings.output_folder
        pipeline._run_advanced_stats('table.qza', 'taxonomy.qza')

        assert set(report_tables.read_alpha_diversity(out)) == set(report_tables.ALPHA_METRICS)
        assert ([(test['metric'], test['column']) for test in report_tables.read_alpha_group_significance(out)]
                == [(metric, 'site') for metric in report_tables.ALPHA_METRICS])
        assert ([(test['column'], test['metric']) for test in report_tables.read_beta_group_significance(out)]
                == [('site', metric) for metric in report_tables.BETA_METRICS])
        assert report_tables.read_classifier_accuracy(out) == [
            {'column': 'site', 'overall_accuracy': 0.5, 'baseline_accuracy': 0.5, 'accuracy_ratio': 1.0}]

    def test_qiime2_refusing_the_alpha_visualization_does_not_end_the_run(self, pipeline, capsys):
        """The up-front check counts every sample with reads; QIIME2 only
        those at or above the sampling depth, and refuses the whole
        metadata file when no column is left to compare among them. The
        report's own table is computed regardless (here: with its rows)."""
        pipeline.wrapper.alpha_group_significance.side_effect = subprocess.CalledProcessError(1, 'qiime')

        pipeline._run_advanced_stats('table.qza', 'taxonomy.qza')

        assert 'Skipping shannon group significance' in capsys.readouterr().out
        out = pipeline.settings.output_folder
        assert len(report_tables.read_alpha_group_significance(out)) == len(report_tables.ALPHA_METRICS)
        assert report_tables.read_beta_group_significance(out) != []

    def test_a_classifier_that_fails_to_train_is_skipped_not_exported(self, pipeline, capsys):
        pipeline.wrapper.classify_samples.side_effect = subprocess.CalledProcessError(1, 'qiime')
        pipeline._run_advanced_stats('table.qza', 'taxonomy.qza')

        assert 'Skipping classifier for "site"' in capsys.readouterr().out
        exported = [str(call.args[0]) for call in pipeline.wrapper.export.call_args_list]
        assert not any('predictions' in qza or 'test_targets' in qza for qza in exported)
        assert report_tables.read_classifier_accuracy(pipeline.settings.output_folder) == []

    def test_a_classifier_whose_results_cannot_be_exported_is_skipped_too(self, pipeline, capsys):
        """Still best-effort: nothing about one column's classifier may
        end a run that has everything else."""
        real_export = pipeline.wrapper.export.side_effect

        def export(qza, folder):
            if str(qza).endswith('predictions.qza'):
                raise subprocess.CalledProcessError(1, 'qiime')
            real_export(qza, folder)
        pipeline.wrapper.export.side_effect = export

        pipeline._run_advanced_stats('table.qza', 'taxonomy.qza')

        assert 'Skipping classifier for "site"' in capsys.readouterr().out
        assert report_tables.read_classifier_accuracy(pipeline.settings.output_folder) == []
        assert report_tables.read_beta_group_significance(pipeline.settings.output_folder) != []


class TestThreadsAreHonored:
    def _run(self, mocker, tmp_path, monkeypatch, *extra, threads=2):
        """A whole run with every external tool mocked; returns the mocked
        qiime_wrapper."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        parser = build_parser()
        fq = tmp_path / 'in' / 'sample_bc_L001_R1_001.fastq.gz'
        fq.parent.mkdir()
        with gzip.open(fq, 'wt') as f:
            f.write('@r1\nACGT\n+\nIIII\n')
        metadata = tmp_path / 'meta.tsv'
        metadata.write_text('sample-id\tsite\nsample\tA\n')
        classifier = tmp_path / 'clf.qza'
        classifier.write_bytes(b'')
        args = parser.parse_args(['-q', 'rachis-qiime2-2026.7', '-i', str(fq.parent), '-o', str(tmp_path / 'out'),
                                  '-m', str(metadata), '-c', str(classifier), '-se', '-t', str(threads),
                                  '--skip-advanced-stats', '--skip-report', *extra])
        mocker.patch('qiime2_its.cli.pipeline.env_checks.clamp_cpu', return_value=threads)
        wrapper = mocker.patch('qiime2_its.cli.pipeline.qiime_wrapper')
        mocker.patch('qiime2_its.cli.pipeline.biom_utils')
        mocker.patch('qiime2_its.cli.pipeline.report_tables.write_rarefaction_table')
        mocker.patch.object(Pipeline, '_write_run_metadata')

        Pipeline(Settings.from_args(args)).run()
        return wrapper

    def test_phylogeny_and_classification_use_the_requested_thread_count(self, mocker, tmp_path, monkeypatch):
        """Regression test: both steps used to take every core on the
        machine ('auto' / n_jobs=0) regardless of -t/--threads."""
        wrapper = self._run(mocker, tmp_path, monkeypatch)

        assert wrapper.phylogeny.call_args.kwargs['n_threads'] == 2
        assert wrapper.classify.call_args.kwargs['n_jobs'] == 2

    def test_classification_uses_the_workers_that_fit_in_memory(self, mocker, tmp_path, monkeypatch, capsys):
        """As many classifier workers as threads needed 230 GB with a full
        UNITE classifier and -t 40: on a machine with the cores and not the
        memory, the step was killed after hours of ITSxpress and DADA2."""
        fit_jobs = mocker.patch('qiime2_its.cli.pipeline.classifier_memory.fit_jobs',
                                return_value=(3, 'Taxonomy classification: 3 workers instead of the 16.'))
        wrapper = self._run(mocker, tmp_path, monkeypatch, threads=16)

        assert fit_jobs.call_args.args[0] == 16
        assert fit_jobs.call_args.args[1].endswith('clf.qza') and fit_jobs.call_args.args[2].name == 'rep-seqs.qza'
        assert wrapper.classify.call_args.kwargs['n_jobs'] == 3
        assert wrapper.phylogeny.call_args.kwargs['n_threads'] == 16  # only classification is lowered
        assert 'Taxonomy classification: 3 workers instead of the 16.' in capsys.readouterr().out

    def test_an_estimate_that_fails_does_not_fail_the_step(self, mocker, tmp_path, monkeypatch, capsys):
        """It is advice. Failing on it would fail the run after DADA2, and
        again on every retry, for something the run can do without."""
        mocker.patch('qiime2_its.cli.pipeline.classifier_memory.fit_jobs',
                     side_effect=UnicodeDecodeError('utf-8', b'\xe9', 0, 1, 'invalid continuation byte'))
        wrapper = self._run(mocker, tmp_path, monkeypatch, threads=16)

        assert wrapper.classify.call_args.kwargs['n_jobs'] == 16
        out = capsys.readouterr().out
        assert 'memory needs could not be estimated (UnicodeDecodeError' in out and 'using the 16 workers' in out

    def test_jobs_taxonomy_is_used_as_given(self, mocker, tmp_path, monkeypatch):
        fit_jobs = mocker.patch('qiime2_its.cli.pipeline.classifier_memory.fit_jobs')
        wrapper = self._run(mocker, tmp_path, monkeypatch, '--jobs-taxonomy', '12', threads=4)

        fit_jobs.assert_not_called()
        assert wrapper.classify.call_args.kwargs['n_jobs'] == 12


class TestWriteRunMetadata:
    def test_records_the_actual_active_env_not_the_declared_one(self, mocker, tmp_path, monkeypatch):
        """Regression test: checks() already warns when -q/--qiime2 doesn't
        match the real active environment, but _write_run_metadata() used to
        record self.qiime2_env (the possibly-stale declared value) in
        run_metadata.json regardless -- defeating the point of a
        provenance/audit record."""
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2027.1')
        pipeline = _make_pipeline(mocker, tmp_path, qiime2='rachis-qiime2-2026.7')
        pipeline.checks()  # sets self.active_env

        mocker.patch('qiime2_its.cli.pipeline.qiime_wrapper.qiime_info', return_value='')
        mocker.patch('qiime2_its.cli.pipeline.size_filter.bbduk_version', return_value=None)
        mocker.patch('qiime2_its.cli.pipeline.provenance.write_run_metadata')
        build_metadata = mocker.patch('qiime2_its.cli.pipeline.provenance.build_run_metadata')

        pipeline._write_run_metadata()

        assert build_metadata.call_args.kwargs['conda_env'] == 'rachis-qiime2-2027.1'


class TestResume:
    """Which steps a second run into the same output folder redoes. QIIME2
    is mocked, so each step's outputs are faked as empty files: what's
    tested is the dependencies the pipeline declares between its steps."""

    ALL_CORE = {'import', 'read_counts', 'demux_summary', 'dada2', 'export_biom', 'table_summary', 'seq_summary',
                'phylogeny',
                'core_diversity', 'rarefaction', 'taxonomy', 'taxonomy_biom', 'barplot', 'rarefaction_table',
                'export_frequencies', 'export_dada2_stats'}
    # Everything computed from the core-metrics results...
    FROM_DIVERSITY = {'alpha_group_significance', 'export_alpha_vectors', 'alpha_tables',
                      'beta_group_significance', 'export_ordinations', 'beta_table'}
    ADVANCED = FROM_DIVERSITY | {'taxa_collapse', 'sample_classifiers', 'classifier_table'}

    @pytest.fixture
    def run(self, mocker, tmp_path, monkeypatch):
        monkeypatch.setenv('CONDA_DEFAULT_ENV', 'rachis-qiime2-2026.7')
        in_folder = tmp_path / 'in'
        in_folder.mkdir()
        for sample in ('s1', 's2', 's3', 's4'):
            with gzip.open(in_folder / f'{sample}_bc_L001_R1_001.fastq.gz', 'wt') as f:
                f.write(f'@{sample}\nACGT\n+\nIIII\n')
        (tmp_path / 'meta.tsv').write_text('sample-id\tsite\ns1\tA\ns2\tA\ns3\tB\ns4\tB\n')
        (tmp_path / 'clf.qza').write_bytes(b'classifier')

        wrapper = mocker.patch('qiime2_its.cli.pipeline.qiime_wrapper')
        wrapper.qiime_info.return_value = 'System versions\nq2cli version: 2026.7.0\n'
        mocker.patch('qiime2_its.cli.pipeline.biom_utils')
        mocker.patch('qiime2_its.cli.pipeline.size_filter.bbduk_version', return_value=None)
        # They read the exports QIIME2 would have written; tested in test_report_tables.py.
        for writer in ('write_rarefaction_table', 'write_alpha_tables', 'write_beta_table',
                       'write_classifier_table', 'write_read_counts'):
            mocker.patch(f'qiime2_its.cli.pipeline.report_tables.{writer}')

        real_step = resume.StepRunner.step

        def step_faking_outputs(self, name, description, action, *, outputs, **kwargs):
            def fake_action():
                action()
                for output in outputs:
                    path = self.output_folder / output.replace('*', 'site')
                    if '.' in path.name:
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.write_text('')
                    else:  # the pipeline's folder outputs have no extension
                        path.mkdir(parents=True, exist_ok=True)
            return real_step(self, name, description, fake_action, outputs=outputs, **kwargs)
        mocker.patch.object(resume.StepRunner, 'step', step_faking_outputs)

        def run(*extra):
            """Run the pipeline; returns the names of the steps it actually ran."""
            args = build_parser().parse_args(
                ['-q', 'rachis-qiime2-2026.7', '-i', str(in_folder), '-o', str(tmp_path / 'out'),
                 '-m', str(tmp_path / 'meta.tsv'), '-c', str(tmp_path / 'clf.qza'), '-se', '--skip-report',
                 *extra])
            pipeline = Pipeline(Settings.from_args(args))
            pipeline.run()
            return {entry['step'] for entry in pipeline.steps.summary() if entry['status'] == resume.EXECUTED}
        run.tmp_path = tmp_path
        run.wrapper = wrapper
        return run

    def test_a_qiime2_without_the_seed_options_is_refused_before_any_work(self, run):
        """An older QIIME2 would only say so at core diversity, after
        DADA2 -- and never for the sample classifiers, which are
        best-effort: every one of them would just be "skipped"."""
        run.wrapper.has_option.side_effect = lambda action, option: option != '--p-random-seed'
        with pytest.raises(ValueError, match=r'too old for --seed.*core-metrics-phylogenetic.*--p-random-seed'):
            run()
        run.wrapper.import_fastq_se.assert_not_called()

    def test_the_seed_options_are_only_looked_up_for_a_new_output_folder(self, run):
        """Two `qiime ... --help` calls: nothing next to a first run, most
        of the time taken by a resumed one that has nothing left to do."""
        run()
        assert run.wrapper.has_option.call_count == 2
        run()
        assert run.wrapper.has_option.call_count == 2

    def test_first_run_runs_every_step_and_an_identical_second_run_none(self, run):
        assert run() == self.ALL_CORE | self.ADVANCED
        assert run() == set()

    def test_thread_and_parallelism_settings_redo_nothing(self, run):
        run()
        assert run('-t', '2', '-p', '2') == set()

    def test_sampling_depth_redoes_only_the_diversity_steps(self, run):
        run()
        assert run('--sampling-depth', '50') == {'core_diversity'} | self.FROM_DIVERSITY

    def test_rarefaction_is_given_column_names_without_slashes(self, run, capsys):
        """QIIME2 fails on a categorical column named "site/plot" (see
        metadata_utils.write_without_slashes_in_column_names())."""
        (run.tmp_path / 'meta.tsv').write_text('sample-id\tsite/plot\ns1\tA\ns2\tA\ns3\tB\ns4\tB\n')
        given = []
        run.wrapper.rarefaction.side_effect = lambda metadata_file, *_args, **_kwargs: given.append(
            Path(metadata_file).read_text())

        run()

        assert given == ['sample-id\tsite-plot\ns1\tA\ns2\tA\ns3\tB\ns4\tB\n']
        assert 'In alpha-rarefaction.qzv, "site/plot" is "site-plot"' in capsys.readouterr().out
        # Every other action is given the user's own file.
        assert run.wrapper.core_diversity.call_args.args[1] == str(run.tmp_path / 'meta.tsv')

    def test_rarefaction_depth_redoes_only_the_rarefaction_plot_and_curve(self, run):
        run()
        assert run('--max-rarefaction-depth', '500') == {'rarefaction', 'rarefaction_table'}

    def test_another_seed_redoes_what_is_random_and_what_follows_from_it(self, run):
        """The rarefaction behind the diversity metrics, the sample
        classifiers, PERMANOVA's permutations -- not DADA2, the phylogeny
        or the taxonomy, which have nothing random to seed."""
        run()
        assert run('--seed', '7') == ({'core_diversity', 'sample_classifiers', 'classifier_table'}
                                      | self.FROM_DIVERSITY)

    def test_the_seed_reaches_every_random_step(self, run):
        run('--seed', '7')
        assert run.wrapper.core_diversity.call_args.kwargs['random_seed'] == 7
        assert run.wrapper.classify_samples.call_args.kwargs['random_state'] == 7
        from qiime2_its.cli import pipeline as pipeline_module
        assert pipeline_module.report_tables.write_beta_table.call_args.args[3] == 7

    def test_a_dada2_setting_keeps_the_import_and_redoes_the_rest(self, run):
        run()
        assert run('--max-ee', '5') == (self.ALL_CORE | self.ADVANCED) - {'import', 'read_counts', 'demux_summary'}

    def test_an_edited_metadata_file_keeps_denoising_phylogeny_and_taxonomy(self, run):
        run()
        (run.tmp_path / 'meta.tsv').write_text('sample-id\tsite\ns1\tA\ns2\tB\ns3\tA\ns4\tB\n')
        assert run() == ({'table_summary', 'core_diversity', 'rarefaction', 'barplot', 'export_frequencies',
                          'sample_classifiers', 'classifier_table'} | self.FROM_DIVERSITY)

    def test_another_classifier_redoes_only_what_uses_the_taxonomy(self, run):
        run()
        (run.tmp_path / 'clf.qza').write_bytes(b'another classifier')
        # (rarefaction_table: its feature counts come from the same TSV
        # export the taxonomy is merged into.)
        assert run() == {'taxonomy', 'taxonomy_biom', 'barplot', 'taxa_collapse', 'rarefaction_table'}

    def test_a_changed_fastq_file_redoes_everything(self, run):
        run()
        with gzip.open(run.tmp_path / 'in' / 's1_bc_L001_R1_001.fastq.gz', 'wt') as f:
            f.write('@s1\nTTTT\n+\nIIII\n')
        assert run() == self.ALL_CORE | self.ADVANCED

    def test_another_qiime2_release_redoes_everything(self, run):
        run()
        run.wrapper.qiime_info.return_value = 'System versions\nq2cli version: 2027.1.0\n'
        assert run() == self.ALL_CORE | self.ADVANCED

    def test_restart_redoes_everything(self, run):
        run()
        assert run('--restart') == self.ALL_CORE | self.ADVANCED

    @pytest.fixture
    def its(self, mocker):
        """ITSxpress and what follows it, mocked: (trim_parallel, remove_empties)."""
        mocker.patch('qiime2_its.cli.pipeline.env_checks.check_executable')
        return (mocker.patch('qiime2_its.cli.pipeline.itsxpress_wrapper.trim_parallel'),
                mocker.patch('qiime2_its.cli.pipeline.fastq_utils.remove_empties_se_parallel'))

    def test_its_extraction_trims_the_fastq_files_and_imports_once(self, run, its, mocker):
        """Through 0.4.1: import, trim inside QIIME2 one sample after the
        other, export, import again -- 2 h 33 min of a 3 h 24 min run."""
        mocker.patch('qiime2_its.cli.pipeline.env_checks.clamp_cpu', return_value=8)  # whatever this machine has
        trim_parallel, remove_empties = its
        out = run.tmp_path / 'out'
        run()
        executed = run('--extract-its2', '-t', '8', '-p', '4')

        assert {'extract_its', 'import', 'read_counts', 'dada2'} <= executed
        assert not {'import_raw', 'export_reads'} & executed
        samples, folder, region, taxa, cpu, parallel = trim_parallel.call_args.args
        assert {sample: [path.name for path in reads] for sample, reads in samples.items()} == {
            sample: [f'{sample}_bc_L001_R1_001.fastq.gz'] for sample in ('s1', 's2', 's3', 's4')}
        assert (folder, region, taxa, cpu, parallel) == (out / 'its_reads', 'ITS2', 'Fungi', 8, 4)
        assert trim_parallel.call_args.kwargs == {'paired': False}
        remove_empties.assert_called_once()
        assert run.wrapper.import_fastq_se.call_args.args == (out / 'its_reads', out / 'demux-seqs.qza')
        assert not (out / 'raw-demux-seqs.qza').exists() and not (out / 'its-demux-seqs.qza').exists()

    @staticmethod
    def _trimming_to(write_fastq, reads_left):
        """ITSxpress, leaving each sample `reads_left(sample)` reads."""
        def trim_parallel(samples, folder, *args, **kwargs):
            folder.mkdir(parents=True, exist_ok=True)
            for sample, reads in samples.items():
                write_fastq(folder / reads[0].name, [('@r', 'ACGT', 'IIII')] * reads_left(sample), gz=True)
        return trim_parallel

    def test_a_sample_left_without_reads_by_its_extraction_is_named_and_kept(self, run, its, write_fastq, capsys):
        """A negative control: imported with the others, 0 reads from here on."""
        its[0].side_effect = self._trimming_to(write_fastq, lambda sample: 0 if sample == 's4' else 2)
        out = run.tmp_path / 'out'

        assert {'extract_its', 'import', 'dada2'} <= run('--extract-its2')

        assert '\tNo reads left after ITS extraction (kept in the run, with 0 reads): s4\n' in capsys.readouterr().out
        assert run.wrapper.import_fastq_se.call_args.args == (out / 'its_reads', out / 'demux-seqs.qza')
        assert (out / 'its_reads' / 's4_bc_L001_R1_001.fastq.gz').exists()

    def test_no_sample_left_with_reads_stops_before_the_import(self, run, its, write_fastq):
        """The wrong --taxa, the wrong region. DADA2 says, later, that
        "trunc_len (0) may be longer than read lengths"."""
        its[0].side_effect = self._trimming_to(write_fastq, lambda sample: 0)

        with pytest.raises(resume.StepFailed) as failure:
            run('--extract-its2')

        assert failure.value.step == 'import'
        assert str(failure.value.__cause__) == (
            'No sample has a read left after ITS extraction: nothing to import. '
            'Check --taxa and the region against the primers used.')
        run.wrapper.import_fastq_se.assert_not_called()

    def test_another_itsxpress_redoes_the_extraction(self, run, its, itsxpress_version):
        run('--extract-its2')
        assert run('--extract-its2') == set()
        itsxpress_version.return_value = '2.3.0'
        assert {'extract_its', 'import', 'dada2'} <= run('--extract-its2')

    def test_size_filtering_alone_reads_the_input_files(self, run, mocker):
        """It used to take an import and an export to get from the input
        fastq files to... fastq files BBDuk could read."""
        mocker.patch('qiime2_its.cli.pipeline.env_checks.check_executable')
        size_select = mocker.patch('qiime2_its.cli.pipeline.size_filter.size_select_se_parallel')
        out = run.tmp_path / 'out'
        executed = run('--min-len', '100')

        assert {'size_filter', 'import'} <= executed and 'import_raw' not in executed
        fastq_list, folder = size_select.call_args.args[:2]
        assert sorted(path.name for path in fastq_list) == [f's{n}_bc_L001_R1_001.fastq.gz' for n in '1234']
        assert all(path.parent == run.tmp_path / 'in' for path in fastq_list)
        assert folder == out / 'size_filtered'
        assert run.wrapper.import_fastq_se.call_args.args == (out / 'size_filtered', out / 'demux-seqs.qza')

    def test_size_filtering_after_its_extraction_reads_the_trimmed_files(self, run, its, mocker, write_fastq):
        size_select = mocker.patch('qiime2_its.cli.pipeline.size_filter.size_select_se_parallel')
        out = run.tmp_path / 'out'
        its[0].side_effect = lambda samples, folder, *args, **kwargs: [
            write_fastq(folder.mkdir(parents=True, exist_ok=True) or folder / reads[0].name,
                        [('@r', 'ACGT', 'IIII')], gz=True) for reads in samples.values()]
        run('--extract-its2', '--max-len', '300')

        fastq_list = size_select.call_args.args[0]
        assert len(fastq_list) == 4 and all(path.parent == out / 'its_reads' for path in fastq_list)

    @pytest.mark.parametrize('options, stages', [
        ((), ['input']),
        (('--extract-its2',), ['input', 'its_extracted']),
        (('--min-len', '100'), ['input', 'size_filtered']),
        (('--extract-its2', '--min-len', '100'), ['input', 'its_extracted', 'size_filtered']),
    ])
    def test_reads_are_counted_after_each_step_before_the_import(self, run, its, mocker, options, stages):
        mocker.patch('qiime2_its.cli.pipeline.size_filter.size_select_se_parallel')
        run(*options)
        write_read_counts = pipeline_module.report_tables.write_read_counts
        out, counted = write_read_counts.call_args.args
        assert out == run.tmp_path / 'out'
        assert [name for name, _samples in counted] == stages
        assert sorted(counted[0][1]) == ['s1', 's2', 's3', 's4']  # the input files, by sample

    def test_skipping_the_advanced_stats_keeps_an_earlier_runs_while_still_valid(self, run):
        out = run.tmp_path / 'out'
        run()
        assert run('--skip-advanced-stats') == set()
        assert (out / 'alpha-group-significance-site.qzv').exists()
        assert (out / 'sample-classifier-site').exists()
        assert run() == set()  # asked for again: nothing to compute

    def test_skipping_the_advanced_stats_removes_those_a_change_made_stale(self, run):
        """The report is built from whatever the folder holds: stats of
        another sampling depth would be shown as this run's."""
        out = run.tmp_path / 'out'
        run()
        assert run('--skip-advanced-stats', '--sampling-depth', '50') == {'core_diversity'}
        assert not (out / 'alpha-group-significance-site.qzv').exists()
        assert not (out / 'beta-group-significance-site.qzv').exists()
        assert (out / 'core-metrics-results').exists()
        # Not computed from the diversity results: still valid, kept.
        assert (out / 'sample-classifier-site').exists()
        assert (out / 'table-genus.qza').exists()
        assert run('--sampling-depth', '50') == self.FROM_DIVERSITY

    def test_switching_off_its_extraction_removes_its_intermediates(self, run, its):
        out = run.tmp_path / 'out'
        run('--extract-its2')
        assert (out / 'its_reads').exists()
        executed = run()
        assert {'import', 'read_counts', 'dada2'} <= executed
        assert not (out / 'its_reads').exists()
        assert (out / 'demux-seqs.qza').exists()

    def test_run_metadata_records_which_steps_were_kept(self, run):
        run()
        run('--sampling-depth', '50')
        steps = json.loads((run.tmp_path / 'out' / 'run_metadata.json').read_text())['steps']
        status = {entry['step']: entry['status'] for entry in steps}
        assert status['dada2'] == 'reused'
        assert status['core_diversity'] == 'run'

    def test_a_report_is_rebuilt_on_every_run(self, run, mocker):
        build_report = mocker.patch('qiime2_its.cli.pipeline.report.build_report')
        run()
        build_report.assert_not_called()  # the fixture passes --skip-report

        args = build_parser().parse_args(
            ['-q', 'rachis-qiime2-2026.7', '-i', str(run.tmp_path / 'in'), '-o', str(run.tmp_path / 'out'),
             '-m', str(run.tmp_path / 'meta.tsv'), '-c', str(run.tmp_path / 'clf.qza'), '-se'])
        for _ in range(2):
            pipeline = Pipeline(Settings.from_args(args))
            pipeline.run()
            assert [e['status'] for e in pipeline.steps.summary() if e['step'] == 'report'] == ['run']
        assert build_report.call_count == 2

    def test_skip_report_keeps_an_earlier_report_only_while_nothing_changed(self, run, mocker):
        mocker.patch('qiime2_its.cli.pipeline.report.build_report')
        out = run.tmp_path / 'out'
        Pipeline(Settings.from_args(build_parser().parse_args(
            ['-q', 'rachis-qiime2-2026.7', '-i', str(run.tmp_path / 'in'), '-o', str(out),
             '-m', str(run.tmp_path / 'meta.tsv'), '-c', str(run.tmp_path / 'clf.qza'), '-se']))).run()
        assert (out / 'report.pdf').exists()
        run()  # the fixture passes --skip-report
        assert (out / 'report.pdf').exists()
        run('--max-rarefaction-depth', '500')
        assert not (out / 'report.pdf').exists()
