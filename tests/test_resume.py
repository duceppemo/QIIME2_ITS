import json
import os

import pytest

from qiime2_its import resume


def _runner(tmp_path, environment='env', restart=False):
    runner = resume.StepRunner(tmp_path, '1.2.3', environment=environment, restart=restart)
    runner.add_input('reads', 'reads-v1')
    return runner


def _writes(tmp_path, name, calls):
    """An action that writes `name` in the output folder and logs the call."""
    def action():
        calls.append(name)
        (tmp_path / name).write_text('x')
    return action


def _two_steps(tmp_path, calls, first_params=None, reads='reads-v1', **runner_kwargs):
    """Declare "first" (reads -> first.txt) then "second" (first -> second.txt)."""
    runner = _runner(tmp_path, **runner_kwargs)
    runner.add_input('reads', reads)
    runner.step('first', 'First', _writes(tmp_path, 'first.txt', calls), needs=['reads'],
                outputs=['first.txt'], params=first_params)
    runner.step('second', 'Second', _writes(tmp_path, 'second.txt', calls), needs=['first'],
                outputs=['second.txt'])
    return runner


class TestStepReuse:
    def test_a_completed_step_is_not_run_again(self, tmp_path, capsys):
        calls = []
        _two_steps(tmp_path, calls)
        assert calls == ['first.txt', 'second.txt']

        runner = _two_steps(tmp_path, calls)
        assert calls == ['first.txt', 'second.txt']
        assert [entry['status'] for entry in runner.summary()] == [resume.REUSED, resume.REUSED]
        assert 'First: already done, kept.' in capsys.readouterr().out

    def test_a_changed_setting_redoes_the_step_and_everything_after_it(self, tmp_path, capsys):
        calls = []
        _two_steps(tmp_path, calls, first_params={'depth': 10})
        calls.clear()
        _two_steps(tmp_path, calls, first_params={'depth': 20})
        assert calls == ['first.txt', 'second.txt']
        assert 'First... (redoing: its inputs or settings changed)' in capsys.readouterr().out

    def test_a_changed_input_redoes_what_depends_on_it(self, tmp_path):
        calls = []
        _two_steps(tmp_path, calls)
        calls.clear()
        _two_steps(tmp_path, calls, reads='reads-v2')
        assert calls == ['first.txt', 'second.txt']

    def test_a_step_that_does_not_depend_on_the_change_is_kept(self, tmp_path):
        calls = []

        def declare(depth):
            runner = _runner(tmp_path)
            runner.step('diversity', 'Diversity', _writes(tmp_path, 'diversity.txt', calls), needs=['reads'],
                        outputs=['diversity.txt'], params={'depth': depth})
            runner.step('taxonomy', 'Taxonomy', _writes(tmp_path, 'taxonomy.txt', calls), needs=['reads'],
                        outputs=['taxonomy.txt'])
        declare(10)
        calls.clear()
        declare(20)
        assert calls == ['diversity.txt']

    def test_another_qiime2_environment_redoes_everything(self, tmp_path):
        calls = []
        _two_steps(tmp_path, calls)
        calls.clear()
        _two_steps(tmp_path, calls, environment='another release')
        assert calls == ['first.txt', 'second.txt']

    def test_a_deleted_output_redoes_the_step_and_everything_after_it(self, tmp_path, capsys):
        """"second" itself is untouched, but was computed from a first.txt
        that no longer exists: a redone step with a random component
        (rarefaction) doesn't reproduce what its dependents were built on."""
        calls = []
        _two_steps(tmp_path, calls)
        (tmp_path / 'first.txt').unlink()
        calls.clear()
        _two_steps(tmp_path, calls)
        assert calls == ['first.txt', 'second.txt']
        assert 'redoing: first.txt is missing' in capsys.readouterr().out

    def test_restart_redoes_everything(self, tmp_path):
        calls = []
        _two_steps(tmp_path, calls)
        calls.clear()
        _two_steps(tmp_path, calls, restart=True)
        assert calls == ['first.txt', 'second.txt']

    def test_always_steps_run_every_time(self, tmp_path):
        calls = []
        for _ in range(2):
            _runner(tmp_path).step('report', 'Report', _writes(tmp_path, 'report.pdf', calls), needs=[],
                                   outputs=['report.pdf'], always=True)
        assert calls == ['report.pdf', 'report.pdf']

    def test_summary_says_which_version_produced_a_kept_step(self, tmp_path):
        _two_steps(tmp_path, [])
        runner = resume.StepRunner(tmp_path, '9.9.9', environment='env')
        runner.add_input('reads', 'reads-v1')
        runner.step('first', 'First', lambda: None, needs=['reads'], outputs=['first.txt'])
        entry, = runner.summary()
        assert entry['step'] == 'first'
        assert entry['status'] == resume.REUSED
        assert entry['qiime2_its_version'] == '1.2.3'
        assert entry['finished']


class TestInterruptedRuns:
    def test_a_failed_step_is_not_recorded_as_done(self, tmp_path):
        runner = _runner(tmp_path)

        def fails():
            (tmp_path / 'first.txt').write_text('half written')
            raise RuntimeError('qiime failed')
        with pytest.raises(resume.StepFailed) as failure:
            runner.step('first', 'First', fails, needs=['reads'], outputs=['first.txt'])
        assert isinstance(failure.value.__cause__, RuntimeError)
        assert failure.value.step == 'first'

        calls = []
        _two_steps(tmp_path, calls)
        assert calls == ['first.txt', 'second.txt']

    def test_a_step_that_fails_when_redone_loses_its_earlier_record(self, tmp_path):
        """Its old output is deleted before it runs again; the record must
        go with it, or the next run would trust a half-written output."""
        calls = []
        _two_steps(tmp_path, calls, first_params={'depth': 10})
        runner = _runner(tmp_path)

        def fails():
            (tmp_path / 'first.txt').write_text('half written')
            raise RuntimeError('qiime failed')
        with pytest.raises(resume.StepFailed):
            runner.step('first', 'First', fails, needs=['reads'], outputs=['first.txt'], params={'depth': 20})

        calls.clear()
        _two_steps(tmp_path, calls, first_params={'depth': 10})  # back to the original settings
        assert calls == ['first.txt', 'second.txt']

    def test_a_run_that_stops_between_two_steps_still_redoes_the_second(self, tmp_path):
        """"first" is redone, then the run dies. The next run finds "first"
        complete and "second" recorded with unchanged settings -- but
        computed from the previous first.txt."""
        calls = []
        _two_steps(tmp_path, calls)
        (tmp_path / 'first.txt').unlink()
        interrupted = _runner(tmp_path)
        interrupted.step('first', 'First', _writes(tmp_path, 'first.txt', calls), needs=['reads'],
                         outputs=['first.txt'])

        calls.clear()
        _two_steps(tmp_path, calls)
        assert calls == ['second.txt']

    def test_a_run_killed_while_old_outputs_are_being_deleted_does_not_keep_what_is_left(self, tmp_path, mocker):
        """Regression test: the outputs were deleted first and the record
        dropped afterwards. Ctrl-C half way through deleting a large folder
        (--restart, or a changed setting) then left a record saying the
        step was complete, and going back to the earlier settings kept a
        folder with some of its samples missing."""
        folder = tmp_path / 'exported'

        def export(n_files):
            def action():
                folder.mkdir()
                for i in range(n_files):
                    (folder / f'sample{i}.fastq').write_text('x')
            return action

        def declare(action, depth):
            runner = _runner(tmp_path)
            return runner.step('export', 'Export', action, needs=['reads'], outputs=['exported'],
                               params={'depth': depth})
        declare(export(4), depth=10)

        def interrupted_rmtree(path):
            (path / 'sample0.fastq').unlink()
            raise KeyboardInterrupt
        mocker.patch.object(resume.shutil, 'rmtree', interrupted_rmtree)
        with pytest.raises(KeyboardInterrupt):
            declare(export(4), depth=20)
        mocker.stopall()

        assert sorted(f.name for f in folder.iterdir()) == ['sample1.fastq', 'sample2.fastq', 'sample3.fastq']
        assert declare(export(4), depth=10) is True  # back to the first settings: not "already done"
        assert len(list(folder.iterdir())) == 4

    def test_an_interrupted_step_is_not_reported_as_a_failure(self, tmp_path):
        """Ctrl-C is the user stopping the run, not the step failing."""
        def interrupted():
            raise KeyboardInterrupt
        with pytest.raises(KeyboardInterrupt):
            _runner(tmp_path).step('first', 'First', interrupted, needs=['reads'], outputs=[])
        log = (tmp_path / resume.LOG_FOLDER / 'first.log').read_text()
        assert '# INTERRUPTED after ' in log and 'FAILED' not in log

    def test_stale_output_is_deleted_before_the_step_runs(self, tmp_path):
        folder = tmp_path / 'exported'
        folder.mkdir()
        (folder / 'sample_from_another_run.fastq').write_text('x')
        seen = []
        _runner(tmp_path).step('export', 'Export', lambda: seen.append(folder.exists()), needs=['reads'],
                               outputs=['exported'])
        assert seen == [False]

    def test_an_unreadable_record_runs_everything(self, tmp_path, capsys):
        calls = []
        _two_steps(tmp_path, calls)
        (tmp_path / resume.STATE_FILE).write_text('{"format": 1, "steps": ')
        calls.clear()
        _two_steps(tmp_path, calls)
        assert calls == ['first.txt', 'second.txt']
        assert 'ignoring it and running every step' in capsys.readouterr().out


class TestOutputs:
    def test_pattern_outputs_are_recorded_as_the_files_actually_written(self, tmp_path):
        calls = []

        def declare():
            def action():
                calls.append('stats')
                (tmp_path / 'stats-site.qzv').write_text('x')
                (tmp_path / 'stats-plot.qzv').write_text('x')
            _runner(tmp_path).step('stats', 'Stats', action, needs=['reads'], outputs=['stats-*.qzv'])
        declare()
        declare()
        assert calls == ['stats']
        (tmp_path / 'stats-plot.qzv').unlink()
        declare()
        assert calls == ['stats', 'stats']

    def test_a_pattern_step_that_writes_nothing_is_still_complete(self, tmp_path):
        """No eligible metadata column: nothing to test, nothing to redo."""
        calls = []
        for _ in range(2):
            _runner(tmp_path).step('stats', 'Stats', lambda: calls.append('stats'), needs=['reads'],
                                   outputs=['stats-*.qzv'])
        assert calls == ['stats']

    def test_files_matching_a_pattern_are_deleted_before_the_step_runs(self, tmp_path):
        (tmp_path / 'stats-column_since_removed.qzv').write_text('x')
        _runner(tmp_path).step('stats', 'Stats', lambda: None, needs=['reads'], outputs=['stats-*.qzv'])
        assert not (tmp_path / 'stats-column_since_removed.qzv').exists()

    @pytest.mark.parametrize('output', ['../elsewhere', '/etc/passwd', '.', 'a/../../elsewhere'])
    def test_outputs_outside_the_output_folder_are_refused(self, tmp_path, output):
        """Outputs get deleted before a step is redone."""
        out = tmp_path / 'out'
        out.mkdir()
        (tmp_path / 'elsewhere').write_text('precious')
        with pytest.raises(ValueError, match='Not a path inside the output folder'):
            _runner(out).step('bad', 'Bad', lambda: None, needs=['reads'], outputs=[output])
        assert (tmp_path / 'elsewhere').read_text() == 'precious'

    def test_a_tampered_record_cannot_point_deletion_outside_the_output_folder(self, tmp_path):
        out = tmp_path / 'out'
        out.mkdir()
        (tmp_path / 'elsewhere').write_text('precious')
        _two_steps(out, [])
        state = json.loads((out / resume.STATE_FILE).read_text())
        state['steps']['first']['outputs'] = ['../elsewhere']
        (out / resume.STATE_FILE).write_text(json.dumps(state))
        with pytest.raises(ValueError, match='Not a path inside the output folder'):
            _two_steps(out, [])
        assert (tmp_path / 'elsewhere').read_text() == 'precious'


class TestSkippedSteps:
    """enabled=False: a step the run was asked to skip."""

    def _declare(self, tmp_path, calls, depth=10, stats=True):
        runner = _runner(tmp_path)
        runner.step('diversity', 'Diversity', _writes(tmp_path, 'diversity.txt', calls), needs=['reads'],
                    outputs=['diversity.txt'], params={'depth': depth})
        runner.step('stats', 'Stats', _writes(tmp_path, 'stats.txt', calls), needs=['diversity'],
                    outputs=['stats.txt'], enabled=stats)
        return runner

    def test_a_skipped_step_does_not_run(self, tmp_path):
        calls = []
        runner = self._declare(tmp_path, calls, stats=False)
        assert calls == ['diversity.txt']
        assert [entry['step'] for entry in runner.summary()] == ['diversity']

    def test_skipping_keeps_an_earlier_result_that_is_still_valid(self, tmp_path, capsys):
        """Hours of work, for the sample classifiers, and not reproducible:
        adding a skip flag to the command must not throw it away."""
        calls = []
        self._declare(tmp_path, calls)
        runner = self._declare(tmp_path, calls, stats=False)
        assert (tmp_path / 'stats.txt').exists()
        assert 'Stats: skipped by this run; kept from an earlier one, still valid.' in capsys.readouterr().out
        assert [entry['status'] for entry in runner.summary()] == [resume.REUSED, resume.REUSED]

        calls.clear()
        self._declare(tmp_path, calls)  # asked for again: nothing to compute
        assert calls == []

    def test_skipping_removes_an_earlier_result_that_is_out_of_date(self, tmp_path, capsys):
        """The report is built from whatever the folder holds: stats of
        another sampling depth would be presented as this run's."""
        calls = []
        self._declare(tmp_path, calls)
        self._declare(tmp_path, calls, depth=20, stats=False)
        assert not (tmp_path / 'stats.txt').exists()
        assert 'Stats: skipped by this run, and out of date -- removing stats.txt' in capsys.readouterr().out

        calls.clear()
        self._declare(tmp_path, calls, depth=20)
        assert calls == ['stats.txt']

    def test_a_skipped_always_step_is_kept_only_while_nothing_it_needs_changes(self, tmp_path):
        """--skip-report after a run that built report.pdf."""
        def declare(depth, report):
            runner = _runner(tmp_path)
            runner.step('diversity', 'Diversity', _writes(tmp_path, 'diversity.txt', []), needs=['reads'],
                        outputs=['diversity.txt'], params={'depth': depth})
            runner.step('report', 'Report', _writes(tmp_path, 'report.pdf', []), needs=runner.declared(),
                        outputs=['report.pdf'], always=True, enabled=report)
        declare(10, report=True)
        declare(10, report=False)
        assert (tmp_path / 'report.pdf').exists()
        declare(20, report=False)
        assert not (tmp_path / 'report.pdf').exists()


class TestRemoveOrphans:
    def test_outputs_of_steps_this_run_does_not_include_are_removed(self, tmp_path, capsys):
        _two_steps(tmp_path, [])
        runner = _runner(tmp_path)
        runner.step('first', 'First', lambda: None, needs=['reads'], outputs=['first.txt'])
        runner.remove_orphans()
        assert (tmp_path / 'first.txt').exists()
        assert not (tmp_path / 'second.txt').exists()
        assert 'Removing the outputs of the "second" step' in capsys.readouterr().out

        # ...and it's forgotten: declared again, it runs.
        calls = []
        _two_steps(tmp_path, calls)
        assert calls == ['second.txt']

    def test_named_steps_are_left_alone(self, tmp_path):
        _two_steps(tmp_path, [])
        runner = _runner(tmp_path)
        runner.step('first', 'First', lambda: None, needs=['reads'], outputs=['first.txt'])
        runner.remove_orphans(keep=('second',))
        assert (tmp_path / 'second.txt').exists()

    def test_an_output_now_written_by_another_step_is_not_removed(self, tmp_path):
        """demux-seqs.qza comes from a differently-named chain of steps
        once ITS extraction is switched on."""
        calls = []
        _runner(tmp_path).step('old_import', 'Import', _writes(tmp_path, 'demux.qza', calls), needs=['reads'],
                               outputs=['demux.qza'])
        runner = _runner(tmp_path)
        runner.step('new_import', 'Import', _writes(tmp_path, 'demux.qza', calls), needs=['reads'],
                    outputs=['demux.qza'])
        runner.remove_orphans()
        assert (tmp_path / 'demux.qza').exists()


class TestFileDigests:
    def test_edited_content_changes_the_digest(self, tmp_path):
        path = tmp_path / 'meta.tsv'
        path.write_text('sample-id\tsite\ns1\tA\n')
        before = _runner(tmp_path).file_digests([path])[path]
        path.write_text('sample-id\tsite\ns1\tB\nextra\tB\n')
        assert _runner(tmp_path).file_digests([path])[path] != before

    def test_an_edit_right_after_hashing_that_keeps_size_and_time_is_still_seen(self, tmp_path):
        """Hashed, then rewritten within the same timestamp tick to the
        same size: size and modification time are identical, the content
        is not. Real for a metadata file fixed by a script between two runs."""
        path = tmp_path / 'meta.tsv'
        path.write_text('sample-id\tsite\ns1\tA\n')
        stat = path.stat()
        before = _runner(tmp_path).file_digests([path])[path]
        path.write_text('sample-id\tsite\ns1\tB\n')
        os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        assert _runner(tmp_path).file_digests([path])[path] != before

    def test_a_touched_file_is_the_same_input(self, tmp_path):
        path = tmp_path / 'reads.fastq.gz'
        path.write_bytes(b'ACGT')
        before = _runner(tmp_path).file_digests([path])[path]
        os.utime(path, (1, 1))
        assert _runner(tmp_path).file_digests([path])[path] == before

    def test_an_unchanged_file_is_not_read_again(self, tmp_path, mocker):
        path = tmp_path / 'reads.fastq.gz'
        path.write_bytes(b'ACGT')
        os.utime(path, (1_000_000, 1_000_000))  # not written a moment ago: see the test above
        _runner(tmp_path).file_digests([path])
        read = mocker.patch.object(resume, '_file_digest')
        _runner(tmp_path).file_digests([path])
        read.assert_not_called()


class TestStepLogs:
    def test_a_step_that_runs_leaves_a_log(self, tmp_path):
        runner = _runner(tmp_path)
        runner.step('first', 'First step', lambda: None, needs=['reads'], outputs=[])
        log = (tmp_path / resume.LOG_FOLDER / 'first.log').read_text()
        assert log.startswith('# First step ("first" step), started ')
        assert 'with qiime2-its 1.2.3' in log
        assert '# finished in ' in log

    def test_a_failed_step_logs_its_error_and_says_where_the_log_is(self, tmp_path, capsys):
        """QIIME2's own account of a failure is otherwise only ever on a
        terminal -- gone, by the time someone looks at a run that died
        overnight."""
        def fails():
            raise RuntimeError('Plugin error from dada2: no reads passed the filter')
        with pytest.raises(resume.StepFailed) as failure:
            _runner(tmp_path).step('dada2', 'Denoising', fails, needs=['reads'], outputs=[])
        log_path = tmp_path / resume.LOG_FOLDER / 'dada2.log'
        log = log_path.read_text()
        assert '# FAILED after ' in log
        assert 'RuntimeError: Plugin error from dada2: no reads passed the filter' in log
        assert '# finished' not in log
        assert failure.value.log_path == log_path
        assert str(failure.value) == f'The "dada2" step failed. Its complete output is in {log_path}'

    def test_a_kept_step_keeps_the_log_of_the_run_that_produced_it(self, tmp_path):
        _two_steps(tmp_path, [])
        log_path = tmp_path / resume.LOG_FOLDER / 'first.log'
        # Marked: a log rewritten within the same second is otherwise
        # identical to the one it replaced.
        log_path.write_text(log_path.read_text() + 'from the run that produced first.txt\n')
        calls = []
        _two_steps(tmp_path, calls)
        assert calls == []
        assert log_path.read_text().endswith('from the run that produced first.txt\n')

    def test_a_step_that_is_redone_gets_a_new_log(self, tmp_path):
        _two_steps(tmp_path, [])
        log_path = tmp_path / resume.LOG_FOLDER / 'first.log'
        log_path.write_text('the log of the earlier run\n')
        _two_steps(tmp_path, [], restart=True)
        assert 'the log of the earlier run' not in log_path.read_text()

    def test_the_log_of_a_removed_step_goes_with_its_outputs(self, tmp_path):
        _two_steps(tmp_path, [])
        runner = _runner(tmp_path)
        runner.step('first', 'First', lambda: None, needs=['reads'], outputs=['first.txt'])
        runner.remove_orphans()
        assert (tmp_path / resume.LOG_FOLDER / 'first.log').exists()
        assert not (tmp_path / resume.LOG_FOLDER / 'second.log').exists()

    def test_the_log_of_a_step_that_only_ever_failed_goes_once_the_run_no_longer_has_that_step(self, tmp_path):
        """It never completed, so there is no record to find it by."""
        runner = _runner(tmp_path)
        with pytest.raises(resume.StepFailed):
            runner.step('extract_its', 'ITS', lambda: 1 / 0, needs=['reads'], outputs=[])
        failed_log = tmp_path / resume.LOG_FOLDER / 'extract_its.log'
        assert failed_log.exists()

        runner = _runner(tmp_path)  # ITS extraction switched off
        runner.step('first', 'First', lambda: None, needs=['reads'], outputs=[])
        runner.remove_orphans(keep=('report',))
        assert not failed_log.exists()
        assert (tmp_path / resume.LOG_FOLDER / 'first.log').exists()

    def test_the_log_of_a_skipped_step_goes_with_its_out_of_date_outputs(self, tmp_path):
        def declare(depth, stats):
            runner = _runner(tmp_path)
            runner.step('diversity', 'Diversity', _writes(tmp_path, 'diversity.txt', []), needs=['reads'],
                        outputs=['diversity.txt'], params={'depth': depth})
            runner.step('stats', 'Stats', _writes(tmp_path, 'stats.txt', []), needs=['diversity'],
                        outputs=['stats.txt'], enabled=stats)
        declare(10, stats=True)
        stats_log = tmp_path / resume.LOG_FOLDER / 'stats.log'
        declare(10, stats=False)
        assert stats_log.exists()  # still valid: kept, with its log
        declare(20, stats=False)
        assert not stats_log.exists() and not (tmp_path / 'stats.txt').exists()

    def test_the_report_log_survives_the_tidying_that_runs_before_the_report_step(self, tmp_path):
        """remove_orphans() is called before the report step is declared,
        which is what `keep` is for: without it every run would delete the
        log of the report it is about to rebuild -- or failed to."""
        runner = _runner(tmp_path)
        runner.step('first', 'First', lambda: None, needs=['reads'], outputs=[])
        (tmp_path / resume.LOG_FOLDER / 'report.log').write_text('why the report failed last time\n')
        runner.remove_orphans(keep=('report',))
        assert (tmp_path / resume.LOG_FOLDER / 'report.log').exists()

    def test_a_log_that_cannot_be_removed_does_not_fail_the_run(self, tmp_path, mocker):
        runner = _runner(tmp_path)
        runner.step('first', 'First', lambda: None, needs=['reads'], outputs=[])
        (tmp_path / resume.LOG_FOLDER / 'gone_step.log').write_text('x')
        mocker.patch('pathlib.Path.unlink', side_effect=PermissionError('read-only file system'))
        runner.remove_orphans()  # does not raise


class TestRecordsAreDroppedBeforeOutputs:
    """Whatever deletes a step's outputs forgets the step first: a run
    killed half way through the deletion must not leave a record that
    still calls those outputs complete."""

    @pytest.fixture
    def interrupted_deletion(self, mocker):
        def arm():
            def half_delete(path):
                (path / 'sample0.fastq').unlink()
                raise KeyboardInterrupt
            mocker.patch.object(resume.shutil, 'rmtree', half_delete)
        return arm

    @staticmethod
    def _export(tmp_path, **step_options):
        def action():
            (tmp_path / 'exported').mkdir()
            for i in range(3):
                (tmp_path / 'exported' / f'sample{i}.fastq').write_text('x')
        runner = _runner(tmp_path)
        runner.step('diversity', 'Diversity', lambda: None, needs=['reads'], outputs=[],
                    params={'depth': step_options.pop('depth', 10)})
        return runner, lambda: runner.step('export', 'Export', action, needs=['diversity'], outputs=['exported'],
                                           **step_options)

    def _recorded(self, tmp_path):
        return 'export' in json.loads((tmp_path / resume.STATE_FILE).read_text())['steps']

    def test_a_skipped_step_whose_outputs_are_out_of_date(self, tmp_path, interrupted_deletion):
        self._export(tmp_path)[1]()
        interrupted_deletion()
        with pytest.raises(KeyboardInterrupt):
            self._export(tmp_path, depth=20, enabled=False)[1]()
        assert (tmp_path / 'exported').exists() and not self._recorded(tmp_path)

    def test_a_step_the_run_no_longer_has(self, tmp_path, interrupted_deletion):
        self._export(tmp_path)[1]()
        runner, _declare_export = self._export(tmp_path)
        interrupted_deletion()
        with pytest.raises(KeyboardInterrupt):
            runner.remove_orphans()
        assert (tmp_path / 'exported').exists() and not self._recorded(tmp_path)

    def test_what_a_failed_attempt_left_behind_goes_too(self, tmp_path):
        """Regression test: a step that failed half way has no record --
        and a skipped step without a record was left alone, the table its
        failed attempt had started included. The report then read it."""
        def half_written():
            (tmp_path / 'stats.txt').write_text('computed with another seed, then the step died')
            raise RuntimeError('died')
        runner = _runner(tmp_path)
        with pytest.raises(resume.StepFailed):
            runner.step('stats', 'Stats', half_written, needs=['reads'], outputs=['stats.txt'])
        assert (tmp_path / 'stats.txt').exists()

        _runner(tmp_path).step('stats', 'Stats', lambda: None, needs=['reads'], outputs=['stats.txt'],
                               enabled=False)
        assert not (tmp_path / 'stats.txt').exists()
        # ...its log stays: it is the only account of that failure.
        assert (tmp_path / resume.LOG_FOLDER / 'stats.log').exists()


class TestOnlyItsOwnLogsAreTidied:
    def test_a_file_of_the_users_in_the_logs_folder_is_left_alone(self, tmp_path):
        """Regression test: every *.log there that wasn't a step of this
        run was deleted -- `qiime2-its ... > out/logs/run.log 2>&1`
        included, the very file the run was writing to."""
        _two_steps(tmp_path, [])
        logs = tmp_path / resume.LOG_FOLDER
        (logs / 'run.log').write_text('Importing data into QIIME2...\n')
        (logs / 'notes.log').write_text('# my own notes ("notes" step), kept by hand\n')
        runner = _runner(tmp_path)
        runner.step('first', 'First', lambda: None, needs=['reads'], outputs=['first.txt'])
        runner.remove_orphans()
        assert (logs / 'run.log').exists() and (logs / 'notes.log').exists()
        assert not (logs / 'second.log').exists()  # a step log, of a step this run doesn't have

    def test_a_failure_whose_log_could_not_be_written_does_not_point_at_one(self, tmp_path):
        (tmp_path / resume.LOG_FOLDER).write_text('a file where the folder should be')
        with pytest.raises(resume.StepFailed) as failure:
            _runner(tmp_path).step('first', 'First', lambda: 1 / 0, needs=['reads'], outputs=[])
        assert failure.value.log_path is None
        assert str(failure.value) == 'The "first" step failed.'
