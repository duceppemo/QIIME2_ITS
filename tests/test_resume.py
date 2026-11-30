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
        with pytest.raises(RuntimeError):
            runner.step('first', 'First', fails, needs=['reads'], outputs=['first.txt'])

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
        with pytest.raises(RuntimeError):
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
