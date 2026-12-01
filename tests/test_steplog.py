"""steplog.py redirects the process's real stdout/stderr file descriptors,
so these run a child interpreter rather than fight pytest's own capture
over the same descriptors."""
import subprocess
import sys
import textwrap


def _run(tmp_path, body):
    """Run `body` (with `steplog`, `subprocess`, `sys` and `log_path`
    defined) in a fresh interpreter. Returns (stdout, stderr, log text)."""
    log_path = tmp_path / 'logs' / 'step.log'
    script = ('import subprocess, sys\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
              f'log_path = Path({str(log_path)!r})\n' + textwrap.dedent(body))
    result = subprocess.run([sys.executable, '-c', script], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr
    return result.stdout, result.stderr, log_path.read_text() if log_path.exists() else None


class TestTeeOutput:
    def test_output_of_python_and_of_child_processes_reaches_both_terminal_and_log(self, tmp_path):
        stdout, stderr, log = _run(tmp_path, '''
            with steplog.tee_output(log_path):
                print('from python')
                subprocess.run(['sh', '-c', 'echo from a child; echo child error >&2'], check=True)
            print('after the step')
        ''')
        assert 'from python' in stdout and 'from a child' in stdout
        assert 'child error' in stderr
        assert 'from python' in log and 'from a child' in log and 'child error' in log
        # ...and only while the step runs:
        assert 'after the step' in stdout and 'after the step' not in log

    def test_stdout_and_stderr_stay_separate_on_the_terminal(self, tmp_path):
        """`qiime2-its ... 2> errors.txt` must keep meaning what it says."""
        stdout, stderr, _log = _run(tmp_path, '''
            with steplog.tee_output(log_path):
                subprocess.run(['sh', '-c', 'echo out; echo err >&2'], check=True)
        ''')
        assert 'out' in stdout and 'err' not in stdout
        assert 'err' in stderr and 'out' not in stderr

    def test_commands_and_notes_go_to_the_log_only(self, tmp_path):
        stdout, stderr, log = _run(tmp_path, '''
            with steplog.tee_output(log_path):
                steplog.command(['qiime', 'tools', 'export', '--input-path', 'a file.qza'])
                steplog.note('# a note')
        ''')
        assert "$ qiime tools export --input-path 'a file.qza'" in log
        assert '# a note' in log
        assert 'qiime' not in stdout + stderr and 'a note' not in stdout + stderr

    def test_a_command_is_logged_with_the_environment_it_is_given(self, tmp_path):
        _stdout, _stderr, log = _run(tmp_path, '''
            with steplog.tee_output(log_path):
                steplog.command(['qiime', 'info'], env={'NUMPY_MADVISE_HUGEPAGE': '0', 'NAME': 'two words'})
        ''')
        assert "$ NUMPY_MADVISE_HUGEPAGE=0 NAME='two words' qiime info" in log

    def test_notes_outside_a_step_go_nowhere(self, tmp_path):
        stdout, stderr, log = _run(tmp_path, '''
            steplog.command(['qiime', 'info'])
            steplog.note('nothing is listening')
        ''')
        assert (stdout, stderr, log) == ('', '', None)

    def test_each_run_of_a_step_starts_its_log_afresh(self, tmp_path):
        _stdout, _stderr, log = _run(tmp_path, '''
            with steplog.tee_output(log_path):
                print('first run')
            with steplog.tee_output(log_path):
                print('second run')
            steplog.append(log_path, '# finished')
        ''')
        assert 'first run' not in log
        assert log.index('second run') < log.index('# finished')

    def test_the_streams_are_restored_when_the_step_raises(self, tmp_path):
        stdout, _stderr, log = _run(tmp_path, '''
            try:
                with steplog.tee_output(log_path):
                    print('before the failure')
                    raise RuntimeError('boom')
            except RuntimeError:
                pass
            print('still printing')
        ''')
        assert 'still printing' in stdout
        assert 'before the failure' in log and 'still printing' not in log

    def test_a_process_left_running_does_not_hang_the_pipeline_forever(self, tmp_path):
        """A step that leaves something running in the background keeps
        the log's pipe open; the wait for it is bounded."""
        stdout, _stderr, log = _run(tmp_path, '''
            import time
            steplog._DRAIN_SECONDS = 1
            started = time.monotonic()
            with steplog.tee_output(log_path):
                subprocess.Popen(['sh', '-c', 'sleep 20'])
                print('step done')
            print('waited', round(time.monotonic() - started))
        ''')
        assert 'step done' in log
        assert int(stdout.split('waited')[1]) < 10

    def test_a_note_lands_after_everything_printed_before_it(self, tmp_path):
        """Regression test: notes went straight into the file while
        output travelled through the copying thread, so a `$ command`
        line regularly sat above the tail of the previous command's
        output -- pinning its error on the wrong command."""
        _stdout, _stderr, log = _run(tmp_path, '''
            with steplog.tee_output(log_path):
                for i in range(40):
                    steplog.command(['tool', str(i)])
                    subprocess.run(['sh', '-c', f'echo out {i}; echo err {i} >&2'], check=True)
                    print('python', i)
        ''')
        lines = log.splitlines()
        for i in range(40):
            start = lines.index(f'$ tool {i}')
            end = lines.index(f'$ tool {i + 1}') if i < 39 else len(lines)
            assert sorted(lines[start + 1:end]) == sorted([f'out {i}', f'err {i}', f'python {i}'])

    def test_a_log_that_cannot_be_written_does_not_hang_or_fail_the_step(self, tmp_path):
        """Regression test: a full disk killed the copying thread, the
        pipe it had stopped reading filled, and everything writing to it
        blocked for good -- the run hung instead of failing on its own
        "no space left". /dev/full accepts the open and refuses every
        write, like a disk that fills mid-step."""
        script = ('import subprocess, sys\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
                  "with steplog.tee_output(Path('/dev/full')):\n"
                  "    subprocess.run(['sh', '-c', 'head -c 300000 /dev/zero | tr \"\\\\0\" x'], check=True)\n"
                  "    print()\n"
                  "print('step survived')\n")
        result = subprocess.run([sys.executable, '-c', script], capture_output=True, text=True, timeout=60)
        assert result.returncode == 0, result.stderr
        assert result.stdout.count('x') == 300000  # all of it still reached the terminal
        assert 'step survived' in result.stdout
        assert 'cannot write to /dev/full' in result.stderr

    def test_a_log_folder_that_cannot_be_created_costs_the_log_not_the_step(self, tmp_path):
        (tmp_path / 'logs').write_text('a file where the folder should be')
        stdout, stderr, _log = _run(tmp_path, '''
            with steplog.tee_output(log_path):
                steplog.note('goes nowhere')
                subprocess.run(['sh', '-c', 'echo still shown'], check=True)
        ''')
        assert 'still shown' in stdout
        assert 'this step is not logged' in stderr

    CLOSED_STREAM_SCRIPT = (
        'import os, subprocess, sys\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
        'log = Path(sys.argv[1])\n'
        'inodes = [os.fstat(fd).st_ino if fd in (1, 2) and steplog._is_open(fd) else None for fd in (1, 2)]\n'
        'with steplog.tee_output(log):\n'
        "    steplog.command(['tool'])\n"
        "    subprocess.run(['sh', '-c', 'echo to stdout; echo to stderr >&2'], check=False)\n"
        'now = [os.fstat(fd).st_ino if steplog._is_open(fd) else None for fd in (1, 2)]\n'
        "os.write(3, b'restored' if now == inodes else b'NOT RESTORED')\n")

    def _run_with_closed(self, tmp_path, redirections):
        """Run CLOSED_STREAM_SCRIPT under `sh` with the given redirections;
        fd 3 carries its verdict. Returns (verdict, log bytes)."""
        log_file = tmp_path / 'logs' / 'step.log'
        result = subprocess.run(
            ['sh', '-c', f'exec "$0" -c "$1" "$2" 3>&1 {redirections}', sys.executable, self.CLOSED_STREAM_SCRIPT,
             str(log_file)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=60)
        assert result.returncode == 0
        return result.stdout, log_file.read_bytes()

    def test_a_closed_stderr_costs_only_what_was_written_to_it(self, tmp_path):
        """Regression test, twice over. `qiime2-its ... 2>&-`: sys.stderr
        is then None and flushing it raised, with stdout already
        redirected and never put back. And once that was fixed: the log
        file, opened next, was *given* descriptor 2 -- so redirecting
        "stderr" pointed the log at its own pipe, and it copied itself
        into itself at megabytes a second until the disk was full. Hence
        the exact content: "from a child is in the log" was true of that
        too, 500,000 times over."""
        verdict, log = self._run_with_closed(tmp_path, '1>/dev/null 2>&-')
        assert verdict == b'restored'
        assert log == b'$ tool\nto stdout\n'

    def test_a_closed_stdout_costs_only_what_was_written_to_it(self, tmp_path):
        verdict, log = self._run_with_closed(tmp_path, '1>&- 2>/dev/null')
        assert verdict == b'restored'
        # Between the two, the child shell's own complaint (on stderr) that
        # it has no stdout to echo to.
        assert log.startswith(b'$ tool\n') and log.endswith(b'to stderr\n')
        assert b'to stdout' not in log and len(log) < 200

    def test_both_closed_still_logs_the_commands(self, tmp_path):
        verdict, log = self._run_with_closed(tmp_path, '1>&- 2>&-')
        assert verdict == b'restored'
        assert log == b'$ tool\n'

    def test_a_note_keeps_its_place_however_slowly_the_terminal_takes_the_output(self, tmp_path):
        """Regression test: a note used to wait a quarter of a second for
        the copying to catch up and then go in regardless -- into the
        middle of the previous command's output, whenever the terminal
        (a slow ssh link, a paused pager, Ctrl-S) held the copying up
        longer than that. The reader here takes 2 s to accept 300 kB."""
        log_file = tmp_path / 'logs' / 'step.log'
        script = ('import subprocess\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
                  f'with steplog.tee_output(Path({str(log_file)!r})):\n'
                  "    steplog.command(['first'])\n"
                  "    subprocess.run(['sh', '-c',"
                  " 'head -c 300000 /dev/zero | tr \"\\\\0\" x; echo; echo END-OF-FIRST'], check=True)\n"
                  "    steplog.command(['second'])\n"
                  "    subprocess.run(['sh', '-c', 'echo output of second'], check=True)\n")
        slow_reader = 'import sys, time\nwhile sys.stdin.buffer.read(15000):\n    time.sleep(0.1)\n'
        writer = subprocess.Popen([sys.executable, '-c', script], stdout=subprocess.PIPE)
        subprocess.run([sys.executable, '-c', slow_reader], stdin=writer.stdout, timeout=120, check=True)
        assert writer.wait(timeout=60) == 0
        log = log_file.read_text()
        assert log.index('$ first') < log.index('END-OF-FIRST') < log.index('$ second') < log.index('output of second')
        assert log.count('x') == 300000

    def test_a_reader_that_goes_away_does_not_stop_the_step_or_its_log(self, tmp_path):
        """`qiime2-its ... | head`: once the reader has left, writing to
        it fails. The copying has to carry on regardless -- a pipe nobody
        empties blocks the tool writing into it."""
        log_file = tmp_path / 'logs' / 'step.log'
        script = ('import subprocess\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
                  f'log = Path({str(log_file)!r})\n'
                  'with steplog.tee_output(log):\n'
                  "    subprocess.run(['sh', '-c', 'head -c 300000 /dev/zero | tr \"\\\\0\" x'], check=True)\n"
                  "log.with_name('finished').write_text('yes')\n")
        writer = subprocess.Popen([sys.executable, '-c', script], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        writer.stdout.read(10)
        writer.stdout.close()
        writer.wait(timeout=60)
        assert (log_file.parent / 'finished').exists()
        assert log_file.read_text().count('x') == 300000

    def test_a_terminal_set_non_blocking_gets_everything_all_the_same(self, tmp_path):
        """"Try again later" from a terminal that can't keep up is not
        "gone": taking it for that dropped the rest of the step's output
        from the screen without a word."""
        log_file = tmp_path / 'logs' / 'step.log'
        script = ('import os, subprocess\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
                  'os.set_blocking(1, False)\n'
                  f'with steplog.tee_output(Path({str(log_file)!r})):\n'
                  "    subprocess.run(['sh', '-c', 'head -c 300000 /dev/zero | tr \"\\\\0\" x'], check=True)\n")
        slow_reader = ('import sys, time\nseen = 0\n'
                       'while True:\n    chunk = sys.stdin.buffer.read(20000)\n    if not chunk: break\n'
                       '    seen += len(chunk)\n    time.sleep(0.05)\nprint(seen)\n')
        writer = subprocess.Popen([sys.executable, '-c', script], stdout=subprocess.PIPE)
        reader = subprocess.run([sys.executable, '-c', slow_reader], stdin=writer.stdout, capture_output=True,
                                text=True, timeout=120, check=True)
        assert writer.wait(timeout=60) == 0
        assert reader.stdout.strip() == '300000'

    def test_a_note_keeps_its_place_between_stdout_and_stderr_too(self, tmp_path):
        """While a note waits for the stderr printed before it (held up
        here by a slow reader), stdout printed *after* it must wait as
        well, not slip in ahead."""
        log_file = tmp_path / 'logs' / 'step.log'
        script = ('import subprocess\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
                  f'with steplog.tee_output(Path({str(log_file)!r})):\n'
                  "    subprocess.run(['sh', '-c', 'head -c 300000 /dev/zero | tr \"\\\\0\" e >&2'], check=True)\n"
                  "    steplog.note('THE NOTE')\n"
                  "    subprocess.run(['sh', '-c', 'echo printed after the note'], check=True)\n")
        slow_reader = 'import sys, time\nwhile sys.stdin.buffer.read(15000):\n    time.sleep(0.1)\n'
        writer = subprocess.Popen([sys.executable, '-c', script], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        subprocess.run([sys.executable, '-c', slow_reader], stdin=writer.stderr, timeout=120, check=True)
        assert writer.wait(timeout=60) == 0
        log = log_file.read_text()
        assert log.count('e') >= 300000
        assert log.rindex('eeee') < log.index('THE NOTE') < log.index('printed after the note')

    def test_a_terminal_that_stops_reading_for_a_while_costs_time_not_the_end_of_the_log(self, tmp_path):
        """Regression test: the end of a step waited a fixed time for the
        copying to finish, then went on without it. A pager left paused,
        or Ctrl-S, for longer than that cut the log short -- and, at the
        end of the run, the terminal's own copy. The wait is bounded only
        once nothing is left to copy. Here the reader starts 3 s late,
        against a 1 s bound -- with 150 kB of output, which is little
        enough for the tool to finish (the pipes hold it) and enough for
        the copying to be stuck half way when the step ends."""
        log_file = tmp_path / 'logs' / 'step.log'
        script = ('import subprocess\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
                  'steplog._DRAIN_SECONDS = 1\n'
                  f'with steplog.tee_output(Path({str(log_file)!r})):\n'
                  "    subprocess.run(['sh', '-c', 'head -c 150000 /dev/zero | tr \"\\\\0\" x; echo; echo THE-END'],"
                  ' check=True)\n')
        late_reader = 'import sys, time\ntime.sleep(3)\nprint(len(sys.stdin.buffer.read()))\n'
        writer = subprocess.Popen([sys.executable, '-c', script], stdout=subprocess.PIPE)
        reader = subprocess.run([sys.executable, '-c', late_reader], stdin=writer.stdout, capture_output=True,
                                text=True, timeout=120, check=True)
        assert writer.wait(timeout=60) == 0
        log = log_file.read_text()
        assert log.count('x') == 150000 and log.rstrip().endswith('THE-END')
        assert int(reader.stdout) == 150000 + len('\nTHE-END\n')

    def test_a_redirection_that_fails_half_way_is_undone_and_the_step_still_runs(self, tmp_path):
        """Regression test: nothing put stdout back if setting up the
        copying failed after redirecting it (here: no thread to be had).
        Everything printed from then on -- the error included -- went into
        a pipe nobody read."""
        stdout, stderr, _log = _run(tmp_path, '''
            import threading
            def no_thread(self):
                raise RuntimeError("can't start new thread")
            real_start, threading.Thread.start = threading.Thread.start, no_thread
            with steplog.tee_output(log_path):
                threading.Thread.start = real_start
                subprocess.run(['sh', '-c', 'echo the step ran'], check=True)
            print('and stdout works')
        ''')
        assert 'the step ran' in stdout and 'and stdout works' in stdout
        assert 'cannot log this step' in stderr

    def test_the_copying_failing_does_not_leave_the_step_writing_into_a_dead_pipe(self, tmp_path):
        """Regression test: an exception in the copying thread ended it,
        and with it all reading of the pipes -- the next tool to print
        more than a pipe holds then blocked for good, silently."""
        stdout, stderr, _log = _run(tmp_path, '''
            def broken(self):
                raise ValueError('filedescriptor out of range in select()')
            steplog._Tee._copy = broken
            with steplog.tee_output(log_path):
                subprocess.run(['sh', '-c', 'head -c 300000 /dev/zero | tr "\\\\0" x; echo; echo err >&2'], check=True)
            print('survived')
        ''')
        assert stdout.count('x') == 300000 and 'survived' in stdout
        assert 'err' in stderr and 'the rest of this step is not logged' in stderr

    def test_descriptor_numbers_beyond_what_select_accepts(self, tmp_path):
        """A process holding a thousand files open hands out descriptors
        select() refuses outright."""
        _stdout, _stderr, log = _run(tmp_path, '''
            import os, resource
            resource.setrlimit(resource.RLIMIT_NOFILE, (4096, resource.getrlimit(resource.RLIMIT_NOFILE)[1]))
            held = [os.open('/dev/null', os.O_RDONLY) for _ in range(1100)]
            with steplog.tee_output(log_path):
                subprocess.run(['sh', '-c', 'echo still copied'], check=True, close_fds=True)
        ''')
        assert 'still copied' in log

    def test_nested_use_gives_the_outer_step_its_log_back(self, tmp_path):
        _stdout, _stderr, log = _run(tmp_path, '''
            with steplog.tee_output(log_path):
                with steplog.tee_output(log_path.with_name('inner.log')):
                    steplog.note('inner note')
                steplog.note('outer note')
            print(log_path.with_name('inner.log').read_text())
        ''')
        assert 'outer note' in log and 'inner note' not in log
        assert 'inner note' in _stdout

    def test_output_that_is_not_valid_text_is_copied_as_is(self, tmp_path):
        """Bytes in, the same bytes out: a tool printing in another
        encoding must not make logging itself fail."""
        log_file = tmp_path / 'logs' / 'step.log'
        script = ('import subprocess\nfrom pathlib import Path\nfrom qiime2_its import steplog\n'
                  f'with steplog.tee_output(Path({str(log_file)!r})):\n'
                  "    subprocess.run(['sh', '-c', 'printf \"\\\\377\\\\376 ok\\\\n\"'], check=True)\n")
        result = subprocess.run([sys.executable, '-c', script], capture_output=True, timeout=60)
        assert result.returncode == 0, result.stderr
        assert log_file.read_bytes() == b'\xff\xfe ok\n'
        assert result.stdout == b'\xff\xfe ok\n'
