"""Per-step log files: everything a pipeline step prints -- this program,
`qiime`, `biom`, ITSxpress, BBDuk -- copied to <output>/logs/<step>.log while
still reaching the terminal as before.

QIIME2 reports most failures on the terminal only, long scrolled away (or
never captured) by the time anyone looks; a run that dies overnight then
leaves nothing to diagnose it with.

Done at the file-descriptor level rather than by capturing each subprocess's
output, so that it covers every external tool the same way, whatever runs it
and however (some are started from worker threads), without those call sites
having to cooperate. The one thing output alone doesn't show is which command
produced it: the wrappers report that through command().

Two consequences. While a step runs, the tools it starts write to a pipe, not
to the terminal, even when there is one: they print without colour, and those
that buffer their output when it isn't a terminal show it in larger pieces.
And stdout and stderr travel through a pipe each: what a tool writes to one
keeps its order, but a line of one can overtake a line of the other.

Logging must never be what stops a run, or what hangs it: whatever goes wrong
with the log itself (a full disk, an unwritable folder, no stdout to
redirect, a failure of this module), the step's output keeps flowing to the
terminal and the step keeps running.
"""
import collections
import contextlib
import fcntl
import os
import select
import shlex
import sys
import termios
import threading
import time

# How long the end of a step waits for output still in transit before going
# on without it -- only ever reached when the step left a process running.
_DRAIN_SECONDS = 10
_CHUNK = 65536

_active = None  # the _Tee of the step being run, if any


def command(cmd, env=None):
    """Note in the current step's log (only there) the command about to run,
    preceded shell-style by the environment variables (`env`, a dict) it is
    given on top of the pipeline's own."""
    assignments = [f'{name}={shlex.quote(str(value))}' for name, value in (env or {}).items()]
    note('$ ' + ' '.join(assignments + [shlex.join(str(part) for part in cmd)]))


def note(text):
    """Write a line to the current step's log, and nowhere else, exactly
    after everything the step has printed so far. Does nothing outside
    tee_output()."""
    tee = _active
    if tee is not None:
        tee.note(text)


def append(log_path, text):
    """Add a line to a step's log once tee_output() is over. Like the rest of
    the logging, never an error: the step it is about has already run."""
    with contextlib.suppress(OSError):
        with open(log_path, 'ab') as log:
            log.write((text + '\n').encode('utf-8', 'replace'))


def _flush_python_streams():
    """Push what Python itself still holds of its own output into the file
    descriptors. sys.stdout/sys.stderr are None when the process was started
    with them closed."""
    for stream in (sys.stdout, sys.stderr):
        with contextlib.suppress(Exception):
            stream.flush()


def _is_open(fd):
    try:
        os.fstat(fd)
    except OSError:
        return False
    return True


def _above_stdio(fd):
    """`fd`, moved to a number above 2 if it isn't one already.

    A process started with stdout or stderr closed (`2>&-`) gets 1 or 2 for
    the next thing it opens. A log file sitting on descriptor 2 is then what
    "redirect stderr into the pipe" overwrites: the log's own writes go into
    the pipe, are copied back into the log, and it grows until the disk is
    full.
    """
    if fd > 2:
        return fd
    try:
        return fcntl.fcntl(fd, fcntl.F_DUPFD_CLOEXEC, 3)
    finally:
        os.close(fd)


def _wait_readable(fds):
    """Those of `fds` with something to read, or at end of file; blocks
    until there is at least one. poll() where there is one: select() fails
    outright on a descriptor numbered 1024 or more."""
    if hasattr(select, 'poll'):
        poller = select.poll()
        for fd in fds:
            poller.register(fd, select.POLLIN)
        return [fd for fd, _event in poller.poll()]
    return select.select(fds, [], [])[0]


def _wait_writable(fd):
    if hasattr(select, 'poll'):
        poller = select.poll()
        poller.register(fd, select.POLLOUT)
        poller.poll()
    else:
        select.select([], [fd], [])


def _write_all(fd, data):
    while data:
        try:
            data = data[os.write(fd, data):]
        except BlockingIOError:
            # A terminal someone set non-blocking: wait for room rather than
            # take "not now" for "gone".
            _wait_writable(fd)


def _pending(fd):
    """Bytes written to a pipe that nobody has read yet."""
    try:
        return int.from_bytes(fcntl.ioctl(fd, termios.FIONREAD, b'\0\0\0\0'), sys.byteorder)
    except OSError:
        return 0


class _Stream:
    """stdout or stderr (`fd` 1 or 2), redirected into a pipe."""

    def __init__(self, fd):
        self.fd = fd
        self.saved_fd = None  # a copy of the original: where its output is still to go
        self.read_fd = None
        self.write_fd = None  # only until `fd` itself has become the pipe's write end
        self.read_total = 0  # bytes copied out of the pipe so far
        self.at_end = False
        self.terminal_ok = True
        self.writing = False  # in the middle of passing a chunk on to the terminal

    def to_terminal(self, chunk):
        if self.terminal_ok:
            self.writing = True
            try:
                _write_all(self.saved_fd, chunk)
            except (OSError, ValueError):
                # The terminal side went away (`qiime2-its ... | head`):
                # keep reading, or the step blocks on a full pipe.
                self.terminal_ok = False
            finally:
                self.writing = False


class _Tee:
    """stdout and stderr of this process (and of every child it starts) each
    redirected into a pipe; one thread copies what arrives on either to the
    stream it was meant for and to the log.

    Notes are put in the log by that same thread, each when it has copied
    exactly what had been printed when the note was made -- so a note sits
    after the output that preceded it however far behind the copying is
    (a slow terminal holds it up as long as it likes).
    """

    def __init__(self, log_path):
        self._log_path = log_path
        self._log = None
        # Held to read from a pipe and write that to the log in one go, so
        # that under it "copied so far" and "in the log" are the same thing.
        self._lock = threading.Lock()
        self._streams = []
        self._notes = collections.deque()  # (text, {stream: its read_total to wait for})
        self._copying = False  # the copying thread is running, and placing the notes
        self._threads = []

    def start(self):
        to_redirect = [fd for fd in (1, 2) if _is_open(fd)]  # asked before opening anything: see _above_stdio()
        try:
            self._log_path.parent.mkdir(parents=True, exist_ok=True)
            log_fd = _above_stdio(os.open(self._log_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o666))
            self._log = os.fdopen(log_fd, 'wb')
        except OSError as error:
            self.warn(f'cannot write {self._log_path} ({error}); this step is not logged')
        _flush_python_streams()
        for fd in to_redirect:
            stream = _Stream(fd)
            # Each descriptor is on `stream` the moment it exists, and
            # `stream` in the list before it has any: wherever this stops
            # (an error, Ctrl-C), stop() finds everything there is to undo.
            self._streams.append(stream)
            stream.saved_fd = _above_stdio(os.dup(fd))
            stream.read_fd, stream.write_fd = os.pipe()
            stream.read_fd = _above_stdio(stream.read_fd)
            stream.write_fd = _above_stdio(stream.write_fd)
            os.dup2(stream.write_fd, fd)
            os.close(stream.write_fd)
            stream.write_fd = None
        if self._streams:
            thread = threading.Thread(target=self._pump, daemon=True)
            self._copying = True
            self._threads.append(thread)  # before start(): interrupted while starting, it may be running
            thread.start()

    def stop(self):
        """Put stdout and stderr back and finish the log. Every part of it
        can be done twice: after a start() that failed half way, and again
        if a first stop() was itself interrupted."""
        _flush_python_streams()
        for stream in self._streams:
            if stream.saved_fd is not None:
                # Putting the original back closes the pipe's last writer in
                # this process, which is what ends the copying.
                with contextlib.suppress(OSError):
                    os.dup2(stream.saved_fd, stream.fd)
            if stream.write_fd is not None:
                write_fd, stream.write_fd = stream.write_fd, None
                with contextlib.suppress(OSError):
                    os.close(write_fd)
        threads = [thread for thread in self._threads if thread.ident is not None]  # those that did start
        if not threads:
            self._copying = False
            for stream in self._streams:  # never handed to a thread, which would have closed them
                if stream.read_fd is not None:
                    read_fd, stream.read_fd = stream.read_fd, None
                    with contextlib.suppress(OSError):
                        os.close(read_fd)
        self._wait_for(threads)
        if not any(thread.is_alive() for thread in threads):
            for stream in self._streams:
                if stream.saved_fd is not None:
                    saved_fd, stream.saved_fd = stream.saved_fd, None
                    with contextlib.suppress(OSError):
                        os.close(saved_fd)
        with self._lock:
            self._write_notes(everything=True)
            self._copying = False
            if self._log is not None:
                log, self._log = self._log, None
                with contextlib.suppress(OSError):
                    log.close()

    def _wait_for(self, threads):
        """Wait for the copying to finish -- for as long as there is
        something left to copy, however slowly the terminal takes it (a
        paused pager must cost time, not the end of the log). Once there is
        nothing left, only for _DRAIN_SECONDS: what still holds the pipes
        open then is a process the step left running in the background,
        which must not hang the pipeline. Its later output still reaches the
        terminal (hence the saved descriptors staying open for it), just not
        the log.
        """
        idle_since = None
        while any(thread.is_alive() for thread in threads):
            with self._lock:
                busy = any(stream.writing or (not stream.at_end and _pending(stream.read_fd))
                           for stream in self._streams)
            if busy:
                idle_since = None
            elif idle_since is None:
                idle_since = time.monotonic()
            elif time.monotonic() - idle_since >= _DRAIN_SECONDS:
                return
            threads[0].join(timeout=0.05)

    def note(self, text):
        data = (text + '\n').encode('utf-8', 'replace')
        _flush_python_streams()
        with self._lock:
            waits_for = {stream: stream.read_total + _pending(stream.read_fd)
                         for stream in self._streams if self._copying and not stream.at_end}
            if self._notes or any(total > stream.read_total for stream, total in waits_for.items()):
                self._notes.append((data, waits_for))
            else:
                self._write_log(data)

    def warn(self, message):
        data = f'Warning: {message}.\n'.encode('utf-8', 'replace')
        saved_stderr = next((stream.saved_fd for stream in self._streams
                             if stream.fd == 2 and stream.saved_fd is not None), 2)
        with contextlib.suppress(OSError):
            _write_all(saved_stderr, data)

    def _write_log(self, data):
        """With self._lock held."""
        if self._log is None:
            return
        try:
            self._log.write(data)
            self._log.flush()
        except (OSError, ValueError) as error:
            # A full disk, typically. The copying to the terminal must go
            # on: a pipe nobody reads blocks whatever writes to it, and the
            # run would hang instead of failing on its own "no space left".
            self._log = None
            self.warn(f'cannot write to {self._log_path} ({error}); the rest of this step is not logged')

    def _write_notes(self, everything=False):
        """With self._lock held: the notes whose turn has come, in order."""
        while self._notes and (everything or all(stream.read_total >= total
                                                 for stream, total in self._notes[0][1].items())):
            self._write_log(self._notes.popleft()[0])

    def _pump(self):
        try:
            self._copy()
        except Exception as error:  # noqa: BLE001 -- whatever it is, see below
            # This thread ending here would leave the pipes unread: the
            # first tool to print more than a pipe holds would block for
            # good, with no sign of why. Give up on the log, not on the step.
            with self._lock:
                self._write_notes(everything=True)
                self._copying = False
                self._log = None
            self.warn(f'logging to {self._log_path} failed ({error!r}); the rest of this step is not logged')
            self._copy_plainly()

    def _copy(self):
        streams = {stream.read_fd: stream for stream in self._streams}
        while streams:
            with self._lock:
                self._write_notes()
                if self._notes:
                    # Only from the streams the next note still waits for:
                    # reading on in another would put later output before it.
                    wanted = [fd for fd, stream in streams.items()
                              if self._notes[0][1].get(stream, 0) > stream.read_total]
                    if not wanted:  # what it waited for can no longer come
                        self._write_log(self._notes.popleft()[0])
                        continue
                else:
                    wanted = list(streams)
            for read_fd in _wait_readable(wanted):
                stream = streams[read_fd]
                with self._lock:
                    limit = _CHUNK
                    if self._notes:
                        limit = min(limit, self._notes[0][1].get(stream, 0) - stream.read_total)
                        if limit <= 0:
                            continue
                    chunk = os.read(read_fd, limit)
                    stream.read_total += len(chunk)
                    if chunk:
                        self._write_log(chunk)
                        self._write_notes()
                    else:
                        stream.at_end = True
                if chunk:
                    stream.to_terminal(chunk)
                else:
                    os.close(read_fd)
                    del streams[read_fd]

    def _copy_plainly(self):
        """What is left when _copy() has failed: nothing but reads and
        writes, a thread per stream."""
        def copy(stream):
            with contextlib.suppress(OSError):
                while True:
                    chunk = os.read(stream.read_fd, _CHUNK)
                    if not chunk:
                        break
                    stream.to_terminal(chunk)
                os.close(stream.read_fd)
        remaining = [stream for stream in self._streams if not stream.at_end]
        for stream in remaining[1:]:
            thread = threading.Thread(target=copy, args=(stream,), daemon=True)
            with contextlib.suppress(RuntimeError):
                thread.start()
                self._threads.append(thread)
        if remaining:
            copy(remaining[0])


@contextlib.contextmanager
def tee_output(log_path):
    """While active, everything written to this process's stdout and stderr
    -- by Python or by any child process -- also goes to `log_path`, which is
    started afresh. Yields nothing; use note()/command() to write to the log
    alone.

    Never raises on its own account: a log that can't be written, a standard
    stream that can't be redirected (closed), or a redirection that fails
    half way costs the log, or part of it -- not the step, and never the
    streams themselves, which are put back whatever happens.
    """
    global _active
    tee = _Tee(log_path)
    previous = _active
    try:
        try:
            tee.start()
        except Exception as error:  # noqa: BLE001 -- see the docstring
            tee.stop()
            tee.warn(f'cannot log this step to {log_path} ({error!r})')
        _active = tee
        yield
    finally:
        _active = previous
        try:
            tee.stop()
        except BaseException:  # Ctrl-C while putting the streams back: finish that first
            tee.stop()
            raise
