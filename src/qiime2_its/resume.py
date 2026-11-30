"""Resuming a run: which pipeline steps an earlier run into the same output
folder already completed, and whether what they produced still matches this
run's inputs and settings.

cli/pipeline.py declares every step through StepRunner.step(), in pipeline
order. A step is reused instead of run again when all of these hold:

* an earlier run completed it (a step that crashed or was interrupted is
  never recorded);
* its *key* is unchanged -- a hash of the settings it was declared with, the
  QIIME2 environment, and the *token* of every step or input file it needs;
* every output it produced is still there.

A step that runs gets a new random token, and an input file's token is a hash
of its content. So anything that changes -- a setting, an input file, the
installed QIIME2 plugins -- makes exactly the steps downstream of it run
again, and so does redoing a step for any other reason (its output was
deleted, say): steps with a random component (rarefaction, the sample
classifiers) don't reproduce the same output twice, so nothing computed from
their previous output can be kept.

To make a change invalidate a step that wouldn't otherwise notice it (its
command line was fixed in a new release, say), add an entry to the `params`
it is declared with.

The record lives in <output>/pipeline_state.json. Like report_data.py and
provenance.py, nothing here touches QIIME2 or subprocess.
"""
import hashlib
import json
import os
import shutil
import time
import uuid
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

STATE_FILE = 'pipeline_state.json'
_STATE_FORMAT = 1

EXECUTED = 'run'
REUSED = 'reused'

# A file modified this shortly before it was hashed could be modified again
# within the same timestamp tick without its recorded size and modification
# time changing; such a file is read again next time rather than trusted.
# 2 s covers the coarsest filesystem timestamps in use (FAT).
_RACY_WINDOW_NS = 2_000_000_000


def combine(value):
    """One token standing for a JSON-serializable value (an input made of
    several files, the installed plugin versions, ...)."""
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def _file_digest(path):
    digest = hashlib.blake2b(digest_size=20)
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


class StepRunner:
    def __init__(self, output_folder, qiime2_its_version, environment, restart=False):
        """`environment` is a token for everything outside the pipeline's own
        settings that every step's output depends on (the QIIME2 plugin
        versions); `restart` runs every step again regardless of the record.
        """
        self.output_folder = Path(output_folder)
        self._version = qiime2_its_version
        self._environment = environment
        self._restart = restart
        self._state_path = self.output_folder / STATE_FILE
        self._state = self._load()
        self._tokens = {}  # every input and step declared by this run so far
        self._log = []

    @property
    def has_record(self):
        """Whether an earlier run left anything to resume from."""
        return bool(self._state['steps'])

    def _load(self):
        empty = {'format': _STATE_FORMAT, 'steps': {}, 'files': {}}
        try:
            state = json.loads(self._state_path.read_text())
        except FileNotFoundError:
            return empty
        except (OSError, ValueError):
            state = None
        if (not isinstance(state, dict) or state.get('format') != _STATE_FORMAT
                or not isinstance(state.get('steps'), dict) or not isinstance(state.get('files'), dict)):
            print(f'Warning: {self._state_path} is unreadable or from another version of qiime2-its -- '
                  f'ignoring it and running every step.')
            return empty
        return state

    def _save(self):
        # .tmp-then-replace(), as for run_metadata.json: a run killed
        # mid-write must leave the previous record, not half of a new one.
        tmp_path = self._state_path.with_name(self._state_path.name + '.tmp')
        tmp_path.write_text(json.dumps(self._state, indent=2))
        tmp_path.replace(self._state_path)

    # --- inputs ---

    def file_digests(self, paths, workers=1):
        """{path: content digest} for the run's input files. A file whose
        size and modification time are unchanged since it was last hashed
        isn't read again, so resuming doesn't re-read every fastq file --
        while a file that was only copied or touched still counts as
        unchanged, unlike with a timestamp comparison."""
        cached = self._state['files']

        def entry(path):
            stat = os.stat(path)
            previous = cached.get(os.path.abspath(path), {})
            if (previous.get('digest') and previous.get('size') == stat.st_size
                    and previous.get('mtime_ns') == stat.st_mtime_ns
                    and stat.st_mtime_ns + _RACY_WINDOW_NS < previous.get('hashed_ns', 0)):
                return previous
            hashed_ns = time.time_ns()  # before reading: an edit during the read must not be trusted either
            return {'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns, 'hashed_ns': hashed_ns,
                    'digest': _file_digest(path)}

        with ThreadPoolExecutor(max_workers=max(1, workers)) as executor:
            entries = dict(zip(paths, executor.map(entry, paths)))
        # Replaced, not updated: entries for files this run doesn't use
        # would otherwise pile up forever.
        self._state['files'] = {os.path.abspath(path): entries[path] for path in paths}
        self._save()
        return {path: entries[path]['digest'] for path in paths}

    def add_input(self, name, token):
        """Declare something steps can list in `needs` that isn't itself a
        step: an input file (or set of files), by its content token."""
        self._tokens[name] = token

    # --- steps ---

    def step(self, name, description, action, *, needs, outputs, params=None, always=False, enabled=True):
        """Run `action()` unless this step's record is still current (see the
        module docstring). Returns True if it ran.

        `needs`: the steps/inputs whose output it reads, all declared
        earlier. `outputs`: what it writes, relative to the output folder; a
        folder stands for everything in it, and a glob pattern ("x-*.qzv")
        for however many files the step turns out to write. `params`: the
        settings its output depends on (not threads and the like). `always`:
        never reuse it.

        `enabled=False` declares a step this run was asked to skip
        (--skip-advanced-stats, --skip-report): `action()` is not run, and
        what an earlier run produced is kept if it is still current, deleted
        if it is not. Skipping a step must neither throw away results that
        are still valid -- hours of work, for some -- nor leave stale ones
        in a folder the report is built from.

        Whatever a previous run of this step left behind is deleted before
        `action()` runs, so a step never builds on its own stale output.
        """
        key = combine({'step': name, 'params': params or {}, 'environment': self._environment,
                       'needs': {need: self._tokens[need] for need in needs}})
        record = self._state['steps'].get(name)
        why = self._why_rerun(record, key, always and enabled)
        if not enabled:
            self._tokens[name] = None
            if record is None:
                return False
            if why is None:
                self._tokens[name] = record['token']
                print(f'{description}: skipped by this run; kept from an earlier one, still valid.')
                self._log.append(self._log_entry(name, REUSED, record))
                return False
            outputs_left = [output for output in record.get('outputs', []) if os.path.lexists(self._path(output))]
            if outputs_left:
                print(f'{description}: skipped by this run, and out of date -- removing '
                      f'{", ".join(outputs_left)}')
            self._remove(outputs_left)
            del self._state['steps'][name]
            self._save()
            return False
        if why is None:
            self._tokens[name] = record['token']
            print(f'{description}: already done, kept.')
            self._log.append(self._log_entry(name, REUSED, record))
            return False

        self._remove((record or {}).get('outputs', []))
        self._remove(self._expand(outputs))
        if record is not None:
            # Before, not after: once its outputs are gone (or half
            # rewritten), nothing may still claim this step is complete.
            del self._state['steps'][name]
            self._save()

        print(f'{description}...' + (f' ({why})' if why else ''))
        started = time.monotonic()
        action()
        record = {
            'key': key,
            'token': uuid.uuid4().hex,
            'outputs': self._expand(outputs),
            'finished': datetime.now().astimezone().isoformat(timespec='seconds'),
            'duration_seconds': round(time.monotonic() - started, 1),
            'qiime2_its_version': self._version,
        }
        self._state['steps'][name] = record
        self._tokens[name] = record['token']
        self._save()
        self._log.append(self._log_entry(name, EXECUTED, record))
        return True

    def _why_rerun(self, record, key, always):
        """None if the step's record is current; otherwise why it has to
        run, for the user ('' when there's nothing to explain: a step that
        simply hasn't run yet, or one that runs every time)."""
        if always or record is None:
            return ''
        if self._restart:
            return 'redoing: --restart'
        if record.get('key') != key:
            return 'redoing: its inputs or settings changed'
        for output in record.get('outputs', []):
            if not os.path.lexists(self._path(output)):
                return f'redoing: {output} is missing'
        return None

    def remove_orphans(self, keep=()):
        """Delete what steps recorded by an earlier run produced, if this
        run doesn't declare those steps at all (ITS extraction, size
        filtering or -rc switched off): intermediates of a pipeline layout
        this run doesn't have, which nothing could tell apart from its own.

        Call once every step but those named in `keep` has been declared.
        """
        claimed = {output for name in self._tokens if name in self._state['steps']
                   for output in self._state['steps'][name]['outputs']}
        orphans = [name for name in self._state['steps'] if name not in self._tokens and name not in keep]
        for name in orphans:
            outputs = [output for output in self._state['steps'][name].get('outputs', [])
                       if output not in claimed]
            if any(os.path.lexists(self._path(output)) for output in outputs):
                print(f'Removing the outputs of the "{name}" step, which is not part of this run: '
                      f'{", ".join(outputs)}')
            self._remove(outputs)
            del self._state['steps'][name]
        if orphans:
            self._save()

    def declared(self):
        """Every input and step declared so far, in order."""
        return list(self._tokens)

    def summary(self):
        """One entry per step declared so far, in order -- for run_metadata.json."""
        return list(self._log)

    @staticmethod
    def _log_entry(name, status, record):
        return {'step': name, 'status': status, 'finished': record.get('finished'),
                'duration_seconds': record.get('duration_seconds'),
                'qiime2_its_version': record.get('qiime2_its_version')}

    # --- output paths ---

    def _path(self, relative):
        """Absolute path of an output, refusing anything that isn't strictly
        inside the output folder: these paths get deleted, and some come
        from a JSON file on disk."""
        normalized = os.path.normpath(relative)
        if os.path.isabs(normalized) or normalized == '.' or normalized.split(os.sep)[0] == '..':
            raise ValueError(f'Not a path inside the output folder {self.output_folder}: {relative!r}')
        return self.output_folder / normalized

    def _expand(self, outputs):
        expanded = []
        for output in outputs:
            path = self._path(output)
            if '*' in output:
                expanded.extend(sorted(match.relative_to(self.output_folder).as_posix()
                                       for match in self.output_folder.glob(output)))
            else:
                expanded.append(path.relative_to(self.output_folder).as_posix())
        return expanded

    def _remove(self, outputs):
        for output in outputs:
            path = self._path(output)
            if path.is_dir() and not path.is_symlink():
                shutil.rmtree(path)
            elif os.path.lexists(path):
                path.unlink()
