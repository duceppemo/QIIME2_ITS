import zipfile

import pytest

from qiime2_its import classifier_memory
from qiime2_its.classifier_memory import GB

UUID = '7f6a2c1e-0000-4000-8000-000000000000'

# The full UNITE classifier and the sequences of the worked example.
UNITE = 12767457280
SEQUENCES = 8752


def _qza(path, members):
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as archive:
        for name, content in members.items():
            archive.writestr(f'{UUID}/{name}', content)
    return path


@pytest.fixture
def classifier(tmp_path):
    """A classifier artifact that claims to be `UNITE` bytes once unpacked,
    in a file of a few bytes: only the zip directory is ever read."""
    path = _qza(tmp_path / 'classifier.qza', {'data/sklearn_pipeline.tar': b'', 'metadata.yaml': b'x'})
    real_size = classifier_memory._member_size

    def size(qza, suffix):
        return UNITE if real_size(qza, suffix) is not None else None
    return path, size


@pytest.fixture
def sequences(tmp_path):
    fasta = ''.join(f'>feature{i}\nACGT\nACGT\n' for i in range(SEQUENCES))
    return _qza(tmp_path / 'rep-seqs.qza', {'data/dna-sequences.fasta': fasta})


class TestReadingTheArtifacts:
    def test_classifier_size_is_the_unpacked_size_of_the_pipeline(self, tmp_path):
        path = _qza(tmp_path / 'c.qza', {'data/sklearn_pipeline.tar': b'\0' * 5000,
                                         'data/sklearn_version.json': b'{}'})
        assert path.stat().st_size < 5000  # compressed: the file's own size says nothing
        assert classifier_memory.classifier_size(path) == 5000

    def test_what_is_not_a_classifier_has_no_size(self, tmp_path):
        not_a_zip = tmp_path / 'empty.qza'
        not_a_zip.write_bytes(b'')
        assert classifier_memory.classifier_size(tmp_path / 'missing.qza') is None
        assert classifier_memory.classifier_size(not_a_zip) is None
        assert classifier_memory.classifier_size(_qza(tmp_path / 'other.qza', {'data/taxonomy.tsv': b'x'})) is None

    def test_count_sequences(self, sequences):
        assert classifier_memory.count_sequences(sequences) == SEQUENCES

    def test_count_sequences_of_something_else(self, tmp_path):
        assert classifier_memory.count_sequences(tmp_path / 'missing.qza') is None
        assert classifier_memory.count_sequences(_qza(tmp_path / 'o.qza', {'data/taxonomy.tsv': b'>x'})) is None


class TestEstimate:
    # Peak memory that cannot be reclaimed (anonymous + shared), in GB,
    # measured on QIIME2 2026.7 with the classifier and sequences above.
    MEASURED = {1: 51.2, 2: 60.1, 8: 74.7, 20: 133.0, 40: 230.3}

    @pytest.mark.parametrize('n_jobs, measured', sorted(MEASURED.items()))
    def test_covers_what_was_measured_without_doubling_it(self, n_jobs, measured):
        estimated = classifier_memory.estimate(n_jobs, UNITE, SEQUENCES) / GB
        assert measured <= estimated <= 1.6 * measured

    def test_grows_with_the_workers_the_classifier_and_the_sequences(self):
        base = classifier_memory.estimate(8, UNITE, SEQUENCES)
        assert classifier_memory.estimate(9, UNITE, SEQUENCES) > base
        assert classifier_memory.estimate(8, 2 * UNITE, SEQUENCES) > base
        assert classifier_memory.estimate(8, UNITE, 2 * SEQUENCES) > base
        assert all(classifier_memory.estimate(n + 1, UNITE, SEQUENCES) > classifier_memory.estimate(n, UNITE, SEQUENCES)
                   for n in range(1, 64))

    def test_workers_with_full_batches_are_counted_like_the_single_process(self):
        """Nothing was measured there. With the measurements' small batches
        5 copies of the probabilities fit; a worker with a batch of the
        largest size is at its peak as long as the single process is,
        which holds 7."""
        table = UNITE / 2
        row = table / 8192
        fixed = 2 * UNITE + 2 * table
        assert classifier_memory.estimate(2, UNITE, 40_000) == int(fixed + 7 * 40_000 * row)
        assert classifier_memory.estimate(2, UNITE, 20_000) == int(fixed + 6 * 20_000 * row)  # half-full batches
        small = classifier_memory.estimate(2, UNITE, 200)
        assert int(fixed + 5 * 200 * row) <= small <= int(fixed + 5.02 * 200 * row)

    def test_a_temporary_folder_in_memory_adds_the_unpacked_classifier(self):
        """QIIME2 unpacks the artifact into the temporary folder to read
        it: 11.9 GB of file cache when measured -- of memory on a tmpfs."""
        on_disk = classifier_memory.estimate(8, UNITE, SEQUENCES)
        assert classifier_memory.estimate(8, UNITE, SEQUENCES, temp_in_memory=True) == on_disk + UNITE

    def test_sequences_beyond_the_largest_batch_are_not_classified_at_once(self):
        """q2-feature-classifier never gives a worker more than 20000
        sequences at a time: a million sequences need no more memory than
        what the workers can hold of them."""
        assert classifier_memory.estimate(1, UNITE, 1_000_000) == classifier_memory.estimate(1, UNITE, 20_000)
        assert classifier_memory.estimate(4, UNITE, 1_000_000) == classifier_memory.estimate(4, UNITE, 80_000)
        assert classifier_memory.estimate(4, UNITE, 80_000) > classifier_memory.estimate(4, UNITE, 79_999)


class TestAvailableMemory:
    def _proc(self, tmp_path, available_kb, cgroup='/'):
        proc = tmp_path / 'proc'
        (proc / 'self').mkdir(parents=True)
        (proc / 'meminfo').write_text(f'MemTotal:  99999999 kB\nMemFree:  1 kB\nMemAvailable:   {available_kb} kB\n')
        (proc / 'self' / 'cgroup').write_text(f'0::{cgroup}\n')
        return proc

    def _cgroup(self, folder, limit, current=0, file_cache=0):
        folder.mkdir(parents=True, exist_ok=True)
        (folder / 'memory.max').write_text(f'{limit}\n')
        (folder / 'memory.current').write_text(f'{current}\n')
        (folder / 'memory.stat').write_text(f'anon 1\ninactive_file {file_cache}\nactive_file 0\n')

    def test_what_the_kernel_calls_available(self, tmp_path):
        proc = self._proc(tmp_path, 2048)
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 2048 * 1024

    def test_an_unlimited_cgroup_changes_nothing(self, tmp_path):
        proc = self._proc(tmp_path, 2048, cgroup='/job')
        self._cgroup(tmp_path / 'cgroup' / 'job', 'max')
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 2048 * 1024

    def test_a_cgroup_limit_below_the_machine(self, tmp_path):
        """A container or a batch job: the machine's memory is not the job's."""
        proc = self._proc(tmp_path, 64 * 1024 * 1024, cgroup='/batch/job_7')
        self._cgroup(tmp_path / 'cgroup' / 'batch' / 'job_7', 8 * GB, current=3 * GB, file_cache=2 * GB)
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 7 * GB  # cache is given back

    def test_the_tightest_limit_up_to_the_root_counts(self, tmp_path):
        proc = self._proc(tmp_path, 64 * 1024 * 1024, cgroup='/batch/job_7')
        self._cgroup(tmp_path / 'cgroup' / 'batch', 4 * GB, current=1 * GB)
        self._cgroup(tmp_path / 'cgroup' / 'batch' / 'job_7', 'max')
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 3 * GB

    def test_memory_high_is_a_limit_too(self, tmp_path):
        """systemd's MemoryHigh=, Kubernetes memory QoS: nothing is killed
        above it, the job is throttled into reclaiming -- and stalls."""
        proc = self._proc(tmp_path, 64 * 1024 * 1024, cgroup='/job')
        self._cgroup(tmp_path / 'cgroup' / 'job', 'max', current=1 * GB)
        (tmp_path / 'cgroup' / 'job' / 'memory.high').write_text(f'{6 * GB}\n')
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 5 * GB
        (tmp_path / 'cgroup' / 'job' / 'memory.high').write_text('max\n')
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 64 * GB

    def _cgroup_v1(self, folder, limit, usage=0, file_cache=0):
        folder.mkdir(parents=True, exist_ok=True)
        (folder / 'memory.limit_in_bytes').write_text(f'{limit}\n')
        (folder / 'memory.usage_in_bytes').write_text(f'{usage}\n')
        (folder / 'memory.stat').write_text(f'cache 5\ntotal_inactive_file {file_cache}\ntotal_active_file 0\n')

    def test_a_cgroup_v1_limit(self, tmp_path):
        """Still what a Slurm job gets on RHEL 8 and older nodes: the limit
        went unseen, and a 64 GB job on a 512 GB node was planned for 512."""
        proc = self._proc(tmp_path, 512 * 1024 * 1024)
        (proc / 'self' / 'cgroup').write_text('12:cpu,cpuacct:/slurm/uid_1000\n'
                                              '5:memory:/slurm/uid_1000/job_7/step_batch\n'
                                              '1:name=systemd:/system.slice/slurmd.service\n')
        memory = tmp_path / 'cgroup' / 'memory'
        self._cgroup_v1(memory / 'slurm' / 'uid_1000' / 'job_7', 64 * GB, usage=10 * GB, file_cache=4 * GB)
        self._cgroup_v1(memory / 'slurm' / 'uid_1000' / 'job_7' / 'step_batch', 9223372036854771712)
        self._cgroup_v1(memory, 9223372036854771712)
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 58 * GB

    def test_cgroup_v1_without_a_limit_changes_nothing(self, tmp_path):
        proc = self._proc(tmp_path, 2048)
        (proc / 'self' / 'cgroup').write_text('5:memory:/user.slice\n')
        self._cgroup_v1(tmp_path / 'cgroup' / 'memory' / 'user.slice', 9223372036854771712)
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 2048 * 1024

    def test_a_cgroup_named_in_another_encoding(self, tmp_path):
        proc = self._proc(tmp_path, 2048)
        (proc / 'self' / 'cgroup').write_bytes(b'0::/user.slice/t\xe2che\n')
        assert classifier_memory.available_memory(proc, tmp_path / 'cgroup') == 2048 * 1024

    def test_unknown_where_there_is_nothing_to_read(self, tmp_path):
        assert classifier_memory.available_memory(tmp_path / 'no_proc', tmp_path / 'no_cgroup') is None


class TestTempIsInMemory:
    MOUNTS = ('/dev/nvme0n1p2 / ext4 rw,relatime 0 0\n'
              'tmpfs /run tmpfs rw,nosuid 0 0\n'
              'tmpfs /scratch/in\\040memory tmpfs rw 0 0\n'
              '/dev/sdb1 /run/media/disk ext4 rw 0 0\n')

    @pytest.mark.parametrize('folder, expected', [
        ('/tmp', False),
        ('/run/user/1000/job', True),
        ('/run', True),
        ('/run/media/disk/tmp', False),  # the innermost mount decides
        ('/scratch/in memory/x', True),
        ('/runner/tmp', False),          # not under /run
    ])
    def test_the_filesystem_the_folder_is_on(self, tmp_path, folder, expected):
        mounts = tmp_path / 'mounts'
        mounts.write_text(self.MOUNTS)
        assert classifier_memory.temp_is_in_memory(folder, mounts) is expected

    def test_of_two_mounts_on_one_folder_the_last_is_the_one_in_effect(self, tmp_path):
        """A cluster node with a tmpfs /tmp over which a job's prolog
        mounts scratch from a disk -- or the other way round."""
        mounts = tmp_path / 'mounts'
        mounts.write_text('/dev/sda1 / ext4 rw 0 0\ntmpfs /tmp tmpfs rw 0 0\n/dev/sda3 /tmp xfs rw 0 0\n')
        assert classifier_memory.temp_is_in_memory('/tmp/job_7', mounts) is False
        mounts.write_text('/dev/sda1 / ext4 rw 0 0\n/dev/sda3 /tmp xfs rw 0 0\ntmpfs /tmp tmpfs rw 0 0\n')
        assert classifier_memory.temp_is_in_memory('/tmp/job_7', mounts) is True

    def test_a_mount_point_that_is_not_utf8(self, tmp_path):
        """A share mounted on a folder named in Latin-1: reading the list
        of mounts raised UnicodeDecodeError, and the taxonomy step failed
        on it -- after DADA2, and again on every retry."""
        mounts = tmp_path / 'mounts'
        mounts.write_bytes(b'/dev/sda1 / ext4 rw 0 0\n//nas/donn\xe9es /mnt/donn\xe9es cifs rw 0 0\ntmpfs /run tmpfs rw 0 0\n')
        assert classifier_memory.temp_is_in_memory('/run/user/1000', mounts) is True
        assert classifier_memory.temp_is_in_memory('/tmp', mounts) is False

    def test_unknown_is_not_in_memory(self, tmp_path):
        assert classifier_memory.temp_is_in_memory('/tmp', tmp_path / 'no_mounts') is False


class TestFitJobs:
    @pytest.fixture(autouse=True)
    def _unite(self, classifier, sequences, monkeypatch):
        self.classifier, size = classifier
        self.sequences = sequences
        monkeypatch.setattr(classifier_memory, '_member_size', size)

    def fit(self, requested, available_gb, temp_in_memory=False):
        return classifier_memory.fit_jobs(requested, self.classifier, self.sequences, available=available_gb * GB,
                                          temp_in_memory=temp_in_memory)

    def test_enough_memory_changes_nothing(self):
        assert self.fit(40, 500) == (40, None)

    def test_fewer_workers_when_they_would_not_fit(self):
        n_jobs, note = self.fit(40, 128)
        assert 1 < n_jobs < 40
        usable = 0.9 * 128 * GB  # a tenth is left to everything else
        assert classifier_memory.estimate(n_jobs, UNITE, SEQUENCES) <= usable
        assert classifier_memory.estimate(n_jobs + 1, UNITE, SEQUENCES) > usable  # no fewer than needed
        assert f'{n_jobs} workers instead of the 40' in note
        assert '128 GB is available' in note and '--classifier-jobs' in note
        assert 'may run out of memory' not in note

    def test_a_tenth_of_the_memory_is_not_planned_into(self):
        """40 workers are estimated at 293 GB: the estimate is only some
        10% over what one or two workers were measured to take, and the
        measurements vary by as much."""
        n_jobs, note = self.fit(40, 300)
        assert n_jobs < 40
        # Said, or "need 293 GB, 300 GB is available, so fewer workers" reads as a mistake.
        assert 'estimated to need 293 GB of memory; 300 GB is available, of which 270 GB is counted on' in note
        assert self.fit(40, 330) == (40, None)

    def test_fewer_workers_when_the_temporary_folder_is_memory(self):
        assert self.fit(40, 330, temp_in_memory=True)[0] < 40
        assert self.fit(40, 128, temp_in_memory=True)[0] < self.fit(40, 128)[0]

    def test_one_worker_when_two_would_not_fit(self):
        n_jobs, note = self.fit(16, 64)
        assert n_jobs == 1
        assert '1 worker instead of the 16' in note and '1 worker is estimated at 56 GB' in note
        assert 'may run out of memory' not in note

    def test_says_so_when_even_one_worker_is_too_many(self):
        """Still runs: the estimate errs on the high side, and a smaller run
        of the step is not something the pipeline can offer."""
        n_jobs, note = self.fit(16, 16)
        assert n_jobs == 1
        assert 'may run out of memory' in note

    def test_one_worker_asked_for_gets_the_warning_too(self):
        """-t 1 used to skip the estimate altogether: no word of warning
        on the machines least likely to have the memory."""
        assert self.fit(1, 128) == (1, None)
        n_jobs, note = self.fit(1, 32)
        assert n_jobs == 1
        assert note.startswith('Taxonomy classification: 1 worker, estimated to need 56 GB')
        assert '32 GB is available' in note and 'may run out of memory' in note and 'instead of' not in note

    def test_when_nothing_fits_the_number_that_needs_least_is_used(self, monkeypatch):
        """The estimate does not have to grow with the workers (with many
        sequences, more workers mean smaller batches each): one worker is
        not by definition what needs least."""
        needs = {1: 120, 2: 110, 3: 130, 4: 140}
        monkeypatch.setattr(classifier_memory, 'estimate', lambda n_jobs, *args: needs[n_jobs] * GB)
        n_jobs, note = self.fit(4, 100)
        assert n_jobs == 2
        assert '2 workers instead of the 4' in note and 'may run out of memory' in note
        assert self.fit(4, 125)[0] == 2  # and when two fit and one does not, two it is
        assert self.fit(4, 150)[0] == 3  # the most that fit, not the first from the top that does not

    def test_nothing_to_estimate_from_changes_nothing(self, tmp_path):
        not_a_classifier = tmp_path / 'clf.qza'
        not_a_classifier.write_bytes(b'')
        assert classifier_memory.fit_jobs(40, not_a_classifier, self.sequences, available=GB) == (40, None)
        assert classifier_memory.fit_jobs(40, self.classifier, tmp_path / 'missing.qza', available=GB) == (40, None)

    def test_unknown_available_memory_changes_nothing(self, mocker):
        mocker.patch.object(classifier_memory, 'available_memory', return_value=None)
        assert classifier_memory.fit_jobs(40, self.classifier, self.sequences) == (40, None)
