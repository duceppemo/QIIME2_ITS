import pytest

from qiime2_its import qiime_wrapper


@pytest.fixture
def mock_run(mocker):
    return mocker.patch('qiime2_its.qiime_wrapper.subprocess.run')


def test_import_sequences(mock_run):
    qiime_wrapper.import_sequences('seq.fasta', 'seq.qza')
    mock_run.assert_called_once_with(
        ['qiime', 'tools', 'import', '--type', 'FeatureData[Sequence]',
         '--input-path', 'seq.fasta', '--output-path', 'seq.qza'],
        check=True)


def test_import_taxonomy(mock_run):
    qiime_wrapper.import_taxonomy('taxo.txt', 'taxo.qza')
    mock_run.assert_called_once_with(
        ['qiime', 'tools', 'import', '--type', 'FeatureData[Taxonomy]',
         '--input-format', 'HeaderlessTSVTaxonomyFormat',
         '--input-path', 'taxo.txt', '--output-path', 'taxo.qza'],
        check=True)


def test_train_naive_bayes_classifier_default(mock_run):
    qiime_wrapper.train_naive_bayes_classifier('seq.qza', 'taxo.qza', 'clf.qza')
    cmd = mock_run.call_args.args[0]
    assert cmd == ['qiime', 'feature-classifier', 'fit-classifier-naive-bayes',
                    '--i-reference-reads', 'seq.qza', '--i-reference-taxonomy', 'taxo.qza',
                    '--o-classifier', 'clf.qza']


def test_train_naive_bayes_classifier_verbose(mock_run):
    qiime_wrapper.train_naive_bayes_classifier('seq.qza', 'taxo.qza', 'clf.qza', verbose=True)
    cmd = mock_run.call_args.args[0]
    assert cmd[-1] == '--verbose'


def test_import_fastq_se(mock_run):
    qiime_wrapper.import_fastq_se('reads/', 'reads.qza')
    mock_run.assert_called_once_with(
        ['qiime', 'tools', 'import',
         '--type', 'SampleData[SequencesWithQuality]',
         '--input-format', 'CasavaOneEightSingleLanePerSampleDirFmt',
         '--input-path', 'reads/', '--output-path', 'reads.qza'],
        check=True)


def test_import_fastq_pe(mock_run):
    qiime_wrapper.import_fastq_pe('reads/', 'reads.qza')
    mock_run.assert_called_once_with(
        ['qiime', 'tools', 'import',
         '--type', 'SampleData[PairedEndSequencesWithQuality]',
         '--input-format', 'CasavaOneEightSingleLanePerSampleDirFmt',
         '--input-path', 'reads/', '--output-path', 'reads.qza'],
        check=True)


def test_dada2_denoise_single_no_trimming(mock_run):
    qiime_wrapper.dada2_denoise_single('r.qza', 'rep.qza', 't.qza', 's.qza', 'bts.qza')
    # Full-list equality, not per-flag lookups: the latter can't catch e.g.
    # --o-table and --o-denoising-stats being swapped, since both checks
    # would still find *a* flag at *some* index and never compare the two
    # output paths against each other.
    mock_run.assert_called_once_with(
        ['qiime', 'dada2', 'denoise-single',
         '--p-n-threads', '0',
         '--p-trim-left', '0',
         '--p-trunc-len', '0',
         '--p-max-ee', '2.0',
         '--p-trunc-q', '2',
         '--p-pooling-method', 'independent',
         '--p-chimera-method', 'consensus',
         '--p-min-fold-parent-over-abundance', '1.0',
         '--p-no-allow-one-off',
         '--p-n-reads-learn', '1000000',
         '--i-demultiplexed-seqs', 'r.qza',
         '--o-representative-sequences', 'rep.qza',
         '--o-table', 't.qza',
         '--o-denoising-stats', 's.qza',
         '--o-base-transition-stats', 'bts.qza'],
        check=True)


def test_dada2_denoise_paired_no_trimming(mock_run):
    qiime_wrapper.dada2_denoise_paired('r.qza', 'rep.qza', 't.qza', 's.qza', 'bts.qza')
    mock_run.assert_called_once_with(
        ['qiime', 'dada2', 'denoise-paired',
         '--p-n-threads', '0',
         '--p-trim-left-f', '0',
         '--p-trim-left-r', '0',
         '--p-trunc-len-f', '0',
         '--p-trunc-len-r', '0',
         '--p-max-ee-f', '2.0',
         '--p-max-ee-r', '2.0',
         '--p-trunc-q', '2',
         '--p-pooling-method', 'independent',
         '--p-chimera-method', 'consensus',
         '--p-min-fold-parent-over-abundance', '1.0',
         '--p-no-allow-one-off',
         '--p-n-reads-learn', '1000000',
         '--i-demultiplexed-seqs', 'r.qza',
         '--o-representative-sequences', 'rep.qza',
         '--o-table', 't.qza',
         '--o-denoising-stats', 's.qza',
         '--o-base-transition-stats', 'bts.qza'],
        check=True)


def test_dada2_denoise_single_defaults_match_qiime2(mock_run):
    qiime_wrapper.dada2_denoise_single('r.qza', 'rep.qza', 't.qza', 's.qza', 'bts.qza')
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-max-ee') + 1] == '2.0'
    assert cmd[cmd.index('--p-trunc-q') + 1] == '2'
    assert cmd[cmd.index('--p-pooling-method') + 1] == 'independent'
    assert cmd[cmd.index('--p-chimera-method') + 1] == 'consensus'
    assert '--p-no-allow-one-off' in cmd


def test_dada2_denoise_single_ion_torrent_style_overrides(mock_run):
    qiime_wrapper.dada2_denoise_single('r.qza', 'rep.qza', 't.qza', 's.qza', 'bts.qza',
                                        max_ee=5.0, allow_one_off=True)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-max-ee') + 1] == '5.0'
    assert '--p-allow-one-off' in cmd
    assert '--p-no-allow-one-off' not in cmd


def test_dada2_denoise_paired_uses_separate_max_ee_per_direction(mock_run):
    qiime_wrapper.dada2_denoise_paired('r.qza', 'rep.qza', 't.qza', 's.qza', 'bts.qza', max_ee_f=1.0, max_ee_r=3.0)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-max-ee-f') + 1] == '1.0'
    assert cmd[cmd.index('--p-max-ee-r') + 1] == '3.0'


def test_core_diversity_sampling_depth_override(mock_run):
    qiime_wrapper.core_diversity(4, 'metadata.tsv', 'rooted.qza', 'table.qza', 'out', sampling_depth=50)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-sampling-depth') + 1] == '50'


def test_core_diversity_actually_runs(mock_run):
    """Regression test: the original code built this command but never called
    subprocess.run(), so the core-diversity step silently no-op'd."""
    qiime_wrapper.core_diversity(4, 'metadata.tsv', 'rooted.qza', 'table.qza', 'out')
    # Full-list equality: '--i-phylogeny' in cmd / '--i-table' in cmd alone
    # can't catch the two values (rooted.qza / table.qza) being swapped --
    # both flags would still be found, just each pointing at the other's file.
    mock_run.assert_called_once_with(
        ['qiime', 'diversity', 'core-metrics-phylogenetic',
         '--p-n-jobs-or-threads', '4',
         '--p-sampling-depth', '1000',
         '--i-phylogeny', 'rooted.qza',
         '--i-table', 'table.qza',
         '--m-metadata-file', 'metadata.tsv',
         '--output-dir', 'out/core-metrics-results'],
        check=True)


def test_all_wrapper_calls_use_check_true(mock_run):
    qiime_wrapper.export('x.qza', 'out/')
    assert mock_run.call_args.kwargs.get('check') is True


def test_sample_summarize(mock_run):
    qiime_wrapper.sample_summarize('meta.tsv', 'table.qza', 'table.qzv', 'ff.qza', 'sf.qza')
    cmd = mock_run.call_args.args[0]
    assert cmd == ['qiime', 'feature-table', 'summarize',
                    '--m-metadata-file', 'meta.tsv', '--i-table', 'table.qza',
                    '--o-summary', 'table.qzv', '--o-feature-frequencies', 'ff.qza',
                    '--o-sample-frequencies', 'sf.qza']


def test_phylogeny_passes_the_thread_count(mock_run):
    qiime_wrapper.phylogeny('rep.qza', 'aln.qza', 'masked.qza', 'unrooted.qza', 'rooted.qza', n_threads=4)
    assert mock_run.call_args.args[0] == [
        'qiime', 'phylogeny', 'align-to-tree-mafft-fasttree', '--p-n-threads', '4',
        '--i-sequences', 'rep.qza', '--o-alignment', 'aln.qza', '--o-masked-alignment', 'masked.qza',
        '--o-tree', 'unrooted.qza', '--o-rooted-tree', 'rooted.qza']


def test_classify_passes_the_job_count(mock_run):
    qiime_wrapper.classify('clf.qza', 'rep.qza', 'taxo.qza', n_jobs=4)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-n-jobs') + 1] == '4'


def test_classify(mock_run):
    qiime_wrapper.classify('clf.qza', 'rep.qza', 'taxo.qza')
    cmd = mock_run.call_args.args[0]
    assert cmd == ['qiime', 'feature-classifier', 'classify-sklearn',
                    '--p-n-jobs', '0', '--i-classifier', 'clf.qza',
                    '--i-reads', 'rep.qza', '--o-classification', 'taxo.qza']


def test_classify_turns_off_numpy_huge_pages(mock_run, mocker, monkeypatch):
    """Regression test: with numpy asking for huge pages, classification
    stalled on fragmented memory until systemd-oomd killed the run -- and
    the terminal it was started from -- with memory to spare."""
    monkeypatch.delenv('NUMPY_MADVISE_HUGEPAGE', raising=False)
    monkeypatch.setenv('SOME_OTHER_VARIABLE', 'kept')
    noted = mocker.patch('qiime2_its.qiime_wrapper.steplog.command')
    qiime_wrapper.classify('clf.qza', 'rep.qza', 'taxo.qza')
    env = mock_run.call_args.kwargs['env']
    assert env['NUMPY_MADVISE_HUGEPAGE'] == '0'
    assert env['SOME_OTHER_VARIABLE'] == 'kept'
    assert mock_run.call_args.kwargs['check'] is True
    noted.assert_called_once_with(mock_run.call_args.args[0], env={'NUMPY_MADVISE_HUGEPAGE': '0'})


def test_classify_leaves_an_exported_huge_page_setting_alone(mock_run, mocker, monkeypatch):
    monkeypatch.setenv('NUMPY_MADVISE_HUGEPAGE', '1')
    noted = mocker.patch('qiime2_its.qiime_wrapper.steplog.command')
    qiime_wrapper.classify('clf.qza', 'rep.qza', 'taxo.qza')
    assert mock_run.call_args.kwargs['env']['NUMPY_MADVISE_HUGEPAGE'] == '1'
    assert noted.call_args.kwargs['env'] == {'NUMPY_MADVISE_HUGEPAGE': '1'}


def test_alpha_group_significance(mock_run):
    qiime_wrapper.alpha_group_significance('shannon.qza', 'meta.tsv', 'out.qzv')
    cmd = mock_run.call_args.args[0]
    assert cmd == ['qiime', 'diversity', 'alpha-group-significance',
                    '--i-alpha-diversity', 'shannon.qza',
                    '--m-metadata-file', 'meta.tsv',
                    '--o-visualization', 'out.qzv']


def test_beta_group_significance_default_method(mock_run):
    qiime_wrapper.beta_group_significance('bray.qza', 'meta.tsv', 'site', 'out.qzv')
    cmd = mock_run.call_args.args[0]
    assert cmd == ['qiime', 'diversity', 'beta-group-significance',
                    '--i-distance-matrix', 'bray.qza',
                    '--m-metadata-file', 'meta.tsv',
                    '--m-metadata-column', 'site',
                    '--p-method', 'permanova',
                    '--o-visualization', 'out.qzv']


def test_beta_group_significance_custom_method(mock_run):
    qiime_wrapper.beta_group_significance('bray.qza', 'meta.tsv', 'site', 'out.qzv', method='anosim')
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-method') + 1] == 'anosim'


def test_taxa_collapse(mock_run):
    qiime_wrapper.taxa_collapse('table.qza', 'taxo.qza', 6, 'collapsed.qza')
    cmd = mock_run.call_args.args[0]
    assert cmd == ['qiime', 'taxa', 'collapse',
                    '--i-table', 'table.qza', '--i-taxonomy', 'taxo.qza',
                    '--p-level', '6', '--o-collapsed-table', 'collapsed.qza']


def test_relative_frequency(mock_run):
    qiime_wrapper.relative_frequency('table.qza', 'rel.qza')
    cmd = mock_run.call_args.args[0]
    assert cmd == ['qiime', 'feature-table', 'relative-frequency',
                    '--i-table', 'table.qza', '--o-relative-frequency-table', 'rel.qza']


def test_classify_samples(mock_run):
    qiime_wrapper.classify_samples('table.qza', 'meta.tsv', 'site', 'out_dir', cv=3)
    cmd = mock_run.call_args.args[0]
    assert cmd == ['qiime', 'sample-classifier', 'classify-samples',
                    '--i-table', 'table.qza', '--m-metadata-file', 'meta.tsv',
                    '--m-metadata-column', 'site', '--p-cv', '3',
                    '--p-n-estimators', '100', '--output-dir', 'out_dir']


def test_classify_samples_custom_n_estimators(mock_run):
    qiime_wrapper.classify_samples('table.qza', 'meta.tsv', 'site', 'out_dir', cv=2, n_estimators=50)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-n-estimators') + 1] == '50'


def test_has_option_reads_the_actions_own_help(mock_run):
    mock_run.return_value.stdout = '  --p-sampling-depth INTEGER\n  --p-random-seed INTEGER Seed for ...\n'
    action = ['diversity', 'core-metrics-phylogenetic']
    assert qiime_wrapper.has_option(action, '--p-random-seed') is True
    assert qiime_wrapper.has_option(action, '--p-random-state') is False
    assert mock_run.call_args.args[0] == ['qiime', 'diversity', 'core-metrics-phylogenetic', '--help']


def test_qiime_info(mock_run):
    mock_run.return_value.stdout = 'System versions\nPython version: 3.12.13\n'
    result = qiime_wrapper.qiime_info()
    mock_run.assert_called_once_with(['qiime', 'info'], check=True, capture_output=True, text=True)
    assert result == 'System versions\nPython version: 3.12.13\n'


def test_core_diversity_passes_the_seed(mock_run):
    """Without it, QIIME2 rarefies differently on every run, and every
    diversity metric with it."""
    qiime_wrapper.core_diversity(4, 'metadata.tsv', 'rooted.qza', 'table.qza', 'out', random_seed=42)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-random-seed') + 1] == '42'


def test_core_diversity_seed_zero_is_a_seed(mock_run):
    qiime_wrapper.core_diversity(4, 'metadata.tsv', 'rooted.qza', 'table.qza', 'out', random_seed=0)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-random-seed') + 1] == '0'


def test_classify_samples_seed_zero_is_a_seed(mock_run):
    qiime_wrapper.classify_samples('table.qza', 'meta.tsv', 'site', 'out_dir', cv=3, random_state=0)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-random-state') + 1] == '0'


def test_every_command_is_noted_in_the_step_log(mock_run, mocker):
    """The `$ command` line is what tells whoever reads a step's log
    which command the error under it belongs to."""
    noted = mocker.patch('qiime2_its.qiime_wrapper.steplog.command')
    qiime_wrapper.export('table.qza', 'out')
    noted.assert_called_once_with(mock_run.call_args.args[0])
    assert noted.call_args.args[0][:3] == ['qiime', 'tools', 'export']


def test_classify_samples_passes_the_seed(mock_run):
    qiime_wrapper.classify_samples('table.qza', 'meta.tsv', 'site', 'out_dir', cv=3, random_state=42)
    cmd = mock_run.call_args.args[0]
    assert cmd[cmd.index('--p-random-state') + 1] == '42'
