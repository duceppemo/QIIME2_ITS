"""report_tables.py end to end on small exports shaped like QIIME2's: what
the pipeline writes into report_tables/, and what the report reads back."""
import math
import os
import subprocess
import sys

import pytest

from qiime2_its import report_tables


def _alpha_export(out, metric, values, header='alpha'):
    folder = out / 'core-metrics-results' / f'{metric}_vector_export'
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'alpha-diversity.tsv').write_text(
        f'\t{header}\n' + ''.join(f'{sample_id}\t{value}\n' for sample_id, value in values.items()))


def _distance_export(out, metric, ids, matrix):
    folder = out / 'core-metrics-results' / f'{metric}_distance_export'
    folder.mkdir(parents=True, exist_ok=True)
    lines = ['\t' + '\t'.join(ids)] + [f'{sample_id}\t' + '\t'.join(str(d) for d in row)
                                       for sample_id, row in zip(ids, matrix)]
    (folder / 'distance-matrix.tsv').write_text('\n'.join(lines) + '\n')


def _classifier_export(out, folder_name, column, truth, predictions):
    folder = out / folder_name
    (folder / 'predictions_export').mkdir(parents=True)
    (folder / 'test_targets_export').mkdir(parents=True)
    (folder / 'predictions_export' / 'predictions.tsv').write_text(
        'SampleID\tprediction\n' + ''.join(f'{k}\t{v}\n' for k, v in predictions.items()))
    (folder / 'test_targets_export' / 'true_targets.tsv').write_text(
        f'sample-id\t{column}\n' + ''.join(f'{k}\t{v}\n' for k, v in truth.items()))


@pytest.fixture
def metadata(tmp_path):
    path = tmp_path / 'metadata.tsv'
    path.write_text('sample-id\tsite\tHost Plant\tdepth_cm\tplot\n'
                    's1\tA\toak\t10\tp1\ns2\tA\tpine\t20\tp2\ns3\tB\toak\t30\tp3\ns4\tB\tpine\t40\tp4\n'
                    'below_depth\tB\toak\t50\tp5\n')
    return path


class TestAlphaTables:
    def test_tests_every_column_qiime2_would_and_keeps_real_names(self, tmp_path, metadata):
        out = tmp_path / 'out'
        _alpha_export(out, 'shannon', {'s1': 1.0, 's2': 2.0, 's3': 3.0, 's4': 4.0})
        report_tables.write_alpha_tables(out, metadata)

        tests = report_tables.read_alpha_group_significance(out)
        # Not depth_cm (numeric) nor plot (a different value per sample:
        # nothing to compare), and "Host Plant" under its real name.
        assert [(test['metric'], test['column']) for test in tests] == [('shannon', 'site'),
                                                                         ('shannon', 'Host Plant')]
        site = tests[0]
        # {1, 2} vs {3, 4}: rank sums 3 and 7, H = 12 / 20 * (9 / 2 + 49 / 2) - 15 = 2.4
        assert site['h_statistic'] == pytest.approx(2.4)
        assert site['p_value'] == pytest.approx(math.erfc(math.sqrt(2.4 / 2)))

    def test_only_samples_with_an_alpha_value_decide_which_columns_are_tested(self, tmp_path, metadata):
        """A sample below the sampling depth has no alpha diversity. With
        only s1 and s3 left, "site" has two values and neither is repeated
        and "Host Plant" a single one: QIIME2 would test neither, whatever
        the metadata file says about the samples that dropped out."""
        out = tmp_path / 'out'
        _alpha_export(out, 'shannon', {'s1': 1.0, 's3': 3.0})
        report_tables.write_alpha_tables(out, metadata)
        assert report_tables.read_alpha_group_significance(out) == []
        assert report_tables.read_alpha_diversity(out) == {'shannon': {'s1': 1.0, 's3': 3.0}}

    def test_values_round_trip_exactly_and_undefined_ones_stay_undefined(self, tmp_path, metadata):
        out = tmp_path / 'out'
        _alpha_export(out, 'faith_pd', {'s1': 0.1234567890123456, 's2': 2.0, 's3': 3.0, 's4': 4.0})
        _alpha_export(out, 'evenness', {'s1': 0.8, 's2': 'nan', 's3': '', 's4': 0.4})
        report_tables.write_alpha_tables(out, metadata)

        values = report_tables.read_alpha_diversity(out)
        assert list(values) == ['faith_pd', 'evenness']
        assert values['faith_pd']['s1'] == 0.1234567890123456
        assert values['evenness'] == {'s1': 0.8, 's2': None, 's3': None, 's4': 0.4}

    def test_a_test_without_an_answer_is_written_and_read_as_none(self, tmp_path, metadata):
        out = tmp_path / 'out'
        _alpha_export(out, 'observed_features', {'s1': 3, 's2': 3, 's3': 3, 's4': 3})
        report_tables.write_alpha_tables(out, metadata)
        site = report_tables.read_alpha_group_significance(out)[0]
        assert site['h_statistic'] is None and site['p_value'] is None

    def test_group_and_sample_counts_are_those_actually_tested(self, tmp_path):
        """s5 is its own group and has no evenness: neither a group nor a
        sample of the test that was run."""
        out = tmp_path / 'out'
        metadata = tmp_path / 'metadata.tsv'
        metadata.write_text('sample-id\tsite\ns1\tA\ns2\tA\ns3\tB\ns4\tB\ns5\tC\n')
        _alpha_export(out, 'evenness', {'s1': 0.1, 's2': 0.2, 's3': 0.3, 's4': 0.4, 's5': 'nan'})
        report_tables.write_alpha_tables(out, metadata)
        row, = (out / report_tables.FOLDER / report_tables.ALPHA_GROUP_SIGNIFICANCE).read_text().splitlines()[1:]
        assert row.split('\t')[4:] == ['2', '4', '1']  # groups, samples, undefined_values

    def test_sample_ids_and_columns_outside_ascii_survive_whatever_the_locale(self, tmp_path):
        """QIIME2 writes its exports in UTF-8; reading them back in the
        locale's own encoding turned "Forêt" into something no metadata
        row is called. In an interpreter of its own, started in the C
        locale with Python's UTF-8 fallbacks off: open()'s default
        encoding is fixed at start-up, and nothing set later changes it."""
        out = tmp_path / 'out'
        metadata = tmp_path / 'metadata.tsv'
        metadata.write_bytes('sample-id\tForêt\nÉchantillon1\tchêne\ns2\tchêne\ns3\tpin\ns4\tpin\n'.encode())
        folder = out / 'core-metrics-results' / 'shannon_vector_export'
        folder.mkdir(parents=True)
        (folder / 'alpha-diversity.tsv').write_bytes(
            '\tshannon\nÉchantillon1\t1.0\ns2\t2.0\ns3\t3.0\ns4\t4.0\n'.encode())
        script = ('import sys\nfrom qiime2_its import report_tables\n'
                  'out, metadata = sys.argv[1:]\n'
                  'assert open(metadata).encoding.upper() not in ("UTF-8", "UTF8"), "not a non-UTF-8 locale"\n'
                  'report_tables.write_alpha_tables(out, metadata)\n'
                  'assert "\\u00c9chantillon1" in report_tables.read_alpha_diversity(out)["shannon"]\n'
                  'assert report_tables.read_alpha_group_significance(out)[0]["column"] == "For\\u00eat"\n')
        environment = {**os.environ, 'LC_ALL': 'C', 'LANG': 'C', 'PYTHONUTF8': '0', 'PYTHONCOERCECLOCALE': '0'}
        result = subprocess.run([sys.executable, '-c', script, str(out), str(metadata)], env=environment,
                                capture_output=True, text=True, timeout=120)
        assert result.returncode == 0, result.stderr
        raw = (out / report_tables.FOLDER / report_tables.ALPHA_DIVERSITY).read_bytes()
        assert 'Échantillon1'.encode('utf-8') in raw

    def test_a_column_with_a_group_of_one_is_tested_as_qiime2_does(self, tmp_path):
        """Sites of 2, 1 and 1 samples: not "eligible" for PERMANOVA or a
        classifier (one group of two only), but alpha-group-significance
        tests any column with a repeated value and more than one."""
        out = tmp_path / 'out'
        metadata = tmp_path / 'metadata.tsv'
        metadata.write_text('sample-id\tsite\ns1\tA\ns2\tA\ns3\tB\ns4\tC\n')
        _alpha_export(out, 'shannon', {'s1': 1.0, 's2': 2.0, 's3': 3.0, 's4': 4.0})
        report_tables.write_alpha_tables(out, metadata)
        assert [test['column'] for test in report_tables.read_alpha_group_significance(out)] == ['site']

    def test_numeric_looking_sample_ids_keep_their_group(self, tmp_path):
        """"001" read back as the number 1 matches nothing in the metadata."""
        out = tmp_path / 'out'
        metadata = tmp_path / 'metadata.tsv'
        metadata.write_text('sample-id\tsite\n001\tA\n002\tA\n003\tB\n004\tB\n')
        _alpha_export(out, 'shannon', {'001': 1.0, '002': 2.0, '003': 3.0, '004': 4.0})
        report_tables.write_alpha_tables(out, metadata)
        assert list(report_tables.read_alpha_diversity(out)['shannon']) == ['001', '002', '003', '004']
        assert report_tables.read_alpha_group_significance(out)[0]['h_statistic'] == pytest.approx(2.4)


class TestAlphaGroups:
    TABLE = {'s1': {'site': 'A'}, 's2': {'site': 'A'}, 's3': {'site': 'B'}, 's4': {'site': ''}}

    def test_splits_values_by_group(self):
        groups, n_undefined = report_tables.alpha_groups({'s1': 1.0, 's2': 2.0, 's3': 3.0}, self.TABLE, 'site')
        assert groups == {'A': [1.0, 2.0], 'B': [3.0]}
        assert n_undefined == 0

    def test_a_sample_without_a_value_for_the_column_is_in_no_group(self):
        groups, _ = report_tables.alpha_groups({'s1': 1.0, 's4': 9.0, 'not_in_metadata': 9.0}, self.TABLE, 'site')
        assert groups == {'A': [1.0]}

    def test_undefined_values_are_counted_and_their_group_kept(self):
        groups, n_undefined = report_tables.alpha_groups({'s1': 1.0, 's2': None, 's3': None}, self.TABLE, 'site')
        assert groups == {'A': [1.0], 'B': []}
        assert n_undefined == 2


class TestBetaTable:
    IDS = ['s1', 's2', 's3', 's4']
    MATRIX = [[0, 1, 2, 2], [1, 0, 2, 2], [2, 2, 0, 1], [2, 2, 1, 0]]

    def test_one_permanova_per_column_and_metric_in_report_order(self, tmp_path, metadata):
        out = tmp_path / 'out'
        for metric in report_tables.BETA_METRICS:
            _distance_export(out, metric, self.IDS, self.MATRIX)
        report_tables.write_beta_table(out, metadata, ['site', 'Host Plant'], seed=42)

        tests = report_tables.read_beta_group_significance(out)
        assert [(test['column'], test['metric']) for test in tests] == [
            ('site', 'bray_curtis'), ('site', 'unweighted_unifrac'),
            ('Host Plant', 'bray_curtis'), ('Host Plant', 'unweighted_unifrac')]
        assert tests[0]['test_statistic_name'] == 'pseudo-F'
        assert tests[0]['test_statistic'] == pytest.approx(7.0)  # worked out in test_stats.py
        assert 0 < tests[0]['p_value'] <= 1

    def test_the_seed_decides_the_p_value(self, tmp_path, metadata):
        def p_values(seed, run):
            out = tmp_path / f'out{seed}_{run}'
            _distance_export(out, 'bray_curtis', self.IDS, self.MATRIX)
            report_tables.write_beta_table(out, metadata, ['site', 'Host Plant'], seed=seed)
            return [test['p_value'] for test in report_tables.read_beta_group_significance(out)]
        assert p_values(42, 'a') == p_values(42, 'b')
        # p is about 1/3 here (see test_stats.py), counted over 999 draws:
        # ten other seeds all landing on seed 42's exact count would mean
        # the seed isn't reaching the test.
        assert any(p_values(seed, 'a') != p_values(42, 'a') for seed in range(10))

    def test_a_column_the_test_is_undefined_for_gets_no_row(self, tmp_path, metadata):
        """"plot" has a different value for every sample; nothing is
        raised, as QIIME2 refusing such a column must not end a run."""
        out = tmp_path / 'out'
        _distance_export(out, 'bray_curtis', self.IDS, self.MATRIX)
        report_tables.write_beta_table(out, metadata, ['plot', 'site'], seed=42)
        assert [test['column'] for test in report_tables.read_beta_group_significance(out)] == ['site']

    def test_no_distance_matrix_is_an_empty_table_not_an_error(self, tmp_path, metadata):
        out = tmp_path / 'out'
        report_tables.write_beta_table(out, metadata, ['site'], seed=42)
        assert report_tables.read_beta_group_significance(out) == []
        assert (out / report_tables.FOLDER / report_tables.BETA_GROUP_SIGNIFICANCE).exists()


class TestRarefactionTable:
    def test_one_curve_per_sample_from_the_feature_table(self, tmp_path):
        out = tmp_path / 'out'
        (out / 'biom_table').mkdir(parents=True)
        (out / 'biom_table' / 'table-with-taxonomy.biom.tsv').write_text(
            '# Constructed from biom file\n'
            '#OTU ID\tdeep\tshallow\tempty\ttaxonomy\n'
            'f1\t50.0\t2.0\t0.0\tk__Fungi\n'
            'f2\t30.0\t1.0\t0.0\tk__Fungi\n'
            'f3\t20.0\t0.0\t0.0\tk__Fungi\n')
        report_tables.write_rarefaction_table(out, max_depth=100)

        curves = report_tables.read_rarefaction(out)
        assert set(curves) == {'deep', 'shallow'}  # no reads, no curve
        assert [depth for depth, _ in curves['deep']] == [1, 12, 23, 34, 45, 56, 67, 78, 89, 100]
        assert curves['deep'][0][1] == pytest.approx(1.0)
        assert curves['deep'][-1][1] == pytest.approx(3.0)
        assert [depth for depth, _ in curves['shallow']] == [1]  # 3 reads: the next depth is 12


class TestClassifierTable:
    def test_accuracy_per_classifier_under_the_columns_real_name(self, tmp_path):
        """The folder is named after the column made safe for a file name
        ("Host_Plant"); the report must show "Host Plant"."""
        out = tmp_path / 'out'
        _classifier_export(out, 'sample-classifier-Host_Plant', 'Host Plant',
                           truth={'s1': 'oak', 's2': 'oak', 's3': 'pine', 's4': 'oak'},
                           predictions={'s1': 'oak', 's2': 'oak', 's3': 'oak', 's4': 'pine'})
        report_tables.write_classifier_table(out)
        assert report_tables.read_classifier_accuracy(out) == [
            {'column': 'Host Plant', 'overall_accuracy': 0.5, 'baseline_accuracy': 0.75,
             'accuracy_ratio': pytest.approx(2 / 3)}]

    def test_a_classifier_that_was_skipped_or_failed_has_no_row(self, tmp_path):
        out = tmp_path / 'out'
        (out / 'sample-classifier-site').mkdir(parents=True)  # QIIME2 died before writing anything
        report_tables.write_classifier_table(out)
        assert report_tables.read_classifier_accuracy(out) == []


class TestReadCounts:
    def _samples(self, folder, write_fastq, counts):
        folder.mkdir(parents=True, exist_ok=True)
        samples = {}
        for sample, n in counts.items():
            path = folder / f'{sample}_bc_L001_R1_001.fastq.gz'
            write_fastq(path, [(f'@r{i}', 'ACGT', 'IIII') for i in range(n)], gz=True)
            samples[sample] = [path]
        return samples

    def test_one_column_per_stage_one_row_per_sample(self, tmp_path, write_fastq):
        out = tmp_path / 'out'
        raw = self._samples(tmp_path / 'in', write_fastq, {'b': 7, 'a': 10})
        trimmed = self._samples(tmp_path / 'its', write_fastq, {'a': 8, 'b': 0})
        report_tables.write_read_counts(out, [('input', raw), ('its_extracted', trimmed)], workers=2)

        assert (out / 'report_tables' / 'read_counts.tsv').read_text() == (
            'sample-id\tinput\tits_extracted\na\t10\t8\nb\t7\t0\n')
        assert report_tables.read_read_counts(out) == (
            ['input', 'its_extracted'], {'a': {'input': 10, 'its_extracted': 8}, 'b': {'input': 7, 'its_extracted': 0}})

    def test_a_sample_a_stage_left_no_file_for(self, tmp_path, write_fastq):
        out = tmp_path / 'out'
        raw = self._samples(tmp_path / 'in', write_fastq, {'a': 3, 'b': 4})
        filtered = self._samples(tmp_path / 'size', write_fastq, {'a': 2})
        report_tables.write_read_counts(out, [('input', raw), ('size_filtered', filtered)])

        stages, counts = report_tables.read_read_counts(out)
        assert stages == ['input', 'size_filtered']
        assert counts == {'a': {'input': 3, 'size_filtered': 2}, 'b': {'input': 4}}


class TestMissingTables:
    def test_every_reader_returns_nothing_for_a_folder_without_tables(self, tmp_path):
        assert report_tables.read_alpha_diversity(tmp_path) == {}
        assert report_tables.read_alpha_group_significance(tmp_path) == []
        assert report_tables.read_beta_group_significance(tmp_path) == []
        assert report_tables.read_rarefaction(tmp_path) == {}
        assert report_tables.read_classifier_accuracy(tmp_path) == []
        assert report_tables.read_read_counts(tmp_path) == ([], {})
