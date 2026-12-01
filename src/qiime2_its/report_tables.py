"""The numbers behind the report, as plain TSV files in
<output>/report_tables/ -- written by the pipeline from the exported contents
of QIIME2's artifacts, read back by report.py.

Between the two so that the report never has to look inside a QIIME2
visualization (see stats.py for why, and for the tests themselves), so that
the one random test here (PERMANOVA's permutations) is drawn once per run
rather than again on every rebuild of the PDF, and because a table of every
test's result is worth having without opening a PDF.

File layouts written here are read only here: report.py goes through the
read_*() functions.
"""
import csv
import math
from pathlib import Path

import pandas as pd

from qiime2_its import fastq_utils, metadata_utils, report_data, stats

FOLDER = 'report_tables'
# Named as core-metrics-phylogenetic names its <metric>_vector.qza /
# <metric>_distance_matrix.qza outputs.
ALPHA_METRICS = ('faith_pd', 'observed_features', 'shannon', 'evenness')
BETA_METRICS = ('bray_curtis', 'unweighted_unifrac')
PERMUTATIONS = 999  # qiime diversity beta-group-significance's default

ALPHA_DIVERSITY = 'alpha_diversity.tsv'
ALPHA_GROUP_SIGNIFICANCE = 'alpha_group_significance.tsv'
BETA_GROUP_SIGNIFICANCE = 'beta_group_significance.tsv'
RAREFACTION = 'rarefaction_observed_features.tsv'
CLASSIFIER_ACCURACY = 'sample_classifier_accuracy.tsv'
READ_COUNTS = 'read_counts.tsv'

# The stages READ_COUNTS can have a column for, in pipeline order. What
# DADA2 then makes of the reads is in its own table (dada2_stats/).
READ_STAGES = ('input', 'its_extracted', 'size_filtered')


def _write(path, header, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(path.name + '.tmp')
    # UTF-8 whatever the locale, as QIIME2 writes the files these sample ids
    # and column names come from.
    with open(tmp_path, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)
    tmp_path.replace(path)


def _read(path):
    """Rows of one of this module's tables as dicts of strings; [] if the
    step that writes it didn't run (--skip-advanced-stats, or an output
    folder older than these tables)."""
    try:
        with open(path, newline='', encoding='utf-8') as fh:
            return list(csv.DictReader(fh, delimiter='\t'))
    except FileNotFoundError:
        return []


def _number(value):
    """A float as written by _cell(): '' is a value that doesn't exist."""
    return float(value) if value not in (None, '') else None


def _cell(value):
    """repr() keeps every digit of a float; '' for None/NaN."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ''
    return repr(float(value)) if isinstance(value, float) else value


def alpha_groups(values, metadata_table, column):
    """One alpha metric's values split by the groups of a metadata column:
    ({group: [value, ...]}, n_undefined).

    `values`: {sample_id: value or None}. Samples with no value for
    `column` belong to no group. A sample whose metric is undefined
    (Pielou's evenness is H / ln(S): 0/0 with a single feature) is counted
    in n_undefined instead of being given a value -- its group stays, empty
    if need be.
    """
    groups = {}
    n_undefined = 0
    for sample_id, value in values.items():
        group = metadata_table.get(sample_id, {}).get(column, '')
        if group == '':
            continue
        groups.setdefault(group, [])
        if value is None:
            n_undefined += 1
        else:
            groups[group].append(value)
    return groups, n_undefined


# --- alpha diversity ---

def write_alpha_tables(output_folder, metadata_file):
    """ALPHA_DIVERSITY (every sample's value for every metric) and
    ALPHA_GROUP_SIGNIFICANCE (a Kruskal-Wallis test per metric and
    metadata column), from the exported <metric>_vector.qza artifacts.

    Tested: the categorical columns `qiime diversity
    alpha-group-significance` itself would test -- more than one value
    among the samples that have an alpha diversity at all (those at or
    above the sampling depth), and not a different value for each.
    """
    output_folder = Path(output_folder)
    by_metric = {}
    for metric in ALPHA_METRICS:
        tsv_path = output_folder / 'core-metrics-results' / f'{metric}_vector_export' / 'alpha-diversity.tsv'
        if tsv_path.exists():
            by_metric[metric] = report_data.parse_alpha_vector(tsv_path)
    sample_ids = sorted({sample_id for values in by_metric.values() for sample_id in values})
    _write(output_folder / FOLDER / ALPHA_DIVERSITY, ['sample-id', *by_metric],
           [[sample_id, *(_cell(values.get(sample_id)) for values in by_metric.values())]
            for sample_id in sample_ids])

    metadata_table = metadata_utils.read_metadata_table(metadata_file)
    rows = []
    for metric, values in by_metric.items():
        for column in metadata_utils.alpha_group_significance_columns(metadata_file, list(values)):
            groups, n_undefined = alpha_groups(values, metadata_table, column)
            result = stats.kruskal_wallis(groups)
            if result is None:
                continue
            # Groups and samples as tested: those with a defined value.
            rows.append([metric, column, _cell(result[0]), _cell(result[1]),
                         sum(1 for group in groups.values() if group),
                         sum(len(group) for group in groups.values()), n_undefined])
    _write(output_folder / FOLDER / ALPHA_GROUP_SIGNIFICANCE,
           ['metric', 'column', 'H', 'p_value', 'groups', 'samples', 'undefined_values'], rows)


def read_alpha_diversity(output_folder):
    """{metric: {sample_id: value or None}}."""
    by_metric = {}
    for row in _read(Path(output_folder) / FOLDER / ALPHA_DIVERSITY):
        sample_id = row.pop('sample-id')
        for metric, value in row.items():
            by_metric.setdefault(metric, {})[sample_id] = _number(value)
    return by_metric


def read_alpha_group_significance(output_folder):
    """[{'metric', 'column', 'h_statistic', 'p_value'}, ...]; the statistics
    are None where the test had no answer (every value identical)."""
    return [{'metric': row['metric'], 'column': row['column'],
             'h_statistic': _number(row['H']), 'p_value': _number(row['p_value'])}
            for row in _read(Path(output_folder) / FOLDER / ALPHA_GROUP_SIGNIFICANCE)]


# --- beta diversity ---

def write_beta_table(output_folder, metadata_file, columns, seed):
    """BETA_GROUP_SIGNIFICANCE: a PERMANOVA per metadata column in `columns`
    and distance metric, from the exported distance matrices. A column the
    test is undefined for among the samples the matrix holds (see
    stats.permanova()) gets no row."""
    output_folder = Path(output_folder)
    metadata_table = metadata_utils.read_metadata_table(metadata_file)
    rows = []
    for metric in BETA_METRICS:
        tsv_path = output_folder / 'core-metrics-results' / f'{metric}_distance_export' / 'distance-matrix.tsv'
        if not tsv_path.exists():
            continue
        distances = report_data.parse_distance_matrix(tsv_path)
        for column in columns:
            grouping = {sample_id: row[column] for sample_id, row in metadata_table.items()
                        if row.get(column, '') != ''}
            result = stats.permanova(distances, grouping, permutations=PERMUTATIONS, seed=seed)
            if result is None:
                continue
            rows.append([column, metric, 'PERMANOVA', 'pseudo-F', _cell(result['test_statistic']),
                         _cell(result['p_value']), result['sample_size'], result['number_of_groups'],
                         result['permutations']])
    # By column, then metric: the order the report lists them in.
    rows.sort(key=lambda row: (columns.index(row[0]), BETA_METRICS.index(row[1])))
    _write(output_folder / FOLDER / BETA_GROUP_SIGNIFICANCE,
           ['column', 'metric', 'method', 'test_statistic_name', 'test_statistic', 'p_value', 'sample_size',
            'number_of_groups', 'permutations'], rows)


def read_beta_group_significance(output_folder):
    """[{'column', 'metric', 'test_statistic_name', 'test_statistic',
    'p_value'}, ...]."""
    return [{'column': row['column'], 'metric': row['metric'],
             'test_statistic_name': row['test_statistic_name'],
             'test_statistic': _number(row['test_statistic']), 'p_value': _number(row['p_value'])}
            for row in _read(Path(output_folder) / FOLDER / BETA_GROUP_SIGNIFICANCE)]


# --- reads per step ---

def write_read_counts(output_folder, stages, workers=1):
    """READ_COUNTS: how many reads (read pairs, for paired-end data) every
    sample has in the fastq files of each stage before the import into
    QIIME2. `stages` is [(name, {sample: [R1, (R2)]}), ...] in pipeline
    order, names from READ_STAGES; a sample a stage has no file for gets an
    empty cell."""
    counts = [(name, fastq_utils.count_reads_parallel(sample_dict, workers)) for name, sample_dict in stages]
    samples = sorted({sample for _name, by_sample in counts for sample in by_sample})
    rows = [[sample] + [by_sample.get(sample, '') for _name, by_sample in counts] for sample in samples]
    _write(Path(output_folder) / FOLDER / READ_COUNTS, ['sample-id'] + [name for name, _ in counts], rows)


def read_read_counts(output_folder):
    """(stages, {sample_id: {stage: reads}}): the stages the run had, in
    pipeline order, and every sample's reads after each (absent where the
    stage left no file for the sample). ([], {}) for an output folder
    without the table: one written by a qiime2-its that didn't count."""
    rows = _read(Path(output_folder) / FOLDER / READ_COUNTS)
    stages = [stage for stage in READ_STAGES if rows and stage in rows[0]]
    return stages, {row['sample-id']: {stage: int(row[stage]) for stage in stages if row[stage] != ''}
                    for row in rows}


# --- rarefaction ---

def write_rarefaction_table(output_folder, max_depth):
    """RAREFACTION: every sample's expected number of observed features at
    the depths `qiime diversity alpha-rarefaction` plots up to `max_depth`,
    from the exported feature table."""
    output_folder = Path(output_folder)
    table = report_data.parse_biom_taxonomy_tsv(output_folder / 'biom_table' / 'table-with-taxonomy.biom.tsv')
    depths = stats.rarefaction_depths(max_depth)
    rows = []
    for sample_id in (column for column in table.columns if column != 'taxonomy'):
        counts = pd.to_numeric(table[sample_id], errors='coerce').fillna(0).to_numpy()
        rows.extend([sample_id, depth, _cell(expected)]
                    for depth, expected in stats.expected_observed_features(counts, depths))
    _write(output_folder / FOLDER / RAREFACTION, ['sample-id', 'depth', 'observed_features'], rows)


def read_rarefaction(output_folder):
    """{sample_id: [(depth, expected observed features), ...]}, by depth."""
    curves = {}
    for row in _read(Path(output_folder) / FOLDER / RAREFACTION):
        curves.setdefault(row['sample-id'], []).append((int(row['depth']), float(row['observed_features'])))
    return {sample_id: sorted(points) for sample_id, points in curves.items()}


# --- sample classifiers ---

def write_classifier_table(output_folder):
    """CLASSIFIER_ACCURACY: the accuracy of every sample classifier that was
    trained (one sample-classifier-<column>/ folder each), from its exported
    predictions and true test-sample classes."""
    output_folder = Path(output_folder)
    rows = []
    for classifier_dir in sorted(output_folder.glob('sample-classifier-*')):
        predictions_tsv = classifier_dir / 'predictions_export' / 'predictions.tsv'
        truth_tsv = classifier_dir / 'test_targets_export' / 'true_targets.tsv'
        if not (predictions_tsv.exists() and truth_tsv.exists()):
            continue
        # The folder is named after the column made safe for a file name;
        # the true-classes file is headed by the column's real name.
        column, truth = report_data.parse_sample_classes(truth_tsv)
        _, predictions = report_data.parse_sample_classes(predictions_tsv)
        accuracy = stats.classifier_accuracy(predictions, truth)
        if accuracy is None:
            continue
        rows.append([column, _cell(accuracy['overall_accuracy']), _cell(accuracy['baseline_accuracy']),
                     _cell(accuracy['accuracy_ratio']), accuracy['test_samples']])
    _write(output_folder / FOLDER / CLASSIFIER_ACCURACY,
           ['column', 'overall_accuracy', 'baseline_accuracy', 'accuracy_ratio', 'test_samples'], rows)


def read_classifier_accuracy(output_folder):
    """[{'column', 'overall_accuracy', 'baseline_accuracy',
    'accuracy_ratio'}, ...]."""
    return [{'column': row['column'], **{key: _number(row[key]) for key in
                                         ('overall_accuracy', 'baseline_accuracy', 'accuracy_ratio')}}
            for row in _read(Path(output_folder) / FOLDER / CLASSIFIER_ACCURACY)]
