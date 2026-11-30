"""Pure data-extraction helpers for the PDF summary report.

Each function parses one already-on-disk pipeline output -- a plain-text
export of a QIIME2 artifact or this pipeline's own run_metadata.json, never
a visualization (.qzv), whose internal layout is no stable interface -- into
plain Python/pandas structures. None of them touch matplotlib, fpdf2, or subprocess, so they're
fully unit-testable with small fixture files -- report.py is the thin layer
that turns this data into pages.
"""
import csv
import json
import math

import pandas as pd


def parse_sample_frequencies(sample_frequencies_tsv_path):
    """Parse the plain-text export of `sample-frequencies.qza` (produced by
    `qiime feature-table summarize`) into {sample_id: total_reads}.

    Needed because a near-empty input sample can survive DADA2 as a
    zero-read row in the final feature table (retain-all-samples defaults to
    True) -- QIIME2's own beta-group-significance/sample-classifier actions
    then treat that as a group of size zero for that sample's class, which
    can silently turn a nominally-eligible metadata column into an
    ineligible one. Callers should exclude zero-frequency samples before
    computing group eligibility.

    QIIME2 writes this file with thousands separators once a sample's
    frequency reaches four digits (e.g. "110,406.0", confirmed against a
    real 53-sample production run whose samples had ~100k+ reads each --
    every fixture used before that had frequencies too small to trigger it).
    """
    frequencies = {}
    with open(sample_frequencies_tsv_path) as f:
        f.readline()  # header
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if not fields or fields[0] in ('', '#q2:types'):
                continue
            frequencies[fields[0]] = float(fields[1].replace(',', ''))
    return frequencies


def parse_dada2_stats(stats_tsv_path):
    """DADA2 denoising-stats.tsv export as a DataFrame indexed by sample-id,
    numeric columns coerced to numbers."""
    df = pd.read_csv(stats_tsv_path, sep='\t', dtype={'sample-id': str})
    df = df[df['sample-id'] != '#q2:types']
    df = df.set_index('sample-id')
    for col in df.columns:
        df[col] = pd.to_numeric(df[col], errors='coerce')
    return df


def parse_ordination(ordination_txt_path):
    """Parse a skbio OrdinationResults text file (as exported from a QIIME2
    PCoAResults artifact). Returns (sample_coords, proportion_explained):
    sample_coords is {sample_id: (pc1, pc2)}, proportion_explained is
    (pc1_fraction, pc2_fraction).
    """
    with open(ordination_txt_path) as f:
        lines = [line.rstrip('\n') for line in f]

    proportion_explained = (0.0, 0.0)
    sample_coords = {}

    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith('Proportion explained'):
            values = [float(v) for v in lines[i + 1].split('\t') if v]
            proportion_explained = (values[0], values[1] if len(values) > 1 else 0.0)
            i += 2
        elif line.startswith('Site\t'):
            n_samples = int(line.split('\t')[1])
            for row in lines[i + 1:i + 1 + n_samples]:
                fields = row.split('\t')
                coords = [float(v) for v in fields[1:]]
                sample_coords[fields[0]] = (coords[0], coords[1] if len(coords) > 1 else 0.0)
            i += 1 + n_samples
        else:
            i += 1
    return sample_coords, proportion_explained


def _read_tsv_rows(tsv_path):
    """(header, rows) of a QIIME2 artifact's TSV export, without the
    `#q2:types` directive row the metadata-style ones carry. Everything
    stays text: sample ids such as "001" must not become numbers."""
    with open(tsv_path, newline='', encoding='utf-8') as fh:
        rows = [row for row in csv.reader(fh, delimiter='\t') if row]
    return rows[0], [row for row in rows[1:] if not row[0].startswith('#q2:')]


def parse_alpha_vector(alpha_diversity_tsv_path):
    """Exported SampleData[AlphaDiversity] artifact (core-metrics'
    <metric>_vector.qza -> alpha-diversity.tsv) as {sample_id: value}.

    A value that isn't a number is None: Pielou's evenness is H / ln(S),
    which is 0/0 for a sample left with a single feature, and comes out of
    QIIME2 as an empty or "nan" cell.
    """
    _header, rows = _read_tsv_rows(alpha_diversity_tsv_path)
    values = {}
    for row in rows:
        try:
            value = float(row[1])
        except (IndexError, ValueError):
            value = None
        values[row[0]] = None if value is None or math.isnan(value) else value
    return values


def parse_sample_classes(tsv_path):
    """A two-column sample -> class export, as text: the predictions.tsv
    and true_targets.tsv of `qiime sample-classifier classify-samples`'s
    predictions.qza / test_targets.qza. Returns (name of the class column,
    {sample_id: class})."""
    header, rows = _read_tsv_rows(tsv_path)
    return header[1], {row[0]: row[1] for row in rows if len(row) > 1}


def parse_biom_taxonomy_tsv(biom_tsv_path):
    """table-with-taxonomy.biom.tsv export as a DataFrame indexed by feature
    id, with one column per sample plus a 'taxonomy' column."""
    df = pd.read_csv(biom_tsv_path, sep='\t', skiprows=1)
    return df.rename(columns={df.columns[0]: 'feature_id'}).set_index('feature_id')


def _genus_from_taxonomy(taxonomy):
    for field in taxonomy.split(';'):
        field = field.strip()
        if field.startswith('g__') and field != 'g__' and 'unidentified' not in field:
            return field[3:]
    return 'Unclassified'


def build_genus_abundance_table(biom_tsv_path, top_n=10):
    """Collapse table-with-taxonomy.biom.tsv to genus-level relative
    abundance. Returns a DataFrame: rows = genus (top `top_n`, plus 'Other'
    if anything was dropped), columns = samples, values = that sample's
    fraction of reads belonging to that genus.
    """
    df = parse_biom_taxonomy_tsv(biom_tsv_path)
    sample_cols = [c for c in df.columns if c != 'taxonomy']

    df = df.copy()
    df['genus'] = df['taxonomy'].fillna('').map(_genus_from_taxonomy)
    genus_table = df.groupby('genus')[sample_cols].sum()

    totals = genus_table.sum(axis=0)
    relative = genus_table.div(totals.replace(0, 1), axis=1)

    top_genera = relative.sum(axis=1).sort_values(ascending=False).head(top_n).index
    other = relative.drop(index=top_genera).sum(axis=0)
    result = relative.loc[top_genera]
    if other.sum() > 0:
        result.loc['Other'] = other
    return result


def parse_fasta_sequence_lengths(fasta_path):
    """Per-record sequence lengths from a plain-text FASTA export (e.g.
    `qiime tools export`'s dna-sequences.fasta for rep-seqs.qza). Returns a
    list of ints, one per record; each record's sequence may itself be
    wrapped across several lines, so lines are accumulated between '>'
    headers rather than assumed to be one sequence per line."""
    lengths = []
    length = 0
    seen_header = False
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if seen_header:
                    lengths.append(length)
                seen_header = True
                length = 0
            else:
                length += len(line)
    if seen_header:
        lengths.append(length)
    return lengths


def parse_taxonomy_confidence(taxonomy_tsv_path):
    """Per-feature classifier confidence scores from the exported, biom-
    header-rewritten taxonomy.tsv (biom_utils.rewrite_taxonomy_header's
    '#OTUID\\ttaxonomy\\tconfidence'). Returns a list of floats."""
    df = pd.read_csv(taxonomy_tsv_path, sep='\t')
    confidence_col = next(c for c in df.columns if c.strip().lower() == 'confidence')
    return pd.to_numeric(df[confidence_col], errors='coerce').dropna().tolist()


def parse_distance_matrix(distance_matrix_tsv_path):
    """Square distance matrix export (e.g. bray_curtis_distance_matrix.qza,
    via `qiime tools export`) as a DataFrame indexed and columned by sample
    id, in the same order as the file's own row/column order.

    Read as text first: left to infer types, pandas turns numeric-looking
    sample ids in the index ("001", "12") into ints (1, 12), which then no
    longer match the metadata's string ids -- every sample silently loses
    its group in the dendrogram."""
    df = pd.read_csv(distance_matrix_tsv_path, sep='\t', dtype=str, keep_default_na=False)
    return df.set_index(df.columns[0]).rename_axis(None).astype(float)


def parse_run_metadata(run_metadata_json_path):
    """Parse run_metadata.json (written by cli/pipeline.py via
    provenance.write_run_metadata()) into a plain dict, or None if it
    doesn't exist -- e.g. an output folder from before this existed -- or
    can't be parsed as JSON -- e.g. a leftover truncated file from an older
    run that predates write_run_metadata()'s atomic write, or a process
    killed while the file itself was being read. Either way this is one of
    several optional QA/provenance pages; build_report() degrades to
    skipping them rather than the whole report crashing over one missing or
    unreadable file."""
    try:
        with open(run_metadata_json_path) as fh:
            return json.load(fh)
    except (FileNotFoundError, json.JSONDecodeError):
        return None
