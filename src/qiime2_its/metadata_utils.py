"""Parsing of QIIME2 metadata TSV files: column type detection and grouping
eligibility.

Pure Python, no QIIME2 dependency -- lets the pipeline decide which metadata
columns to run group-significance tests and sample-classifier against without
needing the qiime2 Python API (which would tie this module to running inside
an activated QIIME2 environment just to be imported).
"""
import csv
import re
from collections import Counter, defaultdict

# Legacy ID-column headers QIIME2 accepts that start with "#" -- every other
# "#"-prefixed line is a comment (or a "#q2:" directive).
_HASH_ID_HEADERS = {'#SampleID', '#Sample ID', '#OTUID', '#OTU ID'}

# The headers QIIME2 takes for an ID column in any case: no other column
# may be named so.
_ID_HEADERS_ANY_CASE = {'id', 'sampleid', 'sample id', 'sample-id', 'featureid', 'feature id', 'feature-id'}

# Terms a "#q2:missing" directive row declares as missing values for a
# column, per QIIME2's missing-value schemes ("blank", the default, and
# "no-missing" add nothing beyond the empty cell).
_MISSING_SCHEME_TERMS = {
    'INSDC:missing': {'not applicable', 'missing', 'not collected', 'not provided', 'restricted access'},
}


def safe_filename_component(text):
    """Replace characters outside [A-Za-z0-9._-] with '_' for safe use as a
    filesystem path component. QIIME2 doesn't restrict metadata column names
    from containing '/' (or other characters with filesystem meaning), and
    the pipeline builds output paths directly from the column name -- a
    column like "site/plot" would otherwise be interpreted as a
    subdirectory, and QIIME2's own writers don't create missing parent
    directories for a single-artifact output, so it fails outright (a
    crash, not silently writing outside the output folder, but a fragile
    invariant to depend on regardless)."""
    return re.sub(r'[^A-Za-z0-9._-]', '_', text)


# What QIIME2 itself takes for a number when it infers a column's type
# (its metadata reader's own pattern). Narrower than float(): "nan", "inf"
# and "1_000" are text to QIIME2, and a column holding one of them is
# categorical -- tested, plotted and classified as such.
_NUMBER_RE = re.compile(r'^[-+]?(?:\d*\.\d+|\d+\.?)(?:[Ee][+-]?\d+)?$')


def _is_numeric(value):
    if value == '':
        return True  # a missing value doesn't disqualify numeric inference
    return _NUMBER_RE.match(value) is not None


def read_metadata_rows(path):
    """Return (header, types_row, data_rows) for a QIIME2 metadata TSV.

    `header` is the full header row (including the sample-id column).
    `types_row` is the `#q2:types` directive's per-column values, or None if
    the file doesn't have one. `data_rows` is every remaining row, each a
    list of fields (sample-id first).
    """
    # Same rules as QIIME2's own metadata reader: excel-tab CSV dialect
    # (quoted cells), leading/trailing whitespace stripped from every cell,
    # empty rows ignored, and "#"-prefixed rows are comments wherever they
    # appear -- except the legacy "#SampleID"-style ID headers and "#q2:"
    # directives. Comment rows used to be read as samples here.
    header = None
    types_row = None
    missing_row = None
    data_rows = []
    # utf-8-sig: a BOM (Excel's "UTF-8" export) in front of a leading
    # comment row hid its "#", so the comment became the header and every
    # real column silently disappeared.
    with open(path, newline='', encoding='utf-8-sig') as f:
        for fields in csv.reader(f, dialect='excel-tab'):
            fields = [field.strip() for field in fields]
            if not any(fields):
                continue
            first = fields[0]
            if header is None:
                if first.startswith('#') and first not in _HASH_ID_HEADERS:
                    continue
                header = fields
            elif first == '#q2:types':
                types_row = fields[1:]
            elif first == '#q2:missing':
                missing_row = fields[1:]
            elif first.startswith('#'):
                continue
            else:
                data_rows.append(fields)
    if header is None:
        raise ValueError(f'{path} has no header row.')

    # QIIME2 rejects both of these too -- but only once the pipeline first
    # hands it the file, after DADA2. Silently keeping the last duplicate
    # here would let checks() wave the file through.
    for label, values in (('column names', header[1:]), ('sample ids', [row[0] for row in data_rows])):
        duplicates = sorted(v for v, n in Counter(values).items() if n > 1)
        if duplicates:
            raise ValueError(f'{path}: duplicated {label}: {", ".join(duplicates)}')

    # Cells holding one of a column's declared missing-value terms become
    # '' here, once, so every caller sees one representation of "missing".
    if missing_row is not None:
        for i, scheme in enumerate(missing_row, start=1):
            terms = _MISSING_SCHEME_TERMS.get(scheme)
            if terms:
                for row in data_rows:
                    if i < len(row) and row[i] in terms:
                        row[i] = ''
    return header, types_row, data_rows


def _column_types(header, types_row, data_rows):
    columns = header[1:]

    # A #q2:types row may leave a column's cell blank (or stop short of the
    # last columns): QIIME2 then infers that column's type from its values,
    # as it does for every column when there is no such row.
    declared = dict(zip(columns, (t.strip().lower() for t in types_row))) if types_row is not None else {}

    result = {}
    for i, col in enumerate(columns):
        if declared.get(col):
            result[col] = 'numeric' if declared[col] == 'numeric' else 'categorical'
            continue
        values = [row[i + 1] for row in data_rows if len(row) > i + 1]
        result[col] = 'numeric' if values and all(_is_numeric(v) for v in values) else 'categorical'
    return result


def parse_metadata_columns(path):
    """Return {column_name: 'categorical'|'numeric'} for every non-id column.

    Honors an explicit `#q2:types` directive if present; otherwise infers a
    column as numeric only if every non-missing value in it parses as a
    float, matching QIIME2's own type-inference rule.
    """
    return _column_types(*read_metadata_rows(path))


def has_slash_in_categorical_values(path):
    """True if any value of any categorical column contains a '/'."""
    header, types_row, data_rows = read_metadata_rows(path)
    types = _column_types(header, types_row, data_rows)
    return any('/' in value for row in data_rows
               for column, value in zip(header[1:], row[1:]) if types[column] == 'categorical')


def _slash_replacement(texts, changed):
    """What to write instead of '/' in `changed` (some of `texts`) for no
    two of `texts` to become the same: "-", or "--" if one of them already
    is "A-1" next to an "A/1", and so on. Nor may a text become an ID
    column header ("sample/id")."""
    texts = list(texts)
    replacement = '-'
    while True:
        new = [text.replace('/', replacement) if text in changed else text for text in texts]
        if len(set(new)) == len(set(texts)) and not any(text.lower() in _ID_HEADERS_ANY_CASE for text in new):
            return replacement
        replacement += '-'


def write_without_slashes_in_column_names(path, output_path):
    """Write to `output_path` a copy of the metadata file `path` with every
    '/' in the name of a categorical column replaced; returns
    {old name: new name}. Writes nothing and returns None if no such name
    has a '/'.

    `qiime diversity alpha-rarefaction` names one file after each
    categorical column without escaping '/': a column like "site/plot" is
    taken for a path into a folder that doesn't exist, and the plot (with
    it, the run) fails. Numeric columns are not plotted there, and none of
    the pipeline's other QIIME2 actions mind a '/' in a column name.
    """
    header, types_row, data_rows = read_metadata_rows(path)
    columns = header[1:]
    types = _column_types(header, types_row, data_rows)
    changed = {column for column in columns if '/' in column and types[column] == 'categorical'}
    if not changed:
        return None
    replacement = _slash_replacement(columns, changed)
    renamed = {column: column.replace('/', replacement) for column in columns if column in changed}
    with open(output_path, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh, dialect='excel-tab')
        writer.writerow([header[0], *(renamed.get(column, column) for column in columns)])
        if types_row is not None:
            writer.writerow(['#q2:types', *types_row])
        # A #q2:missing row's terms are already '' here, QIIME2's default
        # "missing", so the row itself is not needed.
        writer.writerows(data_rows)
    return renamed


def write_column_without_slashes(path, column, output_path):
    """Write to `output_path` a metadata file holding only `column` of
    `path`, with every '/' in its values replaced; returns the replacement.
    Writes nothing and returns None if no value has a '/'.

    `qiime diversity beta-group-significance` names one boxplot file after
    each value of the column without escaping '/': a date like "5/26/2024"
    is taken for a path into folders that don't exist, and the test fails.

    The replacement is "-", or as many of them as it takes ("--", ...) for
    no two distinct values to become the same one: "A/1" and "A-1" are two
    groups, and merging them would change the test.
    """
    header, _types_row, data_rows = read_metadata_rows(path)
    index = header.index(column)
    values = {row[0]: row[index] if index < len(row) else '' for row in data_rows}
    distinct = set(values.values())
    if not any('/' in value for value in distinct):
        return None
    replacement = _slash_replacement(distinct, distinct)
    with open(output_path, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh, dialect='excel-tab')
        writer.writerow(['sample-id', column])
        # Declared, not left to be inferred: "/5" and "/6" are text, "-5"
        # and "-6" would be numbers, which the test refuses.
        writer.writerow(['#q2:types', 'categorical'])
        writer.writerows([sample_id, value.replace('/', replacement)] for sample_id, value in values.items())
    return replacement


def _table(header, data_rows):
    columns = header[1:]
    return {row[0]: dict(zip(columns, row[1:])) for row in data_rows}


def read_metadata_table(path):
    """Return {sample_id: {column: value}}."""
    header, _types_row, data_rows = read_metadata_rows(path)
    return _table(header, data_rows)


def _class_sizes(table, column, sample_ids):
    """Missing (empty) values are not a group: QIIME2 drops those samples
    from group-significance tests and sample classification. Counting ''
    as a class made a column with one real group plus two or more blanks
    look "eligible", and `qiime diversity beta-group-significance` then
    failed the whole run on it."""
    counts = defaultdict(int)
    for sample_id in sample_ids:
        value = table.get(sample_id, {}).get(column, '')
        if value != '':
            counts[value] += 1
    return dict(counts)


def class_sizes(path, column, sample_ids):
    """{value: count} for `column`, restricted to `sample_ids`."""
    return _class_sizes(read_metadata_table(path), column, sample_ids)


def _categorical_class_sizes(path, sample_ids):
    """Yield (column, {value: count}) for every categorical column, in file
    order, from a single read of `path` -- eligible_categorical_columns()
    and has_alpha_group_significance_column() previously re-read and
    re-parsed the whole file once per categorical column (via class_sizes()
    -> read_metadata_table()) on top of parse_metadata_columns()'s own read.
    """
    header, types_row, data_rows = read_metadata_rows(path)
    table = _table(header, data_rows)
    for col, col_type in _column_types(header, types_row, data_rows).items():
        if col_type == 'categorical':
            yield col, _class_sizes(table, col, sample_ids)


def final_sample_ids(sample_frequencies, fallback_sample_ids):
    """Sample ids to use for group-eligibility calculations (class_sizes,
    eligible_categorical_columns, etc.): every sample_frequencies key with a
    nonzero frequency, or every id in `fallback_sample_ids` if
    sample_frequencies is empty (its export is missing -- an older output
    folder, or a --skip-advanced-stats run).

    Deliberately keyed on sample_frequencies being empty, not on the
    filtered result being empty: a near-empty input sample can survive
    DADA2 as a zero-read row (retain-all-samples defaults to True), and
    those must be excluded from group-eligibility counts. If every sample
    happened to end up zero-read, falling back to "use every sample
    anyway" would silently un-exclude them all instead of correctly
    reporting nothing eligible.
    """
    if not sample_frequencies:
        return list(fallback_sample_ids)
    return [sid for sid, freq in sample_frequencies.items() if freq > 0]


def eligible_categorical_columns(path, sample_ids, min_per_group=2):
    """Categorical columns in which at least two values are each held by
    at least `min_per_group` of the given `sample_ids` (other values may be
    held by fewer: sites of 2, 2 and 1 samples qualify). Preserves
    metadata-file column order.
    """
    eligible = []
    for col, counts in _categorical_class_sizes(path, sample_ids):
        groups = [n for n in counts.values() if n >= min_per_group]
        if len(groups) >= 2:
            eligible.append(col)
    return eligible


def alpha_group_significance_columns(path, sample_ids):
    """The categorical columns `qiime diversity alpha-group-significance`
    tests, in metadata-file order.

    Its requirement is looser than `eligible_categorical_columns`'s two
    groups of two or more: a column just needs 2+ distinct values with at
    least one repeated (not every value unique, which reads as an ID
    column) and not every sample sharing one value.
    """
    return [col for col, counts in _categorical_class_sizes(path, sample_ids)
            if len(counts) >= 2 and any(n >= 2 for n in counts.values())]


def has_alpha_group_significance_column(path, sample_ids):
    """True if at least one categorical column is usable for
    `qiime diversity alpha-group-significance`: that action tests every
    categorical column in the metadata file in one call and fails outright
    (for the whole file, not just skipping a column) if none qualify.
    """
    return bool(alpha_group_significance_columns(path, sample_ids))
