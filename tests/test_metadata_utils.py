import pytest

from qiime2_its import metadata_utils


@pytest.fixture
def metadata_with_types(tmp_path):
    path = tmp_path / 'metadata.tsv'
    path.write_text(
        'sample-id\tsite\treplicate\tph\tcollection-date\n'
        '#q2:types\tcategorical\tcategorical\tnumeric\tcategorical\n'
        'sampleA\tsiteA\t1\t5.8\t2026-06-02\n'
        'sampleB\tsiteA\t2\t5.9\t2026-06-02\n'
        'sampleC\tsiteB\t1\t6.4\t2026-06-03\n'
    )
    return path


@pytest.fixture
def metadata_without_types(tmp_path):
    path = tmp_path / 'metadata.tsv'
    path.write_text(
        'sample-id\tcondition\televation-m\n'
        'sampleA\tA\t1340\n'
        'sampleB\tB\t980\n'
    )
    return path


class TestParseMetadataColumns:
    def test_honors_explicit_types_row(self, metadata_with_types):
        columns = metadata_utils.parse_metadata_columns(metadata_with_types)
        assert columns == {
            'site': 'categorical',
            'replicate': 'categorical',
            'ph': 'numeric',
            'collection-date': 'categorical',
        }

    def test_infers_types_when_no_types_row(self, metadata_without_types):
        columns = metadata_utils.parse_metadata_columns(metadata_without_types)
        assert columns == {'condition': 'categorical', 'elevation-m': 'numeric'}

    def test_missing_values_do_not_block_numeric_inference(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text('sample-id\televation-m\nsampleA\t1340\nsampleB\t\n')
        columns = metadata_utils.parse_metadata_columns(path)
        assert columns == {'elevation-m': 'numeric'}


class TestReadMetadataTable:
    def test_reads_rows_keyed_by_sample_id(self, metadata_with_types):
        table = metadata_utils.read_metadata_table(metadata_with_types)
        assert table['sampleA'] == {
            'site': 'siteA', 'replicate': '1', 'ph': '5.8', 'collection-date': '2026-06-02'}
        assert table['sampleC']['site'] == 'siteB'


class TestReadMetadataRows:
    def test_comment_rows_are_not_samples(self, tmp_path):
        """QIIME2 ignores "#"-prefixed rows (anywhere, including before the
        header) and empty rows; they used to be read as samples here."""
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            '# exported from the LIMS\n'
            'sample-id\tsite\n'
            '#q2:types\tcategorical\n'
            '# second batch below\n'
            '\t\n'
            'sampleA\tsiteA\n'
        )
        assert metadata_utils.read_metadata_table(path) == {'sampleA': {'site': 'siteA'}}
        assert metadata_utils.parse_metadata_columns(path) == {'site': 'categorical'}

    @pytest.mark.parametrize('id_header', ['#SampleID', '#Sample ID', '#OTUID', '#OTU ID'])
    def test_legacy_hash_id_header_is_the_header_not_a_comment(self, tmp_path, id_header):
        path = tmp_path / 'metadata.tsv'
        path.write_text(f'{id_header}\tsite\nsampleA\tsiteA\n')
        assert metadata_utils.read_metadata_table(path) == {'sampleA': {'site': 'siteA'}}

    def test_bom_before_a_leading_comment_row(self, tmp_path):
        """Regression test: a UTF-8 BOM hid the comment's "#", so the
        comment row became the header and every real column vanished."""
        path = tmp_path / 'metadata.tsv'
        path.write_bytes('\ufeff# from Excel\nsample-id\tsite\nsampleA\tsiteA\n'.encode('utf-8'))
        assert metadata_utils.read_metadata_table(path) == {'sampleA': {'site': 'siteA'}}

    def test_q2_missing_directive_terms_are_missing_values(self, tmp_path):
        """Regression test: with "#q2:missing INSDC:missing", QIIME2 reads
        "not applicable" etc. as missing. Counting them as a group made a
        one-real-group column "eligible", and beta-group-significance then
        failed on it ("All values in the grouping vector are the same")."""
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            'sample-id\tgrp\tnote\n#q2:types\tcategorical\tcategorical\n#q2:missing\tINSDC:missing\tblank\n'
            's1\ta\tnot applicable\ns2\ta\tx\ns3\tnot applicable\tx\ns4\tnot collected\tnot applicable\n')
        ids = ['s1', 's2', 's3', 's4']
        assert metadata_utils.class_sizes(path, 'grp', ids) == {'a': 2}
        assert 'grp' not in metadata_utils.eligible_categorical_columns(path, ids)
        # the "blank" scheme column keeps the same words as ordinary values
        assert metadata_utils.class_sizes(path, 'note', ids) == {'not applicable': 2, 'x': 2}

    @pytest.mark.parametrize('content, what', [
        ('sample-id\tsite\tsite\ns1\tA\tB\n', 'column names: site'),
        ('sample-id\tsite\ns1\tA\ns1\tB\n', 'sample ids: s1'),
    ])
    def test_duplicates_qiime2_would_reject_are_rejected_here_too(self, tmp_path, content, what):
        """QIIME2 refuses both, but only after DADA2; silently keeping the
        last one here let the up-front checks wave the file through."""
        path = tmp_path / 'metadata.tsv'
        path.write_text(content)
        with pytest.raises(ValueError, match=f'duplicated {what}'):
            metadata_utils.read_metadata_table(path)

    def test_cells_are_stripped_and_quotes_honored(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text('sample-id\tsite\nsampleA \t"site A"\n')
        assert metadata_utils.read_metadata_table(path) == {'sampleA': {'site': 'site A'}}

    def test_raises_clearly_without_a_header(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text('# only a comment\n')
        with pytest.raises(ValueError, match='no header'):
            metadata_utils.read_metadata_table(path)


class TestClassSizes:
    def test_missing_values_are_not_a_group(self, tmp_path):
        """Regression test: '' used to count as a class, so one real group
        plus two blanks read as two groups of >=2 -- "eligible" -- and
        beta-group-significance then failed the whole run on that column."""
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            'sample-id\tsite\n#q2:types\tcategorical\n'
            'sampleA\tsiteA\nsampleB\tsiteA\nsampleC\t\nsampleD\t\n'
        )
        ids = ['sampleA', 'sampleB', 'sampleC', 'sampleD']
        assert metadata_utils.class_sizes(path, 'site', ids) == {'siteA': 2}
        assert metadata_utils.eligible_categorical_columns(path, ids) == []
        assert metadata_utils.has_alpha_group_significance_column(path, ids) is False

    def test_counts_values_for_given_samples(self, metadata_with_types):
        counts = metadata_utils.class_sizes(metadata_with_types, 'site',
                                             ['sampleA', 'sampleB', 'sampleC'])
        assert counts == {'siteA': 2, 'siteB': 1}

    def test_ignores_sample_ids_not_in_metadata(self, metadata_with_types):
        counts = metadata_utils.class_sizes(metadata_with_types, 'site', ['sampleA', 'unknown'])
        assert counts == {'siteA': 1}


class TestAlphaGroupSignificanceColumns:
    """The columns `qiime diversity alpha-group-significance` tests:
    categorical, more than one value, and not a different value for every
    sample -- among the samples given, and whatever their group sizes."""

    @pytest.fixture
    def path(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text('sample-id\tsite\tplot\tcountry\tdepth_cm\tHost Plant\n'
                        's1\tA\tp1\tCA\t10\toak\ns2\tA\tp2\tCA\t20\t\ns3\tB\tp3\tCA\t30\toak\n')
        return path

    def test_in_file_order_with_their_real_names(self, path):
        # plot: all different. country: a single value. depth_cm: numeric.
        # Host Plant: a single value once its missing one is set aside.
        assert metadata_utils.alpha_group_significance_columns(path, ['s1', 's2', 's3']) == ['site']

    def test_a_group_of_one_is_enough(self, path):
        """Looser than eligible_categorical_columns(), which wants two
        samples in at least two groups: "site" is A, A, B."""
        assert metadata_utils.alpha_group_significance_columns(path, ['s1', 's2', 's3']) == ['site']
        assert metadata_utils.eligible_categorical_columns(path, ['s1', 's2', 's3']) == []

    @pytest.mark.parametrize('value', ['NaN', 'nan', 'inf', '-Infinity', '1_000', '0x7E4'])
    def test_a_column_is_only_numeric_if_qiime2_would_read_every_value_as_a_number(self, tmp_path, value):
        """Regression test: float() takes all of these, QIIME2 none. A
        "year" column of 2019, 2020, 2020 and one "NaN" is categorical to
        QIIME2 -- and was dropped here as numeric, without a word."""
        path = tmp_path / 'metadata.tsv'
        path.write_text(f'sample-id\tyear\ns1\t2019\ns2\t2020\ns3\t2020\ns4\t{value}\n')
        assert metadata_utils.parse_metadata_columns(path) == {'year': 'categorical'}
        assert metadata_utils.alpha_group_significance_columns(path, ['s1', 's2', 's3', 's4']) == ['year']

    def test_a_blank_cell_in_the_types_row_leaves_that_column_to_be_inferred(self, tmp_path):
        """Regression test: any cell of a #q2:types row that wasn't
        "numeric" was read as "categorical", a blank one included. QIIME2
        infers such a column from its values -- so a numeric "depth" was
        tested and plotted here as groups, where QIIME2 refuses it."""
        path = tmp_path / 'metadata.tsv'
        path.write_text('sample-id\tdepth\tsite\tyear\n#q2:types\t\tcategorical\n'
                        's1\t10\tA\t2020\ns2\t10\tA\t2021\ns3\t20\tB\t2020\ns4\t20\tB\t2021\n')
        assert metadata_utils.parse_metadata_columns(path) == {
            'depth': 'numeric', 'site': 'categorical', 'year': 'numeric'}  # year: the row stops short of it
        assert metadata_utils.eligible_categorical_columns(path, ['s1', 's2', 's3', 's4']) == ['site']

    def test_a_declared_type_still_wins_over_what_the_values_look_like(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text('sample-id\tplot\n#q2:types\tcategorical\ns1\t1\ns2\t1\ns3\t2\ns4\t2\n')
        assert metadata_utils.parse_metadata_columns(path) == {'plot': 'categorical'}

    @pytest.mark.parametrize('value', ['2021', '-1.5', '.5', '5.', '1e5', '1E-3', '+3', ''])
    def test_what_qiime2_reads_as_a_number_keeps_a_column_numeric(self, tmp_path, value):
        path = tmp_path / 'metadata.tsv'
        path.write_text(f'sample-id\tyear\ns1\t2019\ns2\t2020\ns3\t2020\ns4\t{value}\n')
        assert metadata_utils.parse_metadata_columns(path) == {'year': 'numeric'}

    def test_depends_on_the_samples_given(self, path):
        assert metadata_utils.alpha_group_significance_columns(path, ['s1', 's3']) == []
        assert metadata_utils.has_alpha_group_significance_column(path, ['s1', 's3']) is False
        assert metadata_utils.has_alpha_group_significance_column(path, ['s1', 's2', 's3']) is True


class TestFinalSampleIds:
    def test_filters_out_zero_read_samples(self):
        sample_frequencies = {'sampleA': 19.0, 'sampleB': 0.0, 'sampleC': 7.0}
        assert metadata_utils.final_sample_ids(sample_frequencies, ['sampleA', 'sampleB', 'sampleC']) \
            == ['sampleA', 'sampleC']

    def test_falls_back_to_every_sample_when_frequencies_missing(self):
        assert metadata_utils.final_sample_ids({}, ['sampleA', 'sampleB']) == ['sampleA', 'sampleB']

    def test_all_zero_read_samples_returns_empty_not_the_fallback(self):
        """Regression test: a naive `filtered or fallback_sample_ids`
        implementation can't distinguish "frequencies were never loaded"
        from "every sample loaded at zero reads" -- both produce an empty
        filtered list, but only the first should fall back to every sample.
        A run where literally every sample ended up zero-read must report
        zero eligible samples, not silently un-exclude them all."""
        sample_frequencies = {'sampleA': 0.0, 'sampleB': 0.0}
        assert metadata_utils.final_sample_ids(sample_frequencies, ['sampleA', 'sampleB']) == []


class TestEligibleCategoricalColumns:
    def test_excludes_numeric_columns(self, metadata_with_types):
        """'ph' in this fixture is both numeric-typed AND has all-unique
        values (5.8/5.9/6.4), so this alone can't tell whether the type
        check or the group-count check is what excludes it -- see the
        dedicated test below for a fixture that isolates the type check."""
        eligible = metadata_utils.eligible_categorical_columns(
            metadata_with_types, ['sampleA', 'sampleB', 'sampleC'])
        assert 'ph' not in eligible

    def test_excludes_numeric_columns_even_with_repeated_values(self, tmp_path):
        """A numeric column with a repeated value (here, replicate numbers
        1,1,2,2 -- two groups of 2, which would otherwise satisfy the
        eligibility rule) isolates the type check: without it, this column
        would read as eligible on group counts alone."""
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            'sample-id\treplicate-number\n#q2:types\tnumeric\n'
            'sampleA\t1\nsampleB\t1\nsampleC\t2\nsampleD\t2\n'
        )
        eligible = metadata_utils.eligible_categorical_columns(
            path, ['sampleA', 'sampleB', 'sampleC', 'sampleD'])
        assert eligible == []

    def test_excludes_columns_with_a_singleton_group(self, metadata_with_types):
        """'replicate' has values 1,2,1 across 3 samples -- '2' is a group of
        one, so only one group would have >=2 members: not eligible."""
        eligible = metadata_utils.eligible_categorical_columns(
            metadata_with_types, ['sampleA', 'sampleB', 'sampleC'])
        assert 'replicate' not in eligible

    def test_includes_column_with_two_balanced_groups(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            'sample-id\tsite\n'
            '#q2:types\tcategorical\n'
            'sampleA\tsiteA\nsampleB\tsiteA\nsampleC\tsiteB\nsampleD\tsiteB\n'
        )
        eligible = metadata_utils.eligible_categorical_columns(
            path, ['sampleA', 'sampleB', 'sampleC', 'sampleD'])
        assert eligible == ['site']

    def test_respects_min_per_group_override(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            'sample-id\tsite\n'
            '#q2:types\tcategorical\n'
            'sampleA\tsiteA\nsampleB\tsiteA\nsampleC\tsiteB\nsampleD\tsiteB\n'
        )
        eligible = metadata_utils.eligible_categorical_columns(
            path, ['sampleA', 'sampleB', 'sampleC', 'sampleD'], min_per_group=3)
        assert eligible == []

    def test_only_considers_given_sample_ids(self, tmp_path):
        """A near-empty/excluded sample shouldn't count toward group
        eligibility -- verified by a fixture where excluding one sample
        actually flips the result: with all 4 samples, 'site' has two
        groups of 2 (eligible); excluding sampleD drops siteB to a
        singleton, and only one group is then >= min_per_group (not
        eligible). (A fixture where exclusion can't change the outcome
        either way doesn't prove sample_ids is actually being applied.)"""
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            'sample-id\tsite\n#q2:types\tcategorical\n'
            'sampleA\tsiteA\nsampleB\tsiteA\nsampleC\tsiteB\nsampleD\tsiteB\n'
        )
        eligible_all = metadata_utils.eligible_categorical_columns(
            path, ['sampleA', 'sampleB', 'sampleC', 'sampleD'])
        assert 'site' in eligible_all

        eligible_excluding_sampleD = metadata_utils.eligible_categorical_columns(
            path, ['sampleA', 'sampleB', 'sampleC'])
        assert 'site' not in eligible_excluding_sampleD


class TestReadsTheMetadataFileOnce:
    """eligible_categorical_columns() and has_alpha_group_significance_column()
    used to re-read and re-parse the whole metadata TSV once per categorical
    column (class_sizes() -> read_metadata_table()), on top of
    parse_metadata_columns()'s own read -- 1 + N file reads per call for N
    categorical columns (4 for this 3-categorical-column fixture)."""

    @pytest.fixture
    def read_calls(self, monkeypatch):
        calls = []
        real_read = metadata_utils.read_metadata_rows

        def counting_read(path):
            calls.append(path)
            return real_read(path)

        monkeypatch.setattr(metadata_utils, 'read_metadata_rows', counting_read)
        return calls

    def test_eligible_categorical_columns(self, metadata_with_types, read_calls):
        metadata_utils.eligible_categorical_columns(metadata_with_types, ['sampleA', 'sampleB', 'sampleC'])
        assert len(read_calls) == 1

    def test_has_alpha_group_significance_column(self, metadata_with_types, read_calls):
        metadata_utils.has_alpha_group_significance_column(metadata_with_types, ['sampleA', 'sampleB', 'sampleC'])
        assert len(read_calls) == 1


class TestHasAlphaGroupSignificanceColumn:
    def test_false_when_every_sample_has_a_unique_value(self, tmp_path):
        """Regression test: qiime diversity alpha-group-significance fails
        outright (for the whole metadata file, not a graceful per-column
        skip) if no categorical column has a repeated value -- exactly the
        case for a small 2-sample metadata file with one ID-like column."""
        path = tmp_path / 'metadata.tsv'
        path.write_text('sample-id\tcondition\n#q2:types\tcategorical\nsampleA\tA\nsampleB\tB\n')
        assert metadata_utils.has_alpha_group_significance_column(path, ['sampleA', 'sampleB']) is False

    def test_false_when_column_is_constant(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text('sample-id\tcondition\n#q2:types\tcategorical\nsampleA\tA\nsampleB\tA\n')
        assert metadata_utils.has_alpha_group_significance_column(path, ['sampleA', 'sampleB']) is False

    def test_true_when_a_value_repeats_but_not_all(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            'sample-id\tsite\n#q2:types\tcategorical\n'
            'sampleA\tsiteA\nsampleB\tsiteA\nsampleC\tsiteB\n'
        )
        assert metadata_utils.has_alpha_group_significance_column(
            path, ['sampleA', 'sampleB', 'sampleC']) is True

    def test_excluded_sample_does_not_count_toward_the_repeat(self, tmp_path):
        """A sample outside sample_ids must not count toward the
        repeated-value check -- verified by a fixture where excluding the
        one sample that creates the repeat actually flips the result from
        True to False (sampleA/sampleB both 'A' when both count; excluding
        sampleB leaves every remaining value unique)."""
        path = tmp_path / 'metadata.tsv'
        path.write_text(
            'sample-id\tcondition\n#q2:types\tcategorical\n'
            'sampleA\tA\nsampleB\tA\nsampleC\tB\n'
        )
        assert metadata_utils.has_alpha_group_significance_column(
            path, ['sampleA', 'sampleB', 'sampleC']) is True

        assert metadata_utils.has_alpha_group_significance_column(
            path, ['sampleA', 'sampleC']) is False


class TestSlashesInValues:
    """`qiime diversity beta-group-significance` fails on a value with a
    "/" in it: it names a file after each value without escaping them."""

    @staticmethod
    def _rewrite(tmp_path, text, column):
        path, output = tmp_path / 'metadata.tsv', tmp_path / 'rewritten.tsv'
        path.write_text(text)
        return metadata_utils.write_column_without_slashes(path, column, output), output

    def test_dates(self, tmp_path):
        replacement, output = self._rewrite(
            tmp_path, 'sample-id\tsite\tdate\ns1\tA/B\t5/26/2024\ns2\tA\t6/2/2024\ns3\tA\t\ns4\tA\n', 'date')
        assert replacement == '-'
        assert metadata_utils.read_metadata_table(output) == {
            's1': {'date': '5-26-2024'}, 's2': {'date': '6-2-2024'}, 's3': {'date': ''}, 's4': {'date': ''}}

    def test_nothing_written_without_a_slash(self, tmp_path):
        replacement, output = self._rewrite(tmp_path, 'sample-id\tsite\tdate\ns1\tA\t5/26/2024\n', 'site')
        assert replacement is None
        assert not output.exists()

    def test_distinct_groups_are_never_merged(self, tmp_path):
        replacement, output = self._rewrite(
            tmp_path, 'sample-id\tplot\ns1\tA/1\ns2\tA-1\ns3\tA--1\n', 'plot')
        assert replacement == '---'
        assert metadata_utils.class_sizes(output, 'plot', ['s1', 's2', 's3']) == {'A---1': 1, 'A-1': 1, 'A--1': 1}

    def test_stays_categorical(self, tmp_path):
        """"/5" is text, "-5" a number."""
        _replacement, output = self._rewrite(tmp_path, 'sample-id\tdose\ns1\t/5\ns2\t/6\n', 'dose')
        assert metadata_utils.parse_metadata_columns(output) == {'dose': 'categorical'}

    def test_has_slash_in_categorical_values(self, tmp_path):
        path = tmp_path / 'metadata.tsv'
        path.write_text('sample-id\ta/b\tph\ns/1\tA\t5\n')  # neither names nor ids count
        assert metadata_utils.has_slash_in_categorical_values(path) is False
        path.write_text('sample-id\tdate\ns1\t5/26/2024\n')
        assert metadata_utils.has_slash_in_categorical_values(path) is True


class TestSlashesInColumnNames:
    """`qiime diversity alpha-rarefaction` fails on a categorical column
    named with a "/": it names a file after each one without escaping
    them."""

    @staticmethod
    def _rewrite(tmp_path, text):
        path, output = tmp_path / 'metadata.tsv', tmp_path / 'rewritten.tsv'
        path.write_text(text)
        return metadata_utils.write_without_slashes_in_column_names(path, output), output

    def test_categorical_columns_are_renamed(self, tmp_path):
        renamed, output = self._rewrite(
            tmp_path, '# a comment\nsample-id\tsite/plot\tdose (mg/L)\tsite\n'
                      's1\tA/1\t1\tx\ns2\tA\t2\ty\n')
        assert renamed == {'site/plot': 'site-plot'}
        assert metadata_utils.read_metadata_table(output) == {
            's1': {'site-plot': 'A/1', 'dose (mg/L)': '1', 'site': 'x'},
            's2': {'site-plot': 'A', 'dose (mg/L)': '2', 'site': 'y'}}
        assert metadata_utils.parse_metadata_columns(output) == {
            'site-plot': 'categorical', 'dose (mg/L)': 'numeric', 'site': 'categorical'}

    def test_nothing_written_without_a_slash_in_a_categorical_name(self, tmp_path):
        renamed, output = self._rewrite(tmp_path, 'sample-id\tdose (mg/L)\tsite\ns1\t1\tA/B\n')
        assert renamed is None
        assert not output.exists()

    def test_never_takes_another_columns_name(self, tmp_path):
        renamed, _output = self._rewrite(tmp_path, 'sample-id\tA/1\tA-1\tA--1\ns1\tx\ty\tz\n')
        assert renamed == {'A/1': 'A---1'}

    def test_never_becomes_an_id_header(self, tmp_path):
        renamed, _output = self._rewrite(tmp_path, 'id\tSample/ID\ns1\tx\n')
        assert renamed == {'Sample/ID': 'Sample--ID'}

    def test_declared_types_and_missing_values_are_kept(self, tmp_path):
        renamed, output = self._rewrite(
            tmp_path, 'sample-id\ta/b\tc\n#q2:types\tcategorical\tcategorical\n'
                      '#q2:missing\tINSDC:missing\t\ns1\t1\tnot applicable\ns2\tnot applicable\tx\n')
        assert renamed == {'a/b': 'a-b'}
        assert metadata_utils.parse_metadata_columns(output) == {'a-b': 'categorical', 'c': 'categorical'}
        assert metadata_utils.read_metadata_table(output) == {
            's1': {'a-b': '1', 'c': 'not applicable'}, 's2': {'a-b': '', 'c': 'x'}}
