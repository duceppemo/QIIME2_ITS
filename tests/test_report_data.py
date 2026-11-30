
import pytest

from qiime2_its import report_data


class TestParseSampleFrequencies:
    def test_parses_frequencies_including_zero(self, tmp_path):
        """Regression test: a near-empty input sample can survive DADA2 as a
        zero-read row (retain-all-samples defaults to True). Downstream
        eligibility checks need to see that zero, not skip the row."""
        path = tmp_path / 'sample-frequencies.tsv'
        path.write_text(
            'Sample ID\tFrequency\tNo. of Associated Features\n'
            '#q2:types\tcategorical\tcategorical\n'
            'siteA-rep1\t19.0\t3\n'
            'siteC-rep2\t0.0\t0\n'
        )
        frequencies = report_data.parse_sample_frequencies(path)
        assert frequencies == {'siteA-rep1': 19.0, 'siteC-rep2': 0.0}

    def test_parses_thousands_separated_frequencies(self, tmp_path):
        """Regression test: QIIME2 writes this file with a comma thousands
        separator once a sample's frequency reaches four digits (e.g.
        "110,406.0") -- found running against a real 53-sample production
        dataset whose samples had ~100k+ reads each; every fixture used
        before that had frequencies too small to trigger it."""
        path = tmp_path / 'sample-frequencies.tsv'
        path.write_text(
            'Sample ID\tFrequency\tNo. of Associated Features\n'
            '#q2:types\tcategorical\tcategorical\n'
            'K.BeL.1.1\t110,406.0\t425\n'
            'P.Leg.1.1\t389,161.0\t494\n'
        )
        frequencies = report_data.parse_sample_frequencies(path)
        assert frequencies == {'K.BeL.1.1': 110406.0, 'P.Leg.1.1': 389161.0}


class TestParseDada2Stats:
    def test_parses_and_coerces_numeric_columns(self, tmp_path):
        path = tmp_path / 'stats.tsv'
        path.write_text(
            'sample-id\tinput\tnon-chimeric\tpercentage of input non-chimeric\n'
            '#q2:types\tnumeric\tnumeric\tnumeric\n'
            'sampleA\t100\t80\t80.0\n'
            'sampleB\t50\t0\t0\n'
        )
        df = report_data.parse_dada2_stats(path)
        assert list(df.index) == ['sampleA', 'sampleB']
        assert df.loc['sampleA', 'input'] == 100
        assert df.loc['sampleB', 'non-chimeric'] == 0


class TestParseOrdination:
    def test_parses_site_coordinates_and_proportion_explained(self, tmp_path):
        path = tmp_path / 'ordination.txt'
        path.write_text(
            'Eigvals\t2\n'
            '0.5\t0.03\n'
            '\n'
            'Proportion explained\t2\n'
            '0.93\t0.06\n'
            '\n'
            'Species\t0\t0\n'
            '\n'
            'Site\t2\t2\n'
            'sampleA\t0.45\t-0.08\n'
            'sampleB\t-0.54\t-0.06\n'
            '\n'
            'Biplot\t0\t0\n'
            '\n'
            'Site constraints\t0\t0\n'
        )
        sample_coords, proportion_explained = report_data.parse_ordination(path)
        assert sample_coords == {'sampleA': (0.45, -0.08), 'sampleB': (-0.54, -0.06)}
        assert proportion_explained == (0.93, 0.06)


class TestParseAlphaVector:
    def test_parses_values_by_sample(self, tmp_path):
        tsv = tmp_path / 'alpha-diversity.tsv'
        tsv.write_text('\tshannon_entropy\nsampleA\t1.5\nsampleB\t0.97\n')
        assert report_data.parse_alpha_vector(tsv) == {'sampleA': 1.5, 'sampleB': 0.97}

    @pytest.mark.parametrize('cell', ['', 'nan', 'NaN'])
    def test_an_undefined_value_is_none_not_a_number(self, tmp_path, cell):
        """Pielou's evenness of a sample left with a single feature is
        0/0. However QIIME2 writes that, it must not reach a statistic or
        a boxplot as a value (the 0.3.2 report crash, when it was read out
        of the visualization as None)."""
        tsv = tmp_path / 'alpha-diversity.tsv'
        tsv.write_text(f'\tpielou_evenness\nsampleA\t0.8\nsampleB\t{cell}\n')
        assert report_data.parse_alpha_vector(tsv) == {'sampleA': 0.8, 'sampleB': None}

    def test_numeric_looking_sample_ids_stay_strings(self, tmp_path):
        tsv = tmp_path / 'alpha-diversity.tsv'
        tsv.write_text('\tfaith_pd\n001\t2.5\n')
        assert report_data.parse_alpha_vector(tsv) == {'001': 2.5}

    def test_a_types_directive_row_is_not_a_sample(self, tmp_path):
        tsv = tmp_path / 'alpha-diversity.tsv'
        tsv.write_text('id\tfaith_pd\n#q2:types\tnumeric\nsampleA\t2.5\n')
        assert report_data.parse_alpha_vector(tsv) == {'sampleA': 2.5}


class TestParseSampleClasses:
    def test_returns_the_class_column_name_and_classes_as_text(self, tmp_path):
        """As text: classes "1"/"2" must compare equal between the
        predictions and the true classes, whatever either file's types."""
        tsv = tmp_path / 'true_targets.tsv'
        tsv.write_text('sample-id\tHost Plant\n#q2:types\tcategorical\n001\t1\nsampleB\t2\n')
        assert report_data.parse_sample_classes(tsv) == ('Host Plant', {'001': '1', 'sampleB': '2'})

    def test_predictions_file_layout(self, tmp_path):
        tsv = tmp_path / 'predictions.tsv'
        tsv.write_text('SampleID\tprediction\nsampleA\toak\n')
        assert report_data.parse_sample_classes(tsv) == ('prediction', {'sampleA': 'oak'})


class TestBuildGenusAbundanceTable:
    def test_collapses_to_genus_and_normalizes_per_sample(self, tmp_path):
        path = tmp_path / 'table-with-taxonomy.biom.tsv'
        path.write_text(
            '# Constructed from biom file\n'
            '#OTU ID\tsampleA\tsampleB\ttaxonomy\n'
            'f1\t80.0\t0.0\tk__Fungi; p__Ascomycota; c__Sordariomycetes; g__Fusarium\n'
            'f2\t20.0\t50.0\tk__Fungi; p__Ascomycota; c__Sordariomycetes; g__Fusarium\n'
            'f3\t0.0\t50.0\tk__Fungi; p__Basidiomycota; g__Trichosporon\n'
        )
        table = report_data.build_genus_abundance_table(path)
        assert table.loc['Fusarium', 'sampleA'] == pytest.approx(1.0)
        assert table.loc['Fusarium', 'sampleB'] == pytest.approx(0.5)
        assert table.loc['Trichosporon', 'sampleB'] == pytest.approx(0.5)

    def test_unidentified_and_missing_genus_become_unclassified(self, tmp_path):
        path = tmp_path / 'table-with-taxonomy.biom.tsv'
        path.write_text(
            '# Constructed from biom file\n'
            '#OTU ID\tsampleA\ttaxonomy\n'
            'f1\t10.0\tk__Fungi; p__Ascomycota; g__unidentified\n'
            'f2\t10.0\tk__Fungi; p__Ascomycota\n'
        )
        table = report_data.build_genus_abundance_table(path)
        assert table.loc['Unclassified', 'sampleA'] == pytest.approx(1.0)

    def test_collapses_low_abundance_genera_into_other(self, tmp_path):
        rows = ''.join(
            f'f{i}\t1.0\tk__Fungi; g__Genus{i}\n' for i in range(15)
        )
        path = tmp_path / 'table-with-taxonomy.biom.tsv'
        path.write_text(
            '# Constructed from biom file\n#OTU ID\tsampleA\ttaxonomy\n' + rows
        )
        table = report_data.build_genus_abundance_table(path, top_n=10)
        assert len(table) == 11  # top 10 + Other
        assert 'Other' in table.index
        assert table['sampleA'].sum() == pytest.approx(1.0)


class TestParseRunMetadata:
    def test_parses_written_json(self, tmp_path):
        path = tmp_path / 'run_metadata.json'
        path.write_text('{"pipeline": {"qiime2_its_version": "0.2.0"}}')
        assert report_data.parse_run_metadata(path) == {'pipeline': {'qiime2_its_version': '0.2.0'}}

    def test_returns_none_when_missing(self, tmp_path):
        assert report_data.parse_run_metadata(tmp_path / 'does-not-exist.json') is None

    def test_returns_none_when_json_is_corrupt(self, tmp_path):
        """Regression test: a pipeline run killed mid-write (or, before
        provenance.write_run_metadata()'s atomic write, any interrupted run)
        can leave a truncated, unparseable run_metadata.json on disk. Every
        other optional artifact in build_report() degrades gracefully via an
        .exists() guard; a corrupt-but-present file bypasses that guard
        entirely, so this needs its own handling."""
        path = tmp_path / 'run_metadata.json'
        path.write_text('{"pipeline": {"qiime2_its_versio')  # truncated mid-write
        assert report_data.parse_run_metadata(path) is None


class TestParseFastaSequenceLengths:
    def test_parses_single_line_sequences(self, tmp_path):
        path = tmp_path / 'dna-sequences.fasta'
        path.write_text('>seq1\nACGTACGT\n>seq2\nACGT\n')
        assert report_data.parse_fasta_sequence_lengths(path) == [8, 4]

    def test_sums_a_sequence_wrapped_across_multiple_lines(self, tmp_path):
        """A record's sequence isn't guaranteed to be a single line -- some
        FASTA writers wrap at a fixed width -- so lines must be accumulated
        between headers rather than assumed to be one sequence per line."""
        path = tmp_path / 'dna-sequences.fasta'
        path.write_text('>seq1\nACGT\nACGT\n>seq2\nAC\n')
        assert report_data.parse_fasta_sequence_lengths(path) == [8, 2]

    def test_empty_file_returns_empty_list(self, tmp_path):
        path = tmp_path / 'dna-sequences.fasta'
        path.write_text('')
        assert report_data.parse_fasta_sequence_lengths(path) == []


class TestParseDistanceMatrix:
    def test_parses_square_matrix_indexed_by_sample_id(self, tmp_path):
        path = tmp_path / 'distance-matrix.tsv'
        path.write_text(
            '\tsiteA\tsiteB\tsiteC\n'
            'siteA\t0.0\t0.5\t0.8\n'
            'siteB\t0.5\t0.0\t0.3\n'
            'siteC\t0.8\t0.3\t0.0\n'
        )
        df = report_data.parse_distance_matrix(path)
        assert list(df.index) == ['siteA', 'siteB', 'siteC']
        assert list(df.columns) == ['siteA', 'siteB', 'siteC']
        assert df.loc['siteA', 'siteB'] == 0.5
        assert df.loc['siteB', 'siteC'] == 0.3

    def test_numeric_looking_sample_ids_stay_strings(self, tmp_path):
        """Regression test: pandas' type inference turned "001"/"12" index
        ids into ints, which no longer matched the metadata's string ids --
        every sample lost its group in the dendrogram."""
        path = tmp_path / 'distance-matrix.tsv'
        path.write_text('\t001\t12\n001\t0.0\t0.5\n12\t0.5\t0.0\n')
        df = report_data.parse_distance_matrix(path)
        assert list(df.index) == ['001', '12']
        assert list(df.columns) == ['001', '12']
        assert df.loc['001', '12'] == 0.5


class TestPandasTypeInferenceGuards:
    def test_dada2_stats_keeps_numeric_looking_sample_ids_as_strings(self, tmp_path):
        """Without the #q2:types row (whose text keeps the column a string
        by accident), "001" became the int 1."""
        path = tmp_path / 'stats.tsv'
        path.write_text('sample-id\tinput\n001\t100\n12\t90\n')
        assert list(report_data.parse_dada2_stats(path).index) == ['001', '12']

    def test_genus_table_tolerates_a_feature_without_taxonomy(self, tmp_path):
        path = tmp_path / 'table.tsv'
        path.write_text('# Constructed from biom file\n#OTU ID\ts1\ttaxonomy\n'
                        'f1\t6.0\tk__Fungi; g__Fusarium\nf2\t4.0\t\n')
        table = report_data.build_genus_abundance_table(path)
        assert table.loc['Unclassified', 's1'] == pytest.approx(0.4)


class TestParseTaxonomyConfidence:
    def test_parses_confidence_column(self, tmp_path):
        path = tmp_path / 'taxonomy.tsv'
        path.write_text(
            '#OTUID\ttaxonomy\tconfidence\n'
            'f1\tk__Fungi;p__Ascomycota\t0.999\n'
            'f2\tk__Fungi\t1.0\n'
        )
        assert report_data.parse_taxonomy_confidence(path) == [0.999, 1.0]
