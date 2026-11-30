import itertools
import math

import numpy as np
import pandas as pd
import pytest

from qiime2_its import stats


def _distances(ids, matrix):
    return pd.DataFrame(matrix, index=ids, columns=ids, dtype=float)


class TestKruskalWallis:
    def test_matches_a_value_worked_out_by_hand(self):
        """Ranks 1..6, no ties: A = {1, 2, 3} (rank sum 6), B = {4, 5, 6}
        (rank sum 15). H = 12 / (6 * 7) * (6**2 / 3 + 15**2 / 3) - 3 * 7
        = 27 / 7; p is the chi-square survival function at H with one
        degree of freedom (two groups), which is erfc(sqrt(H / 2))."""
        h, p = stats.kruskal_wallis({'A': [1.0, 2.0, 3.0], 'B': [4.0, 5.0, 6.0]})
        assert h == pytest.approx(27 / 7)
        assert p == pytest.approx(math.erfc(math.sqrt(27 / 7 / 2)))

    def test_undefined_values_are_left_out_like_qiime2_does(self):
        """Regression test for the 0.3.2 report crash: an undefined
        Pielou's evenness must not reach the test as a value."""
        with_nan = stats.kruskal_wallis({'A': [0.5, 0.6, math.nan, 0.7], 'B': [0.8, 0.9, math.nan, 0.4]})
        without = stats.kruskal_wallis({'A': [0.5, 0.6, 0.7], 'B': [0.8, 0.9, 0.4]})
        assert with_nan == without
        # The value QIIME2 2026.7 itself reports for exactly these numbers.
        assert with_nan[0] == pytest.approx(0.42857142857142705)
        assert with_nan[1] == pytest.approx(0.5126907602619241)

    def test_a_group_with_no_defined_value_takes_no_part_in_the_test(self):
        """The one deliberate difference from QIIME2, which gets the same
        H but still counts the empty group as a degree of freedom -- 0.145
        for these numbers (scipy.stats.mstats.kruskalwallis) instead of
        the 0.0495 of the two-group comparison that was actually made."""
        with_empty_group = stats.kruskal_wallis({'A': [1.0, 2.0, 3.0], 'B': [4.0, 5.0, 6.0], 'C': [math.nan]})
        assert with_empty_group == stats.kruskal_wallis({'A': [1.0, 2.0, 3.0], 'B': [4.0, 5.0, 6.0]})
        assert with_empty_group[1] == pytest.approx(0.0495, abs=1e-4)

    def test_agrees_with_the_function_qiime2_calls(self):
        """scipy.stats.mstats.kruskalwallis, on random groups with ties,
        groups of one and undefined values -- every case but those the
        docstring sets apart (a group left without any value; all values
        identical, on which that function raises)."""
        from scipy.stats import mstats
        rng = np.random.default_rng(0)
        compared = 0
        for _ in range(300):
            groups = {}
            for name in 'ABCDE'[:rng.integers(2, 6)]:
                values = rng.integers(0, 6, size=rng.integers(1, 7)).astype(float)
                values[rng.random(values.size) < 0.15] = math.nan
                groups[name] = values.tolist()
            defined = [[v for v in values if not math.isnan(v)] for values in groups.values()]
            if any(not values for values in defined) or len({v for values in defined for v in values}) < 2:
                continue
            expected_h, expected_p = mstats.kruskalwallis(*[np.ma.masked_invalid(v) for v in groups.values()])
            h, p = stats.kruskal_wallis(groups)
            assert h == pytest.approx(float(expected_h)) and p == pytest.approx(float(expected_p))
            compared += 1
        assert compared > 150

    def test_a_group_of_one_sample_still_counts(self):
        assert stats.kruskal_wallis({'A': [1.0], 'B': [2.0, 3.0]}) is not None

    @pytest.mark.parametrize('groups', [{}, {'A': [1.0, 2.0]}, {'A': [1.0], 'B': []}, {'A': [1.0], 'B': [math.nan]}])
    def test_fewer_than_two_groups_with_a_value_is_no_test(self, groups):
        assert stats.kruskal_wallis(groups) is None

    def test_identical_values_have_no_answer_rather_than_raising(self):
        h, p = stats.kruskal_wallis({'A': [2.0, 2.0], 'B': [2.0, 2.0]})
        assert math.isnan(h) and math.isnan(p)


class TestPermanova:
    IDS = ['a1', 'a2', 'b1', 'b2']
    # Squared distances: 1 within each group, 4 between.
    MATRIX = [[0, 1, 2, 2], [1, 0, 2, 2], [2, 2, 0, 1], [2, 2, 1, 0]]
    GROUPS = {'a1': 'A', 'a2': 'A', 'b1': 'B', 'b2': 'B'}

    def test_pseudo_f_matches_a_value_worked_out_by_hand(self):
        """SS_total = (1 + 4 * 4 + 1) / 4 = 4.5; SS_within = 1/2 + 1/2 = 1;
        SS_among = 3.5; F = (3.5 / 1) / (1 / 2) = 7."""
        result = stats.permanova(_distances(self.IDS, self.MATRIX), self.GROUPS, permutations=0)
        assert result['test_statistic'] == pytest.approx(7.0)
        assert (result['sample_size'], result['number_of_groups']) == (4, 2)
        assert math.isnan(result['p_value'])

    def test_p_value_is_the_share_of_permutations_at_least_as_extreme(self):
        """Of the 3 ways to split 4 samples 2 + 2, only the real one puts
        both close pairs within groups: a third of permutations reach
        F = 7, so p tends to (999 / 3 + 1) / 1000."""
        result = stats.permanova(_distances(self.IDS, self.MATRIX), self.GROUPS, permutations=999, seed=1)
        assert result['p_value'] == pytest.approx(1 / 3, abs=0.05)
        assert result['permutations'] == 999

    def test_the_observed_split_counts_among_the_permutations(self):
        """p = (as extreme + 1) / (permutations + 1): never zero. Two
        tight clusters of six: none of nine random relabellings comes
        anywhere near the real pseudo-F (1 in 462 would), so p is exactly
        1/10 -- not 0/9."""
        ids = [f's{i}' for i in range(12)]
        position = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 10.0, 10.1, 10.2, 10.3, 10.4, 10.5]
        matrix = [[abs(a - b) for b in position] for a in position]
        groups = {sample_id: 'A' if i < 6 else 'B' for i, sample_id in enumerate(ids)}
        assert stats.permanova(_distances(ids, matrix), groups, permutations=9, seed=1)['p_value'] == 0.1

    def test_same_seed_same_p_value_and_another_seed_another_draw(self):
        rng = np.random.default_rng(0)
        points = rng.normal(size=(12, 3))
        ids = [f's{i}' for i in range(12)]
        distances = _distances(ids, np.linalg.norm(points[:, None] - points[None, :], axis=2))
        groups = {sample_id: 'AB'[i % 2] for i, sample_id in enumerate(ids)}
        first = stats.permanova(distances, groups, seed=42)
        assert stats.permanova(distances, groups, seed=42) == first
        assert stats.permanova(distances, groups, seed=7)['test_statistic'] == first['test_statistic']
        assert {stats.permanova(distances, groups, seed=seed)['p_value'] for seed in range(5)} != {first['p_value']}

    def test_samples_without_a_group_are_left_out(self):
        ids = self.IDS + ['nogroup']
        matrix = [row + [9] for row in self.MATRIX] + [[9, 9, 9, 9, 0]]
        result = stats.permanova(_distances(ids, matrix), self.GROUPS, permutations=0)
        assert result['sample_size'] == 4
        assert result['test_statistic'] == pytest.approx(7.0)

    def test_row_order_of_the_matrix_does_not_matter(self):
        order = ['b2', 'a1', 'b1', 'a2']
        shuffled = _distances(self.IDS, self.MATRIX).loc[order, order]
        assert stats.permanova(shuffled, self.GROUPS, permutations=0)['test_statistic'] == pytest.approx(7.0)

    @pytest.mark.parametrize('groups', [
        {'a1': 'A', 'a2': 'A', 'b1': 'A', 'b2': 'A'},  # one group
        {'a1': 'A', 'a2': 'B', 'b1': 'C', 'b2': 'D'},  # every sample its own group
        {},
    ])
    def test_undefined_tests_return_none(self, groups):
        assert stats.permanova(_distances(self.IDS, self.MATRIX), groups) is None

    def test_all_zero_distances_have_no_statistic_and_no_p_value(self):
        """Regression test: every sample identical (a single shared ASV
        under Bray-Curtis). The pseudo-F is 0/0, no permutation is ">="
        an undefined number, and that count read as p = 0.001 -- the most
        significant value there is, for a comparison of identical samples."""
        zeros = [[0.0] * 4 for _ in range(4)]
        result = stats.permanova(_distances(self.IDS, zeros), self.GROUPS, permutations=999, seed=1)
        assert math.isnan(result['test_statistic']) and math.isnan(result['p_value'])

    def test_a_permutation_that_ties_the_observed_statistic_counts_even_when_rounding_says_otherwise(self):
        """Regression test. Points on a small grid: many relabellings
        give exactly the observed pseudo-F, as sums of the same squared
        distances taken in another order -- and, in floating point, half
        of those come out a hair below it. Compared exactly (what
        scikit-bio and so QIIME2 do), they went uncounted: p = 0.88 here,
        where the true value over these 99 permutations -- worked out
        below in exact fractions -- is 0.94."""
        from fractions import Fraction
        points = [(1, 1), (0, 2), (2, 0), (2, 2), (0, 1), (1, 0), (2, 2), (0, 0)]
        codes = np.array([i % 2 for i in range(len(points))])
        ids = [f's{i}' for i in range(len(points))]
        squared = [[sum((a - b) ** 2 for a, b in zip(p, q)) for q in points] for p in points]
        pairs = [(i, j) for i in range(len(points)) for j in range(i + 1, len(points))]

        def exact_pseudo_f(codes):
            ss_total = Fraction(sum(squared[i][j] for i, j in pairs), len(points))
            ss_within = sum(Fraction(squared[i][j], 4) for i, j in pairs if codes[i] == codes[j])
            return (ss_total - ss_within) / (ss_within / (len(points) - 2))
        rng = np.random.default_rng(1)
        observed = exact_pseudo_f(codes)
        exact_p = (sum(exact_pseudo_f(rng.permutation(codes)) >= observed for _ in range(99)) + 1) / 100
        assert exact_p == 0.94

        distances = _distances(ids, np.sqrt(np.array(squared, dtype=float)))
        groups = {sample_id: 'AB'[code] for sample_id, code in zip(ids, codes)}
        assert stats.permanova(distances, groups, permutations=99, seed=1)['p_value'] == exact_p

    def test_agrees_with_scikit_bio_when_it_is_installed(self):
        """scikit-bio's permanova is what `qiime diversity
        beta-group-significance` runs. Not a dependency of this package:
        present in a QIIME2 environment, skipped elsewhere."""
        skbio = pytest.importorskip('skbio')
        from skbio.stats.distance import permanova
        rng = np.random.default_rng(3)
        points = rng.normal(size=(15, 4))
        ids = [f's{i}' for i in range(15)]
        matrix = np.linalg.norm(points[:, None] - points[None, :], axis=2)
        groups = {sample_id: 'ABC'[i % 3] for i, sample_id in enumerate(ids)}
        # 99 permutations: scikit-bio's take a second each on a many-core
        # machine (its threads get in each other's way).
        expected = permanova(skbio.DistanceMatrix(matrix, ids), [groups[i] for i in ids], permutations=99, seed=42)
        result = stats.permanova(_distances(ids, matrix), groups, permutations=99, seed=42)
        assert result['test_statistic'] == pytest.approx(expected['test statistic'])
        # Two estimates of the same p. Not required to be the same draws:
        # scikit-bio has more than one implementation, and picks at run time.
        assert result['p_value'] == pytest.approx(expected['p-value'], abs=0.2)


class TestExpectedObservedFeatures:
    def test_matches_every_possible_draw_counted_out(self):
        """A sample of 6 reads over 3 features (3, 2, 1): the average
        number of distinct features over every equally likely way to draw
        d of its reads."""
        reads = ['x'] * 3 + ['y'] * 2 + ['z']
        for depth in range(1, 7):
            draws = list(itertools.combinations(range(6), depth))
            brute_force = sum(len({reads[i] for i in draw}) for draw in draws) / len(draws)
            (got_depth, expected), = stats.expected_observed_features([3, 2, 1], [depth])
            assert got_depth == depth
            assert expected == pytest.approx(brute_force)

    def test_one_read_sees_one_feature_and_every_read_sees_them_all(self):
        curve = dict(stats.expected_observed_features([50, 30, 0, 20], [1, 100]))
        assert curve[1] == pytest.approx(1.0)
        assert curve[100] == pytest.approx(3.0)  # the feature with no read isn't there to observe

    def test_one_read_is_one_feature_even_of_a_very_deep_sample(self):
        """Where rounding costs most: ten million reads, thousands of
        features with a single one. Good to a thousandth of a feature."""
        counts = [1] * 5000 + [10_000_000]
        (_, expected), = stats.expected_observed_features(counts, [1])
        assert expected == pytest.approx(1.0, abs=1e-3)

    def test_depths_beyond_the_samples_reads_are_left_out(self):
        assert [depth for depth, _ in stats.expected_observed_features([5, 5], [1, 10, 11, 4000])] == [1, 10]

    def test_a_sample_without_reads_has_no_curve(self):
        assert stats.expected_observed_features([0, 0], [1, 10]) == []

    def test_stays_exact_for_a_deep_sample(self):
        """Millions of reads: the binomial coefficients involved are far
        beyond what a float holds, hence the log-gamma arithmetic. A
        feature with a single read is in a draw of d of the N reads with
        probability d / N; the 50 abundant ones are all but certain."""
        counts = [100_000] * 50 + [1] * 200
        total = sum(counts)
        curve = dict(stats.expected_observed_features(counts, [1000, 5_000_000]))
        # Differences of log-gammas of numbers this size are good to about
        # 1e-6 of a feature: far below anything a curve can show.
        assert curve[5_000_000] == pytest.approx(50 + 200 * 5_000_000 / total, abs=1e-4)
        assert curve[1000] == pytest.approx(50 + 200 * 1000 / total, abs=1e-4)

    def test_default_depths_are_the_ones_qiime2_plots(self):
        """np.linspace(1, max_depth, 10, dtype=int), as alpha-rarefaction
        does -- confirmed against a real alpha-rarefaction.qzv for 14."""
        assert stats.rarefaction_depths(14) == [1, 2, 3, 5, 6, 8, 9, 11, 12, 14]
        assert stats.rarefaction_depths(4000)[0] == 1 and stats.rarefaction_depths(4000)[-1] == 4000
        assert stats.rarefaction_depths(3) == [1, 2, 3]  # duplicates of a short range collapse


class TestClassifierAccuracy:
    def test_accuracy_baseline_and_ratio(self):
        truth = {'s1': 'oak', 's2': 'oak', 's3': 'oak', 's4': 'pine'}
        predictions = {'s1': 'oak', 's2': 'oak', 's3': 'pine', 's4': 'pine'}
        assert stats.classifier_accuracy(predictions, truth) == {
            'overall_accuracy': 0.75, 'baseline_accuracy': 0.75, 'accuracy_ratio': 1.0, 'test_samples': 4}

    def test_classes_compare_as_text(self):
        """A class named 1 is read as "1" from one file and could be 1 from another."""
        assert stats.classifier_accuracy({'s1': 1, 's2': '2'}, {'s1': '1', 's2': 2})['overall_accuracy'] == 1.0

    def test_only_samples_with_both_a_prediction_and_a_true_class_count(self):
        result = stats.classifier_accuracy({'s1': 'A', 'training_only': 'B'}, {'s1': 'A', 'unpredicted': 'B'})
        assert result['test_samples'] == 1

    def test_nothing_in_common_is_no_result(self):
        assert stats.classifier_accuracy({'s1': 'A'}, {'s2': 'A'}) is None
