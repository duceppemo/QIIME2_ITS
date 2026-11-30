"""The statistics behind the report's tables and figures, computed from the
plain-text exports of QIIME2's artifacts (alpha-diversity vectors, distance
matrices, the feature table, sample-classifier predictions).

The report used to read these numbers out of QIIME2's *visualizations* --
regular expressions over the .jsonp and HTML inside a .qzv. Those layouts
belong to each plugin's template and are free to change with any release; the
artifacts' own data files are a documented format. Each function here is the
same test QIIME2 runs for the visualization it replaces:

* kruskal_wallis() -- `qiime diversity alpha-group-significance`
  (scipy.stats.mstats.kruskalwallis there; identical H and p, but for
  groups without any defined value: see its docstring);
* permanova() -- `qiime diversity beta-group-significance` (scikit-bio's
  permanova there; identical pseudo-F). Its p-value is a permutation
  estimate: QIIME2 draws its permutations unseeded, so two runs of QIIME2
  already disagree in the second or third decimal, as will this one with
  either. Given a seed, this one at least repeats itself -- and it counts
  ties as ties (see its docstring);
* classifier_accuracy() -- the accuracy summary of
  `qiime sample-classifier classify-samples`.

expected_observed_features() replaces `qiime diversity alpha-rarefaction`'s
curve differently: that averages ten random subsamplings per depth, this is
the exact value those ten estimate.

Pure functions of plain data: no file, QIIME2 or subprocess access.
"""
import math
from collections import Counter

import numpy as np
from scipy import stats as scipy_stats
from scipy.special import gammaln


def kruskal_wallis(groups):
    """Kruskal-Wallis H test across `groups` ({name: [values]}). Returns
    (H, p), or None when there is nothing to test: fewer than two groups
    with a defined value. Undefined values (NaN: Pielou's evenness of a
    sample with a single feature) are left out, as QIIME2 does.

    A group left with no defined value at all is left out with them. This
    is where the result differs from QIIME2's: it gets the same H, but
    still counts that empty group as a degree of freedom, and so reports a
    larger p for a comparison the group took no part in (and H = 0, p = 1
    when a single group is left -- None here: there is nothing to compare).

    (nan, nan) when every value is identical: a test was possible, and has
    no answer. (QIIME2 fails on this one, for the whole metric.)
    """
    samples = []
    for values in groups.values():
        values = np.asarray(values, dtype=float)
        values = values[~np.isnan(values)]
        if values.size:
            samples.append(values)
    if len(samples) < 2:
        return None
    if np.unique(np.concatenate(samples)).size == 1:
        return math.nan, math.nan
    h_statistic, p_value = scipy_stats.kruskal(*samples)
    return float(h_statistic), float(p_value)


def permanova(distances, grouping, permutations=999, seed=None):
    """PERMANOVA (Anderson 2001) of a distance matrix by group.

    `distances`: a square DataFrame indexed and columned by sample id.
    `grouping`: {sample_id: group}; samples of the matrix that are not in it
    (no value for the metadata column) are left out, as QIIME2 does.

    Returns {'test_statistic' (pseudo-F), 'p_value', 'sample_size',
    'number_of_groups', 'permutations'}, or None when the test is undefined:
    fewer than two groups, or every sample in a group of its own (no
    within-group distance to compare against).

    Both the statistic and the p-value are NaN when every distance among
    the samples is zero (0/0): no permutation is "at least as extreme" as
    an undefined statistic, which counted naively reads as the smallest
    p-value there is.

    A permutation whose pseudo-F equals the observed one counts as "at
    least as extreme" even when the two differ in their last digits: equal
    sums of the same distances, added up in another order, round
    differently. Compared exactly (as scikit-bio does), such ties are
    missed about half the time and p comes out too small -- by a lot where
    ties abound: identical samples, or a handful of features per sample.
    """
    sample_ids = [sample_id for sample_id in distances.index if sample_id in grouping]
    labels, codes = np.unique([str(grouping[sample_id]) for sample_id in sample_ids], return_inverse=True)
    sample_size, number_of_groups = len(sample_ids), len(labels)
    if number_of_groups < 2 or number_of_groups == sample_size:
        return None

    squared = distances.loc[sample_ids, sample_ids].to_numpy(dtype=float) ** 2
    rows, cols = np.triu_indices(sample_size, k=1)
    squared_pairs = squared[rows, cols]
    ss_total = squared_pairs.sum() / sample_size
    group_sizes = np.bincount(codes)

    def pseudo_f(codes):
        row_groups = codes[rows]
        within = row_groups == codes[cols]
        ss_within = (squared_pairs[within] / group_sizes[row_groups[within]]).sum()
        ss_among = ss_total - ss_within
        with np.errstate(divide='ignore', invalid='ignore'):
            return (ss_among / (number_of_groups - 1)) / (ss_within / (sample_size - number_of_groups))

    statistic = pseudo_f(codes)
    p_value = math.nan
    if permutations > 0 and not math.isnan(statistic):
        rng = np.random.default_rng(seed)
        permuted = np.array([pseudo_f(rng.permutation(codes)) for _ in range(permutations)])
        as_extreme = (permuted >= statistic) | np.isclose(permuted, statistic, rtol=1e-9, atol=0.0)
        p_value = float((as_extreme.sum() + 1) / (permutations + 1))
    return {'test_statistic': float(statistic), 'p_value': p_value, 'sample_size': sample_size,
            'number_of_groups': number_of_groups, 'permutations': permutations}


def rarefaction_depths(max_depth, steps=10, min_depth=1):
    """The depths `qiime diversity alpha-rarefaction` evaluates by default:
    `steps` of them, evenly spaced from `min_depth` to `max_depth`."""
    return sorted({int(depth) for depth in np.linspace(min_depth, max_depth, num=steps, dtype=int)})


def expected_observed_features(counts, depths):
    """Rarefaction curve of one sample: the expected number of distinct
    features among `depth` reads drawn without replacement from it, for each
    of `depths` it has enough reads for. Returns [(depth, expected), ...].

    `counts`: its read count per feature. Exact (Hurlbert 1971) rather than
    the average of a few random subsamplings: a feature with n of the
    sample's N reads is missed by a draw of d reads with probability
    C(N - n, d) / C(N, d). (Exact as a formula; as floating-point
    arithmetic on log-gammas, good to about a thousandth of a feature for a
    sample of ten million reads.)
    """
    counts = np.asarray(counts, dtype=float)
    counts = np.rint(counts[counts > 0])
    total = counts.sum()
    curve = []
    for depth in depths:
        if depth > total:
            continue
        others = total - counts  # reads belonging to any other feature
        log_missed = np.full(counts.shape, -np.inf)
        possible = others >= depth  # else the draw can't avoid this feature
        log_missed[possible] = (gammaln(others[possible] + 1) - gammaln(others[possible] - depth + 1)
                                - gammaln(total + 1) + gammaln(total - depth + 1))
        # -expm1(x) is 1 - exp(x) without the rounding that costs when x is
        # tiny (a rare feature of a deep sample, at a shallow depth).
        curve.append((int(depth), float(-np.expm1(log_missed).sum())))
    return curve


def classifier_accuracy(predictions, truth):
    """Accuracy summary of a sample classifier, as `qiime sample-classifier
    classify-samples` reports it. `predictions` and `truth`: {sample_id:
    class} for the held-out test samples.

    Returns {'overall_accuracy', 'baseline_accuracy' (what always predicting
    the most common class would score), 'accuracy_ratio', 'test_samples'},
    or None without any sample in both.
    """
    sample_ids = [sample_id for sample_id in truth if sample_id in predictions]
    if not sample_ids:
        return None
    correct = sum(str(predictions[sample_id]) == str(truth[sample_id]) for sample_id in sample_ids)
    overall = correct / len(sample_ids)
    baseline = Counter(str(truth[sample_id]) for sample_id in sample_ids).most_common(1)[0][1] / len(sample_ids)
    return {'overall_accuracy': overall, 'baseline_accuracy': baseline, 'accuracy_ratio': overall / baseline,
            'test_samples': len(sample_ids)}
