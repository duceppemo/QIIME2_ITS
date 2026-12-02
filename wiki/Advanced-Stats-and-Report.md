# Advanced stats and the PDF report

> **See one first:** the [worked example](Worked-Example) publishes a complete real report (40 pages).

By default, after the core pipeline (import → ITSxpress → DADA2 → phylogeny → diversity →
taxonomy → barplot), `qiime2-its` also runs:

1. **Alpha diversity group significance** (`qiime diversity alpha-group-significance`, Kruskal-Wallis)
   for each of Faith's PD, observed features, Shannon, and evenness — but only if the metadata file
   has at least one categorical column with a repeated (not all-unique) and varying (not all-same)
   value; otherwise it's skipped with a message, since the action itself fails outright for the
   whole metadata file rather than degrading per-column. A metric QIIME2 still fails on (every
   sample with the same value, say) is skipped with a message; the others are tested.
2. **Beta diversity group significance** (`qiime diversity beta-group-significance`, PERMANOVA)
   against Bray-Curtis and unweighted UniFrac, for every "eligible" categorical metadata column: ≥2
   distinct values, at least two of them held by ≥2 samples each. A column QIIME2 refuses anyway
   is skipped with a message, not fatal to the run.
3. **Genus-level composition**: `qiime taxa collapse` (capped to whatever taxonomic depth the
   classifier actually resolved for this dataset — a classifier commonly won't reach genus for
   reads unrelated to its training set, and requesting a deeper level than that fails outright) +
   `qiime feature-table relative-frequency`.
4. **Sample classification** (`qiime sample-classifier classify-samples`, random forest) for each
   eligible column, with cross-validation folds capped to the smallest class size. A column that's
   nominally eligible but still too small for scikit-learn's internal stratified split (e.g. one
   category has only one non-zero-read sample) is caught and skipped with a message, not fatal to
   the run.
5. **A PDF report** (`<output>/report.pdf`): run summary, QA/provenance pages (see below), every
   sample's reads after each step (see [Reads after each step](#reads-after-each-step)), DADA2
   read retention table, representative-sequence length distribution, alpha diversity
   group-significance table + boxplots, beta diversity group-significance table + PCoA plots and
   UPGMA clustering dendrograms (Bray-Curtis and unweighted UniFrac), genus-level relative-abundance
   chart, taxonomic classification confidence distribution, the rarefaction curve, and
   sample-classifier accuracy (if any column succeeded). Built with matplotlib +
   [fpdf2](https://pypi.org/project/fpdf2/) + [scipy](https://scipy.org/) — no LaTeX, no browser
   rendering, no heavy system dependencies. It discovers what to include by scanning the output
   folder for whichever of the tables and exports above were actually produced, so it degrades
   gracefully if you pass `--skip-advanced-stats`.

   The alpha/beta figures aren't limited to one metadata column: every eligible column whose
   group-significance test comes back statistically significant (p < 0.05, for at least one metric)
   gets its own boxplot/PCoA/dendrogram, in addition to `--report-metadata-column`'s column (always
   shown, even when it isn't itself significant, so there's always at least one grouped view). Beta
   diversity figures are grouped one sub-section per metadata column — both distance metrics' PCoA
   and dendrogram together — rather than interleaved, and each page's intro text says why that
   column is shown (significant vs. default).

## Where the report's numbers come from

Every test result and curve in the report is also a plain TSV file in `<output>/report_tables/`:

| File | Content |
|---|---|
| `alpha_diversity.tsv` | Every sample's Faith's PD, observed features, Shannon and evenness. |
| `alpha_group_significance.tsv` | Kruskal-Wallis H and p for each alpha metric and metadata column. |
| `beta_group_significance.tsv` | PERMANOVA pseudo-F and p for each eligible column and distance metric. |
| `rarefaction_observed_features.tsv` | Every sample's rarefaction curve. |
| `sample_classifier_accuracy.tsv` | Overall and baseline accuracy of each sample classifier. |
| `read_counts.tsv` | Every sample's reads in the input files, after ITS extraction and after size filtering (the last two only if the run had those steps). Written whatever `--skip-advanced-stats` and `--skip-report` say. |

The pipeline computes them from the exported contents of QIIME2's *artifacts* (the alpha-diversity
vectors, the distance matrices, the feature table, the classifiers' predictions) and the report
only reads them. It does not look inside QIIME2's visualizations (`.qzv`): their internal layout is
not a stable interface, and reading them is how an undefined evenness value once took the whole
report down. The `.qzv` files in steps 1, 2 and 4 are still produced, for interactive use.

The tests are the ones QIIME2 runs for those visualizations, and were checked against them on real
data:

- **Kruskal-Wallis**: identical H and p, except where a group has no value to compare. When *every*
  sample of a group has an undefined value (see below), QIIME2 still counts that empty group as a
  degree of freedom and reports a larger p (H = 0, p = 1 if a single group is left); the report
  leaves the group out of a comparison it took no part in, and gives no row when a single group is
  left. And when every sample has the same value, the test has no answer: blank cells in the report,
  where QIIME2 fails to build that metric's visualization at all.
- **PERMANOVA**: identical pseudo-F. The p-value is estimated from 999 random permutations, drawn
  with [`--seed`](Pipeline-Usage#reproducibility---seed) here and unseeded by QIIME2 — so the report
  repeats itself from run to run, and can differ from the `.qzv` in the second or third decimal,
  exactly as two `.qzv` from two QIIME2 runs differ from each other. Two cases are handled
  differently on purpose. When every distance among the samples is zero the statistic is undefined,
  and so is the p-value here (blank cells); the `.qzv` shows p = 0.001. And a permutation whose
  pseudo-F *equals* the observed one is counted as such here even when rounding makes the two differ
  in their last digit; QIIME2 misses about half of those ties, and its p-value is then too small —
  noticeably so only where many distances are exactly equal (identical samples, or a handful of
  features per sample).
- **Sample-classifier accuracy**: identical.
- **Rarefaction curve**: the *expected* number of observed features at each depth, computed exactly;
  `alpha-rarefaction.qzv` plots the average of ten random subsamplings, which scatters around it.
- **Undefined values**: Pielou's evenness does not exist for a sample left with a single feature.
  Such a sample is left out of that metric's test and boxplot, as QIIME2 does, and the boxplot says
  how many were.

## Reads after each step

One table, one row per sample: how many reads (read pairs, for paired-end data) it has in the
fastq files you gave, after ITS extraction, after read-length filtering, and then at each of
DADA2's stages (quality filtered, denoised, merged, non-chimeric), with the share of the raw
reads that made it into the feature table and a row of totals. Only the steps the run had get a
column.

It answers the first question about a sample with few reads at the end: where did they go?

- **Lost at ITS extraction**: ITSxpress keeps a read only if it finds both flanks of the region
  in it, and a pair only if its two reads merge. Many reads lost here means off-target
  amplification, a `--taxa` or region that doesn't match the primers, or reads too short or too
  poor to merge.
- **Lost at size filtering**: `--min-len`/`--max-len` set tighter than the amplicon.
- **Lost in DADA2**: see the *DADA2 read retention* page that follows, which gives the same
  stages as percentages of what DADA2 received, and [DADA2 denoising](Pipeline-Usage#dada2-denoising).

The counts before DADA2 are in `report_tables/read_counts.tsv`, DADA2's in `dada2_stats/stats.tsv`.
A report rebuilt from an output folder written by 0.4.1 or older has no such page: those versions
did not count.

## QA / provenance

Every run writes `<output>/run_metadata.json` — regardless of `--skip-report` — recording:

- when the run started/finished and how long it took
- who ran it and on which machine (username, hostname, platform)
- the exact command invoked, and every CLI parameter's value
- the input folder, metadata file, classifier file, and output folder used
- every input fastq file, grouped by sample
- the QIIME2 framework version and every installed plugin's version (`qiime info`, captured at
  run time), and the versions of ITSxpress and BBMap
- every pipeline step: whether this run ran it or kept what an earlier run into the same output
  folder had produced (see [Resuming a run](Pipeline-Usage#resuming-a-run)), and when, in how long
  and with which `qiime2-its` version its output was actually produced

If `report.pdf` is built, this becomes four pages near the front — Run information, Pipeline
parameters, Input sample files, and Installed QIIME2 plugins — before the diversity/composition
results. A report built from an older output folder that predates this (or one missing
`run_metadata.json` for any other reason) just skips those pages rather than failing.

A resumed run gets a fifth page, Pipeline steps, listing which steps it kept from an earlier run.
On such a report the Run information page (start, end, duration, command, `qiime2-its` version)
describes the last run only — which may have been a few seconds long — and Pipeline steps is where
to read how the results were actually produced. Every kept step was produced with the same inputs,
the same settings for that step and the same QIIME2 plugins as the last run; that is the condition
for keeping it.

## Samples without reads: negative controls

A sample does not have to have reads to be in a run. A negative control — an extraction blank, a
no-template PCR — typically has none, or a few that are primer dimers or stray contamination,
and so may a library that failed. Such a sample is kept wherever it runs out of reads:

- **no reads in its fastq files**: a warning before the run starts, and ITSxpress is not run on
  it;
- **no reads with an ITS region** (for paired-end data: not one pair that merges, which ITSxpress
  itself stops on): the ITS extraction step names it, "No reads left after ITS extraction";
- **none left by `--min-len`/`--max-len`**: likewise;
- **none left by DADA2** (see below).

It is then a row of zeros in [Reads after each step](#reads-after-each-step) and in the DADA2
read retention table, which is the record that the control was sequenced and came out clean, and
it is left out of the diversity analyses like any sample below `--sampling-depth`. A control that
does have reads at the end shows what they are in the genus-level composition chart.

Up to 0.5.0 the first of these was refused before the run started, and the second ended it.

What still stops a run, because it cannot be right: a paired-end sample with reads in one of its
two files only, and no sample at all with reads — in the input folder, or after ITS extraction
or read-length filtering (wrong `--taxa` or region, most often).

## A near-empty sample

A sample that DADA2 reduces to a zero-read row (its input was low enough that nothing survives
denoising/chimera removal) still exists in the metadata file, but is excluded from all of the
eligibility checks above via the sample-frequency export QIIME2 itself produces
(`sample-frequencies.qza`) — otherwise a metadata column that looks balanced on paper (e.g. 2
samples per site) can turn out to have an effectively-singleton group once the zero-read sample is
accounted for, which breaks `classify-samples`'s internal stratification even though the column
passed the simpler ≥2-per-group eligibility check.

## Turning it off

```bash
qiime2-its ... --skip-advanced-stats --skip-report
```
`--skip-advanced-stats` skips steps 1–4 above; `--skip-report` skips just the PDF (useful if you
want the group-significance/classifier artifacts but not the report, or vice versa).

Added to a command that already ran without them (see
[Resuming a run](Pipeline-Usage#resuming-a-run)), these flags skip the computation, not the results:
what the earlier run produced is kept as long as it is still valid for the new command, and the
report keeps showing it. Results the new command made out of date — group-significance tests after
a change of `--sampling-depth`, `report.pdf` after any change — are deleted rather than left behind,
since nothing will recompute them. Run again without the flag to get them back: only the missing
steps are computed.

## Output layout

```
<output>/
  alpha-group-significance-<metric>.qzv          # one per alpha metric tested
  beta-group-significance-<column>-<metric>.qzv  # one per (eligible column, distance metric)
  table-genus.qza, table-genus-relative.qza
  sample-classifier-<column>/                    # one per eligible, non-skipped column, with its
                                                   # predictions_export/ and test_targets_export/
  report_tables/                                  # every test result and curve in the report,
                                                   # as TSV (see above)
  logs/<step>.log                                 # complete output of each step that ran
  its_reads/, size_filtered/                      # the reads after ITS extraction / size
                                                   # filtering, as fastq (only with those steps)
  dada2_stats/, sample_frequencies/               # plain-text exports the report reads
  rep_seqs_export/dna-sequences.fasta             # plain-text FASTA the report reads for
                                                   # its sequence-length distribution
  biom_table/taxonomy.tsv                         # also the source of the report's
                                                   # classification-confidence distribution
  core-metrics-results/<metric>_vector_export/    # plain-text alpha diversity values
  core-metrics-results/<metric>_pcoa_export/      # plain-text PCoA exports the report reads
  core-metrics-results/<metric>_distance_export/  # plain-text distance-matrix exports: PERMANOVA
                                                   # and the report's UPGMA dendrograms
  run_metadata.json                              # QA/provenance record, see above
  pipeline_state.json                            # which steps are done -- what resuming reads
  report.pdf
```
