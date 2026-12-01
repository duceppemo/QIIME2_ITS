# Validation run: 2026-12-01

- **QIIME2**: `rachis-qiime2-2026.7` (q2cli 2026.7.0)
- **ITSxpress**: 2.2.0 (the standalone `itsxpress` command, no longer the `qiime itsxpress` plugin)
- **qiime2-its**: commit `0ae1430`, on top of 0.4.1 (`d4ff321`); the run's own records
  say 0.4.1, the version not having been bumped yet
- **Result**: all 10 steps (2 classifier trainings, 6 pipeline runs, 2 resumed runs) completed, and
  all 38 output checks passed (`output_checks.log`). `--with-unite` was not run.

## Why this run exists

The way reads get from the fastq files into QIIME2 changed, which the mocked unit tests cannot
vouch for against the real tools:

- **ITS extraction runs the standalone `itsxpress`**, one process per sample and `-p` samples at a
  time, on the input fastq files. It used to be one call of the `qiime itsxpress` plugin on the
  imported reads. Five of the six scenarios extract ITS2 (three paired-end, two single-end).
- **The reads are imported once**, after ITS extraction and size filtering. `import_raw` and
  `export_reads` are no longer steps; BBDuk reads fastq files directly.
- **Reads are counted after each step** into `report_tables/read_counts.tsv`, and the report has a
  "Reads after each step" page built from it and from DADA2's stats.
- **The ITSxpress version is recorded** in `run_metadata.json` (2.2.0 in every scenario).

## New checks in the suite

For `multi_sample_advanced_stats`:

- `report_tables/read_counts.tsv` exists and has at least one row (with the five tables already
  checked);
- the ITS extraction log holds the `itsxpress` command of a sample and what ITSxpress printed.

The resume checks still hold with the new steps: the identical command again runs no step (26
"already done, kept"), and a changed `--max-rarefaction-depth` only the rarefaction plot and the
report's rarefaction curve.

## Compared with the plugin, outside the suite

The suite checks that outputs exist and are sane, not that they are the same as before. That was
compared separately, with the working copy of the previous run's output (0.4.0, plugin) kept aside:

| Scenario | ITS-trimmed reads | Size-filtered reads | DADA2 stats, feature table, taxonomy |
|---|---|---|---|
| `paired_end` | 4 files identical | | identical |
| `single_end` | 2 files identical | | identical |
| `paired_end_size_filter` | 4 files identical | 4 files identical | identical |
| `single_end_reverse_complement` | (no ITS extraction) | | identical |

And on the 53-sample worked example (PRJNA767765), `-t 40 -p 10`, against the published 0.4.0 run:

- the standalone command's 106 trimmed files are byte-identical to the plugin's;
- DADA2 stats, representative sequences, feature table with taxonomy, sample frequencies,
  rarefaction curves and sample-classifier accuracies are identical;
- Faith's PD, unweighted UniFrac and the tests on them differ slightly: the alignments are
  identical, the trees are not. FastTree on 40 threads does not build the same tree twice. This is
  true of any two complete runs and has nothing to do with ITSxpress; it is now said in the wiki
  ("Reproducibility");
- ITS extraction took 34 min instead of 2 h 33 min, the whole run 1 h 22 min instead of 3 h 24 min.

## Nothing found

No failure, and no check that had to be relaxed. Logs in this directory are from this run, written
to the default `validation/output/`.
