# Validation run: 2026-11-30

- **QIIME2**: `rachis-qiime2-2026.7` (q2cli 2026.7.0)
- **ITSxpress**: 2.2.0 (via the `qiime itsxpress` plugin)
- **qiime2-its**: commit `0b870fc`, released as 0.4.0 (the run's own records still say 0.3.3: the
  version was bumped after it)
- **Result**: all 10 steps (2 classifier trainings, 6 pipeline runs, 2 resumed runs) completed, and
  all 36 output checks passed (`output_checks.log`). `--with-unite` was not run.

## Why this run exists

0.4.0 changes how a run executes, which the mocked unit tests cannot vouch for against a real QIIME2:

- **`--seed`** is passed to `core-metrics-phylogenetic` (`--p-random-seed`) and `classify-samples`
  (`--p-random-state`). Every scenario ran with the default, 42; QIIME2 2026.7 accepts both options,
  and the check a new output folder makes for them up front passed.
- **The report is built from `report_tables/*.tsv`**, computed from exported artifacts, not read out
  of the `.qzv` files. All six scenarios' reports were built this way.
- **Every step writes `logs/<step>.log`**, through a tee of the process's own output.
- **A run resumes.** The steps of all six scenarios went through the resumable step runner.
- **`-q` is optional.** The script still passes it, which exercises the "still accepted" path.

## New checks in the suite

For `multi_sample_advanced_stats`:

- each of the five report tables exists and has at least one row of results;
- a step's log holds both the command it ran and that command's output;
- `multi_sample_resume`: the identical command, run again into the same folder, runs no step again
  (27 steps "already done, kept"; only `run_metadata.json` and `report.pdf` are rewritten);
- `multi_sample_resume_changed`: with a different `--max-rarefaction-depth`, the only steps run are the
  rarefaction plot and the report's rarefaction curve.

## What the numbers of this run can and cannot show

The bundled multi-sample data is six samples of 2 to 60 read pairs, four of which reach the sampling
depth. It shows that every table is produced and read back; it is far too small for the statistics
in them to mean anything (PERMANOVA p = 1.0 for three of the four columns, a sample classifier
tested on two samples). Agreement of these tests with QIIME2's own -- identical Kruskal-Wallis H and
p, identical PERMANOVA pseudo-F, identical classifier accuracy -- was checked separately on real
runs before the release, and is described in the wiki ("Where the report's numbers come from").

## Nothing found

No failure, and no check that had to be relaxed. Logs in this directory are from this run, written to
the default `validation/output/`.
