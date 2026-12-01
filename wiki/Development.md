# Development

```bash
git clone https://github.com/duceppemo/QIIME2_ITS
cd QIIME2_ITS
pip install -e '.[dev]'
pytest -v
```

All unit tests mock external tool invocations (`qiime`, `biom`, `bbduk.sh`, etc.), so they run with
a plain Python interpreter — no QIIME2 installation required. CI runs them on every push (see
`.github/workflows/tests.yml`).

## Releasing

1. Bump the version in `pyproject.toml`, `src/qiime2_its/_version.py` and `CITATION.cff` (plus its
   `date-released`); run the tests; commit and push.
2. Tag and push the tag: `git tag -a vX.Y.Z -m "qiime2-its X.Y.Z" && git push origin vX.Y.Z`.
   That triggers `.github/workflows/publish.yml`, which builds the package, checks that the tag
   matches the version in `pyproject.toml`, installs the wheel, and publishes it to PyPI through
   [trusted publishing](https://docs.pypi.org/trusted-publishers/) (OIDC from the `pypi` GitHub
   environment, restricted to `v*` tags -- no API token is stored anywhere).
3. Create the GitHub release (`gh release create vX.Y.Z --title vX.Y.Z --notes-file ...`).
4. `scripts/sync_wiki.sh`.

To test the publish workflow without publishing, run it manually from the Actions tab
(`workflow_dispatch`): the build/check/install steps run, the publish job is skipped.

## Project layout

```
src/qiime2_its/
  cli/                  pipeline.py (Settings: what a run is configured with; Pipeline: runs it),
                        fastq_rc.py, train_unite.py, train_ncbi.py, train_fasta.py
  fastq_utils.py         fastq listing/parsing/cleaning (pure Python)
  env_checks.py           conda-env/CPU/executable sanity checks
  qiime_wrapper.py         `qiime ...` subprocess command builders
  biom_utils.py            `biom ...` subprocess command builders + taxonomy-in-BIOM merging
  itsxpress_wrapper.py     standalone `itsxpress`, one sample per process, several at a time
  size_filter.py           bbduk.sh command builders
  taxonomy.py              NCBI taxdump parsing + lineage-string construction
  downloader.py            generic download + tar.gz extraction
  metadata_utils.py        QIIME2 metadata TSV parsing, column eligibility
  provenance.py            run-provenance/QA metadata (run_metadata.json)
  resume.py                which steps are already done and still valid (pipeline_state.json)
  steplog.py               per-step log files (logs/<step>.log)
  stats.py                 the report's tests and curves, from plain data (no QIIME2)
  report_tables.py         writes/reads report_tables/*.tsv, the numbers behind the report
  report_data.py           parses plain-text exports of QIIME2 artifacts into plain data structures
  report.py                assembles report.pdf from report_tables.py's and report_data.py's output
  timing.py                compact elapsed-time formatting ("1d2h3m4s")
tests/                    unit tests, one file per module above
validation/                real-data end-to-end validation (see Validation-Suite)
```

The wrapper modules (`qiime_wrapper.py`, `itsxpress_wrapper.py`, `biom_utils.py`, `size_filter.py`)
each build one external-tool command per function, run it with `subprocess.run` and fail the step
if it exits non-zero (`size_filter.py` also captures BBDuk's report for the step's log). Their tests
mock `subprocess.run` and assert the constructed argv — this catches *our* bugs, not whether the
installed QIIME2 version still accepts that command; that's what the
[validation suite](Validation-Suite) is for.

## Editing this wiki

The GitHub wiki you're reading is a separate git repo
(`github.com/duceppemo/QIIME2_ITS.wiki.git`) that GitHub maintains alongside this one, but its
source of truth is `wiki/*.md` in *this* repo, not that repo directly — that way wiki changes go
through the same review/diff/history as code changes instead of being editable, unreviewed, straight
from the GitHub web UI. To change a page: edit the file under `wiki/`, commit it here as usual, then
run `scripts/sync_wiki.sh` to push the current contents of `wiki/` live to the GitHub wiki (it clones
the wiki repo to a temp dir, mirrors `wiki/*.md` onto it, and pushes — nothing to set up beforehand).

The flowchart on the Home page is `docs/pipeline_flowchart.svg`, drawn by
`scripts/make_flowchart.py`: edit the stages in the script and run it again when the pipeline's
steps change, rather than editing the SVG by hand.

## Migrating from the pre-0.2 flat scripts

Versions before 0.2 shipped as standalone scripts (`python qiime2_its.py ...`). As of 0.2, this is
an installable package with console-script entry points instead: `qiime2-its`, `qiime2-its-rc`,
`qiime2-its-train-unite`, `qiime2-its-train-ncbi`, and `qiime2-its-train-fasta` (`pip install -e .`
from the repository root, inside your QIIME2 conda environment). Command-line flags are otherwise
unchanged. ITS extraction went through the `qiime itsxpress` plugin from 0.2 to 0.4.1, and has
since gone back to the standalone `itsxpress` command of the same package (ITSxpress 2.x), which
lets several samples be trimmed at once — install it with
`conda install -c bioconda -c conda-forge itsxpress` inside your QIIME2 environment.
