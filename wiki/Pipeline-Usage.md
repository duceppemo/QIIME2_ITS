# Pipeline usage — `qiime2-its`

Don't forget to activate your QIIME2 environment first. See
[Metadata and fastq naming requirements](Metadata-and-FASTQ-Requirements) before your first run.

```
usage: qiime2-its [-h] [-q rachis-qiime2-2026.7] -i /input_folder/ -o
                  /output_folder/ -m qiime2_metadata.tsv -c
                  unite_classifier_qiime2.qza [-t 4] [-p 1]
                  [--classifier-jobs N] [-rc] [--min-len MIN_LEN]
                  [--max-len MAX_LEN] [--seed 42] [--restart] (-se | -pe)
                  [--extract-its1 | --extract-its2] [--taxa Fungi]
                  [--max-ee 2.0] [--max-ee-r 2.0] [--trunc-q 2]
                  [--pooling-method {independent,pseudo}]
                  [--chimera-method {consensus,none}]
                  [--min-fold-parent-over-abundance 1.0] [--allow-one-off]
                  [--n-reads-learn 1000000] [--sampling-depth 1000]
                  [--max-rarefaction-depth 4000] [--skip-advanced-stats]
                  [--skip-report] [--report-metadata-column COLUMN]
                  [--version]
```

## Core options

| Flag | Description |
|---|---|
| `-q`, `--qiime2` | No longer needed. The pipeline runs in, and records, whichever QIIME2 conda environment is active. Still accepted so existing commands keep working; a name other than the active environment only prints a warning. |
| `-i`, `--input` | Input folder with the fastq reads. Mandatory. |
| `-o`, `--output` | Output folder for QIIME2 files. Mandatory. |
| `-m`, `--metadata` | Validated QIIME2 metadata file. Mandatory. |
| `-c`, `--classifier` | Classifier `.qza` — see [Building a classifier](Building-a-Classifier). Mandatory. |
| `-t`, `--threads` | Number of CPUs. Default 4. |
| `-p`, `--parallel-processes` | Samples to process in parallel (e.g. 16 threads / 4 processes = 4 threads/sample). Default 1. ITS extraction gains most from it — see [Threads and parallel samples](#threads-and-parallel-samples--t-and--p). |
| `--classifier-jobs` | Worker processes for taxonomy classification. Default: as many as `-t`, or fewer if that many would not fit in memory — see [Memory: taxonomy classification](#memory-taxonomy-classification). |
| `-rc`, `--reverse_complement` | Reads are in reverse complement (e.g. sequenced 5.8S to 18S). |
| `--min-len` / `--max-len` | Read-length filtering (needs `bbduk.sh` — see [Installation](Installation)). Default 0 (off). |
| `-se` / `-pe` | Single-end or paired-end. Exactly one required. |
| `--extract-its1` / `--extract-its2` | Extract ITS1 or ITS2 with ITSxpress. At most one. Both optional — omit both to run the pipeline on a non-ITS marker (16S/18S/etc.) with a matching classifier, see [Building a classifier](Building-a-Classifier#other-databases-not-for-its). |
| `--taxa` | Taxon for ITSxpress. Default `Fungi`. Full list: `qiime2-its --help`. |
| `--seed` | Seed for everything random that the report shows — see [Reproducibility](#reproducibility---seed). Default 42. |
| `--restart` | Redo every step instead of resuming — see [Resuming a run](#resuming-a-run). |

## Resuming a run

Running `qiime2-its` into an output folder that already holds the results of an earlier run resumes
it. There is nothing to ask for: run the same command again after a crash, a full disk or a killed
job and it picks up at the step that didn't finish. Change something and only what depends on it is
redone:

| What changed | What is redone |
|---|---|
| Nothing | Nothing — only `run_metadata.json` and `report.pdf` are rewritten. |
| `-t`, `-p`, `-q`, the path of an input, `--report-metadata-column` | Nothing: none of these change a result. |
| `--max-rarefaction-depth` | The rarefaction plot and the report's rarefaction curve. |
| `--sampling-depth` | Core diversity, and the group-significance tests and ordination exports computed from it. |
| `--seed` | Core diversity and what is computed from it, the sample classifiers, the report's PERMANOVA. |
| The classifier | Taxonomy, the BIOM table with taxonomy, the bar plot, the genus-level table (and the report's rarefaction curve, which reads that BIOM table: a second's work). |
| The metadata file | Everything that reads it: the feature-table summary, core diversity, rarefaction, the bar plot, group significance, sample classifiers. Not DADA2, the phylogeny or the taxonomy. |
| A DADA2 option | DADA2 and everything after it; the import (and ITS extraction, size filtering) is kept. |
| `--extract-its1/2`, `--taxa`, `--min-len`, `--max-len`, `-rc`, `-se`/`-pe` | From that step on. |
| A fastq file (edited, added, removed, renamed) | Everything. |
| The installed QIIME2 release or plugins | Everything, so that one output folder never mixes two releases' results. |

How it decides:

- **Input files are compared by content**, not by name or date. A fastq, metadata or classifier file
  that was only moved, copied or touched is unchanged; an edited one is not. (Files are hashed on
  the first run; later runs re-read only those whose size or modification time changed.)
- **A step that is redone takes everything after it along**, even if those later steps' own settings
  are unchanged. A redone step is not assumed to reproduce its earlier output: QIIME2 gives every
  artifact it writes a new identity, which whatever is computed from it records as its origin.
- **A deleted output counts as not done.** Delete `taxonomy.qza` and the taxonomy, and what depends
  on it, is redone. This includes large intermediates (`its_reads/`, `size_filtered/`,
  `demux-seqs.qza`, ...): delete them only once you no longer intend to resume.
- **Nothing out of date is left in the output folder.** The report is built from what the folder
  holds, and would otherwise present leftovers of other settings as this run's results. So:
  - `--skip-advanced-stats` and `--skip-report` skip the *computation*. Results of an earlier run
    that are still valid are kept (and the report shows them); those the new command made stale
    are deleted, since nothing will recompute them.
  - Intermediates of a step the new command no longer has at all are deleted: `its_reads/` when
    ITS extraction is dropped, `size_filtered/`, `rc_reads/`.
- **The report is rebuilt on every run**, including after upgrading `qiime2-its`. Upgrading by itself
  redoes no other step, unless a release changed how one is run (its notes then say so).

Each step prints either `...` when it runs (with the reason, if it is being redone) or
`already done, kept.` The record is `<output>/pipeline_state.json`; `--restart` ignores it and redoes
everything, and so does deleting it. An output folder written by `qiime2-its` 0.3.3 or older has no
such record: the first run into it redoes every step. One written by 0.4.1 or older with ITS
extraction or size filtering is redone from that step on: those steps are run differently since
(next section), and their old intermediates (`raw-demux-seqs.qza`, `its-demux-seqs.qza`,
`exported_reads/`) are removed.

A resumed run's `run_metadata.json` and report say so: see
[QA / provenance](Advanced-Stats-and-Report#qa--provenance).

## Threads and parallel samples: `-t` and `-p`

`-t` is the number of CPUs the run may use, `-p` how many samples are worked on at the same time
in the steps that take the samples one by one: ITS extraction, the clean-up after it, read-length
filtering and `-rc`. Each of those samples gets `-t`/`-p` threads. The other steps (DADA2,
phylogeny, taxonomy, ...) use `-t` whatever `-p` is -- except that taxonomy classification uses
fewer workers when `-t` of them would not fit in memory (see
[Memory: taxonomy classification](#memory-taxonomy-classification)).

For ITS extraction the choice matters a great deal. ITSxpress searches every sample for the
flanks of the ITS region with HMMER, which makes little of many threads on one sample. Measured
on a 157,000-pair sample, and on the 53 samples (3.3 GB) of the [worked example](Worked-Example)
with 40 CPUs:

| One sample, threads | 1 | 4 | 40 |
|---|---|---|---|
| Time | 14 min 20 s | 4 min 53 s | 2 min 44 s |

| 53 samples on 40 CPUs | ITS extraction | Whole run |
|---|---|---|
| One sample at a time, 40 threads each (what 0.4.1 and older did, whatever `-p`) | 2 h 33 min | 3 h 24 min |
| `-p 10`: ten at a time, 4 threads each | 34 min | 1 h 22 min |

So give `-p` a value: a quarter of `-t` is a good start, more if memory allows -- the 157,000-pair
sample took a little over 1 GB while being extracted. The largest samples are started first, and
the trimmed reads are the same whatever `-t` and `-p` are (compared byte for byte on those 53
samples), so neither changes a result or makes a resumed run redo anything.

Up to 0.4.1 ITSxpress was run as a QIIME2 plugin, on all samples in one call; it is now run as the
standalone `itsxpress` command on each sample's fastq files, and the reads are imported into
QIIME2 once, after it (which also spares an import and an export, eight minutes of the run above). The trimmed (and size-filtered) reads are in `<output>/its_reads/`
(`size_filtered/`); `raw-demux-seqs.qza` and `its-demux-seqs.qza` are no longer written.

## Reproducibility: `--seed`

Three things in the pipeline are random: the rarefaction to `--sampling-depth` that every diversity
metric is computed from, the sample classifiers (train/test split and random forest), and the
permutations behind PERMANOVA's p-values. All three take `--seed` (default 42), so the same command
on the same data gives the same diversity values, test results and classifier accuracies again —
checked by redoing those steps and comparing the report's tables byte for byte. Run again with
another seed to see how much a result depends on the draw; a conclusion that changes with the seed
was not a conclusion.

One thing no seed covers: the phylogenetic tree. FastTree, run on several threads, does not build
the same tree twice from the same alignment, so two complete runs of the same command agree on
everything computed without the tree -- the feature table, the taxonomy, observed features,
Shannon, evenness, Bray-Curtis and their tests, the sample classifiers -- and differ slightly in
what is computed with it: Faith's PD, UniFrac and their tests. On the worked example, run twice,
those test statistics differed in the first or second decimal (unweighted UniFrac PERMANOVA
pseudo-F 2.42 and 2.43 for one column, 2.91 and 2.80 for another) and no result changed sides. A
*resumed* run keeps its tree, and with it every one of those values.
The seed is recorded with the other parameters in `run_metadata.json` and in the report.

This needs a QIIME2 whose `core-metrics-phylogenetic` has `--p-random-seed` and whose
`classify-samples` has `--p-random-state` (2026.7 has both). A new run checks for them before doing
anything else, rather than failing at the diversity step after DADA2 has finished.

Two of QIIME2's *visualizations* are not covered, because the QIIME2 actions behind them accept no
seed (as of 2026.7): the curves in `alpha-rarefaction.qzv` and the p-values in
`beta-group-significance-*.qzv` still vary from run to run, in the second or third decimal. The
report does not read either of them — see
[where the report's numbers come from](Advanced-Stats-and-Report#where-the-reports-numbers-come-from).

## Memory: taxonomy classification

Taxonomy classification is the one step whose memory grows with the thread count. The classifier is
loaded once and shared, and each worker process then makes working copies of its own. Measured with
a full UNITE classifier (11.9 GB once unpacked; the `.qza` is 0.2 GB) and the 8752 sequences of the
[worked example](Worked-Example):

| Workers | 1 | 2 | 8 | 20 | 40 |
|---|---|---|---|---|---|
| Peak memory | 51 GB | 60 GB | 75 GB | 133 GB | 191–230 GB |
| Time for the step | 6 min 21 s | 4 min 17 s | 3 min 39 s | 2 min 58 s | 3 min 10 s |

More workers buy little time here -- loading the classifier is most of it -- and cost a lot of
memory. Up to 0.4.1 the step always used as many workers as `-t`, and on a machine with many cores
and less memory to match it was killed, after the hours of ITSxpress and DADA2 before it.

Later versions estimate, from the size of the classifier and the number of sequences, how much
memory the `-t` workers would need, compare it with what is available when the step starts, and
use fewer workers if they would not fit -- only for this step. The run says so when it does:

```
Taxonomy classification: 9 workers instead of the 40 that -t allows. With this classifier 40
workers are estimated to need 293 GB of memory; 128 GB is available, of which 115 GB is counted
on, and 9 workers are estimated at 110 GB. --classifier-jobs sets the number yourself.
```

- The estimate is fitted to the measurements above and errs on the high side (10 to 40% over them),
  and only nine tenths of the available memory are counted on. If you know your machine can take
  more, `--classifier-jobs N` uses exactly `N` workers and skips the estimate.
- "Available" is what Linux reports as available (free memory plus the file cache it can give
  back), or what is left under the memory limit of the container or batch job the run is in
  (cgroup v1 or v2, `memory.high` included), whichever is less. Elsewhere than Linux nothing is
  estimated and `-t` workers are used.
- QIIME2 unpacks the classifier into the temporary folder to read it (11.9 GB here). Where that
  folder is kept in memory -- `/tmp` is a tmpfs on Fedora, Debian 13 and many cluster nodes -- the
  estimate counts it; pointing `TMPDIR` at a disk saves that much memory.
- If no number of workers is estimated to fit, the step still runs, with the number that needs
  least (usually one), and the note says it may run out of memory: a full UNITE classifier needs
  about 50 GB however it is run. What a classifier takes grows with the number of taxa it was
  trained on, so on a smaller machine the way out is a classifier
  [built](Building-a-Classifier) from fewer of them.
- The estimate assumes a naive-Bayes classifier with q2-feature-classifier's default settings --
  what the `qiime2-its-train-*` commands build. For another kind of classifier it can be far off;
  set `--classifier-jobs` yourself.
- The number of workers a run used is in `logs/taxonomy.log`: the note above, when there was one,
  and `--p-n-jobs` on the command line under it. `run_metadata.json` and the report record what
  was asked for (`threads`, `classifier-jobs`), not what the estimate made of it.

## Logs

Every step that runs writes its complete output — the commands it ran, everything QIIME2, ITSxpress,
`biom` and BBDuk printed, and the error if it failed — to `<output>/logs/<step>.log`, while still
printing it as before. When a step fails, the last line on the terminal names its log file: that
file is what to read, and what to attach to a bug report. A step that is kept on a later run keeps
the log of the run that produced it; the log of a step the command no longer has is removed with
that step's outputs. Only the pipeline's own step logs are ever removed: a file of yours in `logs/`
(the run's whole output, say) is left alone.

## DADA2 denoising

QIIME2's DADA2 defaults are tuned for Illumina data. For noisier single-end platforms (e.g.
IonTorrent), consider raising `--max-ee` and passing `--allow-one-off`: their higher per-base error
rate means more real reads get discarded by the default max-expected-errors threshold, and
homopolymer-driven indels get miscalled as one-off bimeras by the default chimera search.

| Flag | Description |
|---|---|
| `--max-ee` | Max expected errors (forward read, for paired-end) before a read is discarded. Default 2.0. |
| `--max-ee-r` | Max expected errors for the reverse read (paired-end only). Defaults to `--max-ee`. |
| `--trunc-q` | Truncate reads at the first quality score at or below this value. Default 2. |
| `--pooling-method` | `independent` or `pseudo`. Default `independent`. |
| `--chimera-method` | `consensus` or `none`. Default `consensus`. |
| `--min-fold-parent-over-abundance` | Chimera parent abundance fold-change threshold. Default 1.0. |
| `--allow-one-off` | Also flag one-mismatch/indel-from-exact bimeras as chimeric. Off by default. |
| `--n-reads-learn` | Minimum reads used to train the DADA2 error model. Default 1000000 (lower for faster runs on small datasets). |

### Recommended starting point for IonTorrent (single-end) data

IonTorrent's per-base error profile is dominated by homopolymer indels rather than Illumina-style
substitutions, so the Illumina-tuned defaults above throw away a lot of otherwise-good reads and
over-call chimeras. A reasonable starting point, and the one this pipeline's own
[validation suite](Validation-Suite) uses against real single-end data:

```bash
qiime2-its \
    -i /input_folder/ -o /output_folder/ \
    -m qiime2_metadata.tsv -c classifier.qza \
    -se --extract-its2 --taxa Fungi \
    --max-ee 4 --allow-one-off
```

- **`--max-ee 4`** (up from the default 2.0): IonTorrent's higher raw error rate means the default
  threshold discards a large fraction of otherwise-usable reads before denoising ever sees them.
  Treat 4 as a starting point, not a universal value — check the `stats.qzv` (or
  `dada2_stats/stats.tsv`) retention numbers after a first run and raise further if too many reads
  are being dropped at the filtering step specifically (as opposed to the denoising/chimera steps).
- **`--allow-one-off`**: without it, a true ASV that differs from a more abundant parent by exactly
  one homopolymer-length indel — routine on IonTorrent — is *not* checked as a one-off bimera and so
  is more likely to survive as a spurious extra ASV. Turning it on makes the chimera search also
  flag those one-mismatch/indel bimeras, trading a little sensitivity for a lot fewer homopolymer-
  indel artifacts being called as real variants.
- Leave `--trunc-q`, `--pooling-method`, `--chimera-method`, and
  `--min-fold-parent-over-abundance` at their defaults unless you have a specific reason: they're not
  platform-specific in the same way.
- There is no length-truncation flag for single-end data in this pipeline (`qiime dada2
  denoise-single` truncates by position, and IonTorrent read lengths are naturally variable, so
  truncating by position is generally the wrong tool here). Use `--min-len`/`--max-len` instead if
  you need to filter by read length — see the table above.

### IonTorrent-specific DADA2 options that QIIME2 does not expose

Standalone DADA2 (the R package) has two additional options, set via `setDadaOpt()`, that its own
["Big Data: Pyrosequencing"](https://benjjneb.github.io/dada2/bigdata_paired.html) workflow
specifically recommends for 454/IonTorrent data:

- `HOMOPOLYMER_GAP_PENALTY` — a separate, more lenient gap penalty specifically for homopolymer
  gaps during alignment (DADA2's tutorial suggests `-1`).
- `BAND_SIZE` — widens the alignment band used when comparing reads (DADA2's tutorial suggests `32`),
  needed because IonTorrent's indel-driven errors shift alignments further than Illumina's
  substitution-driven ones.

**`qiime dada2 denoise-single`/`denoise-paired` do not expose either option** (confirmed against
`qiime dada2 denoise-single --help` in `rachis-qiime2-2026.7`) — QIIME2's q2-dada2 plugin only
surfaces the parameter subset listed in the table above, and neither
`--p-homopolymer-gap-penalty` nor `--p-band-size` (or any equivalent) exists as a CLI flag. There is
no workaround within this pipeline or within `qiime dada2` itself; getting that level of control
means running DADA2's R package directly outside QIIME2 (`setDadaOpt(HOMOPOLYMER_GAP_PENALTY=-1,
BAND_SIZE=32)` before `dada()`) and importing the resulting ASV table back into QIIME2, which is
outside what this pipeline automates. In practice, `--max-ee`/`--allow-one-off` recover most of the
same benefit for typical ITS-amplicon-scale datasets; reach for the R package directly only if you
still see excess homopolymer-driven spurious ASVs after tuning those.

## Diversity analysis

| Flag | Description |
|---|---|
| `--sampling-depth` | Rarefaction depth for `core-metrics-phylogenetic`. Samples with fewer reads are excluded. Default 1000 — lower this for small/pilot datasets. |
| `--max-rarefaction-depth` | Maximum depth for the alpha-rarefaction plot and the report's rarefaction curve. Default 4000. |

## Advanced stats and report

Runs by default after the core pipeline — see [Advanced stats and the PDF report](Advanced-Stats-and-Report)
for what these actually produce.

| Flag | Description |
|---|---|
| `--skip-advanced-stats` | Skip group-significance tests, taxonomy collapse, and sample classification. |
| `--skip-report` | Skip building the PDF summary report. |
| `--report-metadata-column` | Categorical column always shown in the report's alpha/beta plots, even if not itself significant. Defaults to the first eligible (≥2 distinct values, ≥2 samples in at least two of them) column. Any other eligible column with a statistically significant result (p < 0.05) also gets its own plots. Group-significance/classification still run against every eligible column regardless of this choice. |

## `qiime2-its-rc`

Reverse-complements every fastq file (gzipped or not) found recursively under an input folder:
```
usage: qiime2-its-rc [-h] -i /input_folder/ -o /modified_fastq/ [-t N]
                     [--version]
```
The output folder must be different from, and not inside, the input folder. `-t` defaults to every
CPU the machine has.

Next: [Advanced stats and the PDF report](Advanced-Stats-and-Report).
