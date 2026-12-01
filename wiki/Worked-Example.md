# Worked example: a public SRA dataset, start to finish

Want to see what `qiime2-its` produces before installing anything? This page walks through a real,
production-scale run on public data -- 53 soil-fungi samples from NCBI BioProject
[PRJNA767765](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA767765) -- and publishes everything:
the scripts, the metadata, and the resulting report.

**[Open the full PDF report (40 pages)](https://github.com/duceppemo/QIIME2_ITS/blob/master/examples/PRJNA767765/report.pdf)** ·
[all the files](https://github.com/duceppemo/QIIME2_ITS/tree/master/examples/PRJNA767765)

## A look inside the report

| | |
|---|---|
| ![Alpha diversity boxplots](https://raw.githubusercontent.com/duceppemo/QIIME2_ITS/master/examples/PRJNA767765/screenshots/alpha_boxplots.png) | ![PCoA](https://raw.githubusercontent.com/duceppemo/QIIME2_ITS/master/examples/PRJNA767765/screenshots/pcoa.png) |
| **Alpha diversity** per group, one page for each metadata column that tested significant. | **PCoA** for Bray-Curtis and unweighted UniFrac. Colorblind-safe colors, plus marker shapes when a column has more groups than the palette has colors. |
| ![Sample clustering](https://raw.githubusercontent.com/duceppemo/QIIME2_ITS/master/examples/PRJNA767765/screenshots/dendrogram.png) | ![Genus composition](https://raw.githubusercontent.com/duceppemo/QIIME2_ITS/master/examples/PRJNA767765/screenshots/genus_composition.png) |
| **UPGMA sample clustering** from the same distance matrix, leaves colored like the PCoA. | **Genus-level composition** of every sample. |

![PERMANOVA table](https://raw.githubusercontent.com/duceppemo/QIIME2_ITS/master/examples/PRJNA767765/screenshots/permanova_table.png)

![Reads after each step](https://raw.githubusercontent.com/duceppemo/QIIME2_ITS/master/examples/PRJNA767765/screenshots/read_counts.png)

**Reads after each step**: how many reads each sample still has after ITS extraction and at every
DADA2 stage, so a sample that ends with few shows where it lost them.

The report also carries the run's full provenance (exact command, parameters, tool and plugin
versions, input files), DADA2 read retention per sample, sequence-length and
classification-confidence distributions, rarefaction curves and the sample-classifier results --
see [Advanced stats and the PDF report](Advanced-Stats-and-Report) for what each page means.

## The dataset

| | |
|---|---|
| Source | BioProject PRJNA767765 -- fungal ITS amplicons, Illumina MiSeq, paired-end |
| Samples | the 53 field samples from Poland and Iran (the BioProject's laboratory microcosm samples are left out) |
| Size | 106 fastq files, 3.3 GB |
| Metadata | country, environmental medium, local environment, collection date, elevation, replicate -- built from the samples' public BioSample records |
| Classifier | UNITE 2025-02-19, fungi, 99% clusters, no singletons |

## Reproduce it

Inside an activated QIIME2 environment with `qiime2-its` installed (`pip install qiime2-its`, see
[Installation](Installation)) and a clone of the repository for the scripts, from an empty working
folder with ~15 GB free:

```bash
EX=/path/to/QIIME2_ITS/examples/PRJNA767765

python3 $EX/01_fetch_metadata.py .   # optional: rebuilds metadata.tsv + download_manifest.tsv
bash $EX/02_download_reads.sh        # 3.3 GB from ENA into ./raw_reads, MD5-verified, resumable
bash $EX/03_train_classifier.sh      # UNITE classifier into ./classifier (slow; skip if you have one)
THREADS=40 PARALLEL=10 bash $EX/04_run_pipeline.sh   # -> ./output/report.pdf
```

The analysis itself is a single command, everything else left at its default:

```bash
qiime2-its \
    -i raw_reads -o output -m metadata.tsv -c classifier/unite-classifier.qza \
    -pe --extract-its2 --taxa Fungi -t 40 -p 10
```

The published run used `qiime2-its` 0.5.0 on QIIME2 2026.7 with 40 threads on a 64-core, 503 GB
workstation: **1 h 20 min** from start to finish, 36 min of it ITSxpress
([ten samples at a time](Pipeline-Usage#threads-and-parallel-samples--t-and--p), four threads
each). Of the 11.25 million read pairs downloaded, ITSxpress found an ITS2 region in 7.81 million,
and 6.07 million (53.9%) made it through DADA2 into the feature table. The taxonomy step
took 194 GB of memory with those 40 threads; see
[Memory: taxonomy classification](Pipeline-Usage#memory-taxonomy-classification) for what it takes
with fewer, and what the pipeline does when that much is not there. Everything random in it is
drawn with the default
[`--seed`](Pipeline-Usage#reproducibility---seed), 42.

| Script | What it does |
|---|---|
| [`01_fetch_metadata.py`](https://github.com/duceppemo/QIIME2_ITS/blob/master/examples/PRJNA767765/01_fetch_metadata.py) | Builds the QIIME2 metadata file and the download manifest from two public APIs (ENA file report, NCBI BioSample); standard library only. Its output is committed, so this step is optional -- it exists so nothing in the example is hand-made. |
| [`02_download_reads.sh`](https://github.com/duceppemo/QIIME2_ITS/blob/master/examples/PRJNA767765/02_download_reads.sh) | Downloads each run's fastq pair from ENA under the [Casava-style names](Metadata-and-FASTQ-Requirements) QIIME2 requires, checking every file against ENA's MD5. |
| [`03_train_classifier.sh`](https://github.com/duceppemo/QIIME2_ITS/blob/master/examples/PRJNA767765/03_train_classifier.sh) | Fetches UNITE with QIIME2's `rescript` plugin and trains the naive-Bayes classifier -- about 1 h 40 min, single-threaded (see also [Building a classifier](Building-a-Classifier)). |
| [`04_run_pipeline.sh`](https://github.com/duceppemo/QIIME2_ITS/blob/master/examples/PRJNA767765/04_run_pipeline.sh) | The `qiime2-its` command above. |

[`metadata.tsv`](https://github.com/duceppemo/QIIME2_ITS/blob/master/examples/PRJNA767765/metadata.tsv) is also a realistic template for your own metadata file.

## One disclosed edit

Before publishing, the user name, host name and the home-directory part of the program path were
blanked in the run's `run_metadata.json`, and the PDF was rebuilt from the same output folder
(`qiime2_its.report.build_report()`), so "Run by" reads "(not recorded)". Nothing else was changed.
You can do the same before sharing your own reports. (Call `build_report()` yourself for this:
running `qiime2-its` again would write a fresh `run_metadata.json` over your edit. And an output
folder written by 0.3.3 or older has to be re-run once first — its report was read out of QIIME2's
visualizations, which current versions no longer do, so `build_report()` warns and leaves the
statistics pages out.)

## Data and citation

The sequencing data belongs to its authors; the repository only holds scripts and metadata derived
from the public archive records. If you use it, cite the study registered on the BioProject:

> Okrasińska A. *et al.* (2022). Marginal lands and fungi -- linking the type of soil contamination
> with fungal community composition. *Environmental Microbiology*.
> <https://doi.org/10.1111/1462-2920.16007>

UNITE is distributed under CC BY-SA 4.0 -- see <https://unite.ut.ee/cite.php>.
