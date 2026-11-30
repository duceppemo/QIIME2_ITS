<p align="center">
  <img src="https://raw.githubusercontent.com/duceppemo/QIIME2_ITS/master/docs/QIIME2_ITS_logo.png" alt="QIIME2_ITS logo" width="320">
</p>

# QIIME2_ITS wiki

QIIME2 pipeline for single-end (IonTorrent) and paired-end (Illumina) ITS metabarcoding data. Uses
the `qiime itsxpress` plugin to extract the ITS1/ITS2 region and DADA2 for denoising, then runs
phylogeny, diversity, taxonomic classification, and (by default) diversity/composition/classifier
statistics and a PDF summary report.

## The pipeline at a glance

![What qiime2-its does: inputs, optional read preparation, core analysis, advanced statistics, outputs](https://raw.githubusercontent.com/duceppemo/QIIME2_ITS/master/docs/pipeline_flowchart.svg)

Dashed boxes are optional steps. A run can be [resumed](Pipeline-Usage#resuming-a-run): finished
steps are kept, and only what a change affects is redone. Details of each stage:
[Pipeline usage](Pipeline-Usage), [Advanced stats and the PDF report](Advanced-Stats-and-Report).

## Where to find what

The [README](https://github.com/duceppemo/QIIME2_ITS#readme) covers a quick install and a minimal
run. Everything else lives here:

- **[Installation](Installation)** — full QIIME2 + ITSxpress + BBMap setup
- **[Building a classifier](Building-a-Classifier)** — UNITE, NCBI, or your own fasta file
- **[Pipeline usage](Pipeline-Usage)** — the full `qiime2-its` flag reference
- **[Metadata and fastq naming requirements](Metadata-and-FASTQ-Requirements)** — the Casava
  naming scheme, common gotchas
- **[Advanced stats and the PDF report](Advanced-Stats-and-Report)** — group-significance tests,
  genus-level composition, sample classification, `report.pdf`
- **[Worked example](Worked-Example)** — a real 53-sample public dataset from SRA accession to PDF
  report: every script, the metadata, and the report itself to look at before you try it
- **[Validation suite](Validation-Suite)** — the real-data validation suite and its audit trail
- **[Development](Development)** — running the unit tests, project layout
- **[Troubleshooting / FAQ](Troubleshooting-FAQ)**

Issues and pull requests: https://github.com/duceppemo/QIIME2_ITS
