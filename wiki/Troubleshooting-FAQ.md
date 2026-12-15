# Troubleshooting / FAQ

**"File name must be as is..." but my fastq files look right to me.**
Check for an underscore *inside* the sample identifier itself, e.g. `siteA_rep1_S1_L001_R1_001.fastq.gz`.
The naming scheme splits on every underscore and needs exactly 5 fields — use a hyphen instead
(`siteA-rep1_...`). See [Metadata and fastq naming requirements](Metadata-and-FASTQ-Requirements).

**"bbduk.sh not found on PATH."**
`--min-len`/`--max-len` need BBTools/BBMap, which the QIIME2 environment file does not install.
[Installation](Installation)'s setup command installs it alongside ITSxpress; if you skipped that
or set up your environment another way: `conda install -c bioconda -c conda-forge bbmap`.

**"itsxpress not found on PATH."**
`--extract-its1`/`--extract-its2` need ITSxpress, which the QIIME2 environment file does not
install: `conda install -c bioconda -c conda-forge itsxpress` inside your QIIME2 environment (see
[Installation](Installation)). The pipeline runs it as the standalone `itsxpress` command;
`itsxpress --version` should answer.

**ITS extraction takes hours.**
It is the slowest step of most runs, and how long it takes depends on `-p` far more than on `-t`:
53 samples took 2 h 33 min one at a time on 40 threads, 34 min ten at a time on 4 threads each.
Pass `-p` (a quarter of `-t` is a good start) -- see
[Threads and parallel samples](Pipeline-Usage#threads-and-parallel-samples--t-and--p). Versions up
to 0.4.1 extracted one sample at a time whatever `-p` was.

**A sample ends up with very few reads.**
The report's [Reads after each step](Advanced-Stats-and-Report#reads-after-each-step) page shows
at which step each sample lost them.

**A negative control (or any sample with no reads, or none with an ITS region) stops the run.**
From 0.5.1 such a sample is kept and goes through the run with 0 reads. Up to 0.5.0, a
sample whose fastq files hold no read was refused before the run started ("The following
sample(s) have an empty (zero-read) fastq file"), and a paired-end sample of which no read pair
merges — a blank's handful of primer dimers — ended the ITS extraction, and the run, with
`hmmsearch`'s `Sequence file .../rep.fa is empty or misformatted`. On those versions, take the
sample out of the input folder and the metadata file. See
[Samples without reads](Advanced-Stats-and-Report#samples-without-reads-negative-controls).

**"No sample has a read left after ITS extraction: nothing to import."**
ITSxpress found the region in no read of any sample: the wrong `--taxa`, `--extract-its1` for
ITS2 amplicons (or the reverse), single-end reads too short to reach both ends of the region, or
reads that need [`-rc`](Pipeline-Usage). `<output>/logs/extract_its.log` has what ITSxpress said
for each sample.

**"These fastq files are zero bytes long, which QIIME2 does not import as a gzip file."**
A file made with `touch` to stand for a sample without reads. QIIME2 wants a gzip file, even of
nothing: `gzip -c /dev/null > the_file.fastq.gz`. (Only asked of runs with no ITS extraction,
read-length filtering or `-rc`: those steps write files of their own.)

**UNITE download fails / the old `-u <url>` example doesn't work anymore.**
UNITE's site now gates release files behind DOI/PlutoF landing pages with no stable direct-download
URL. Use `qiime rescript get-unite-data` instead — see [Building a classifier](Building-a-Classifier).

**Everything classifies as "unidentified" (or stops at Kingdom/Phylum).**
This is very likely a real result, not a bug: your classifier doesn't have the actual organisms in
your reads in its training set, so `classify-sklearn`'s confidence-based rank truncation correctly
stops at whatever rank it's actually confident about instead of guessing a specific wrong species.
Check that your classifier (UNITE is the broadest, most general-purpose option) actually covers the
taxa you expect.

**A step failed and the error has scrolled away (or the run died overnight).**
Every step's complete output is in `<output>/logs/<step>.log`, error included; the last line
`qiime2-its` prints names the one that failed. Fix the cause and run the same command again: it
[resumes](Pipeline-Usage#resuming-a-run) at that step.

**The p-value in the report differs slightly from the one in `beta-group-significance-*.qzv`.**
Both are the same PERMANOVA (the pseudo-F is identical), with a p-value estimated from 999 random
permutations. The report draws them with `--seed` and repeats itself; QIIME2 draws its own unseeded,
and gives a slightly different value every time it runs. See
[where the report's numbers come from](Advanced-Stats-and-Report#where-the-reports-numbers-come-from).

**"Skipping bray_curtis group significance for ..." with `No such file or directory: '.../5/26/2024-boxplots.png'`.**
QIIME2's `beta-group-significance` names a file after each value of the column, and fails on a value
with a `/` in it, such as the date `5/26/2024`. Versions up to 0.5.1 skip these
`beta-group-significance-*.qzv` files; the report is complete, as it computes its own PERMANOVA.
Later versions give QIIME2 a copy of the column with `-` in place of `/` (`5-26-2024`): run the same
command again to get the missing files. Your metadata file is not changed.

**The run stops at the rarefaction plot with `No such file or directory: '.../observed_features-site/plot.jsonp'`.**
QIIME2's `alpha-rarefaction` names a file after each categorical metadata column, and fails on a
name with a `/` in it, such as `site/plot`. Up to 0.5.1 this ends the run; rename the column (e.g.
`site-plot`) and run the same command again. Later versions give QIIME2 a copy of the metadata file
in which the column is named `site-plot`, in `alpha-rarefaction.qzv` only; everything else keeps the
name you gave it.

**"You must activate your QIIME2 conda environment to run this script."**
`qiime2-its` and every classifier-training script (`qiime2-its-train-unite`/`-ncbi`/`-fasta` -- all
of them actually call into QIIME2) check `$CONDA_DEFAULT_ENV` for something containing `qiime2`
(matches both legacy `qiime2-*` and current `rachis-qiime2-*` naming) before doing anything else.
`qiime2-its-rc` is the one exception -- it's pure Python (reverse-complementing fastq files) and
never calls QIIME2 at all, so it doesn't need an activated environment either.
`conda activate <your-qiime2-env>` first.

**A sample-classifier column got skipped ("at least one class has fewer than 2 samples").**
`qiime sample-classifier classify-samples` needs every class (value) of the target column to have
≥2 samples for its internal stratified train/test split, even if the column looked balanced in your
metadata file — a near-empty sample that DADA2 reduced to a zero-read row can turn a nominally-
2-per-group column into an effective singleton. This is expected, not a bug: see
[Advanced stats and the PDF report](Advanced-Stats-and-Report).

**"Requested level of 6 is larger than the maximum level available in taxonomy data."**
Doesn't happen anymore — `qiime2-its` caps the genus-level (`taxa collapse`) request to whatever
depth the classifier actually resolved for your dataset. If you still see this calling
`qiime taxa collapse` yourself, your classifier didn't reach genus for any feature; check the
`taxonomy.qzv`/`biom_table/taxonomy.tsv` to see how deep your actual assignments go.

**Taxonomy classification runs out of memory.**
`qiime feature-classifier classify-sklearn` shares the classifier between its worker processes, and
each worker then makes working copies of its own: with a full UNITE classifier, about 50 GB for one
worker and roughly 5 GB for each one more (191 to 230 GB with 40). Up to 0.4.1 the step used as many
workers as `-t`: pass a lower `-t` if it gets killed. From 0.5.0 the step uses fewer workers by itself
when `-t` of them would not fit in the available memory, and `--jobs-taxonomy` sets the number --
see [Memory: taxonomy classification](Pipeline-Usage#memory-taxonomy-classification). When even one
worker does not fit, the classifier is too large for the machine.

**The run, and the terminal it was started from, vanish during taxonomy classification -- with
plenty of memory free.**
That is `systemd-oomd` (Ubuntu and Fedora desktops), which kills on memory *pressure* -- time
programs spend waiting for memory -- rather than on memory running out, and takes everything started
from the same terminal along; `journalctl -u systemd-oomd` shows it. Up to 0.4.0 this step could
trigger it on a machine that had been up for weeks: numpy asks the kernel for 2 MB "huge pages" for
its large arrays, and once free memory is too fragmented to supply them every allocation stalls
while the kernel defragments. From 0.4.1 the classification runs with
`NUMPY_MADVISE_HUGEPAGE=0` (the step's log, `logs/taxonomy.log`, shows it); on 0.4.0 or older,
`export NUMPY_MADVISE_HUGEPAGE=0` and run the same command again -- the steps that had finished are
[kept](Pipeline-Usage#resuming-a-run). If you have a reason to want huge pages, export
`NUMPY_MADVISE_HUGEPAGE=1` yourself and the pipeline leaves it alone.

**"These metadata columns become the same name once characters ... are replaced".**
Per-column results are written to files named after the column, with anything outside
`A-Z a-z 0-9 . _ -` replaced by `_` -- so e.g. `Host Plant` and `Host_Plant` would overwrite each
other. Rename one of them.

**Still stuck?** [Open an issue](https://github.com/duceppemo/QIIME2_ITS/issues).
