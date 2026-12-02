# Validation run: 2026-12-01 (second of the day)

- **QIIME2**: `rachis-qiime2-2026.7` (q2cli 2026.7.0)
- **ITSxpress**: 2.2.0 (standalone)
- **qiime2-its**: commit `08cbbfc`, on top of 0.5.0 (`6ec33b4`); the run's own records say 0.5.0,
  the version not having been bumped
- **Result**: all 11 steps (2 classifier trainings, 7 pipeline runs, 2 resumed runs) completed, and
  all 46 output checks passed (`output_checks.log`). `--with-unite` was not run.

## Why this run exists

A user reported that 0.4 stopped when a sample without reads (a negative control, say) was kept in
the run, and when a sample had very few or no reads at the DADA2 step. Looked into with real runs on
0.4.0 and 0.5.0:

- **Reproduced: a paired-end sample of which no read pair merges ends ITS extraction.** ITSxpress
  merges the pairs, dereplicates them and searches the result with `hmmsearch`; with nothing merged
  the file searched is empty, `hmmsearch` fails (`Sequence file .../rep.fa is empty or
  misformatted`) and ITSxpress exits 1. One such sample ended the whole run.
- **Reproduced: an input fastq file without reads was refused** before anything ran.
- **Not reproduced: DADA2 stopping on a sample with few or no reads.** With QIIME2 2026.7, a sample
  of one read, one of which every read is filtered out, one that is empty and one whose pairs merge
  but hold no ITS region all go through `dada2 denoise-paired` on 0.4.0 and on 0.5.0, and come out
  as a row of zeros. The reporter's error message would be needed to go further.

The change: such a sample is kept in the run, with 0 reads, and named when it is found. A run now
stops only when no sample has a read (in the input, or left after ITS extraction and read-length
filtering), when a paired sample has reads in one of its two files only, or when a zero-byte file
would be imported as it is (QIIME2 does not take it as a gzip file).

## New scenario in the suite

`negative_controls`: the six samples of `multi_sample`, plus two blanks with a metadata row each,
paired-end with ITS2 extraction.

| Sample | Input | What happens to it |
|---|---|---|
| `blank-empty` | no read | ITSxpress is not run for it; "no reads, ITSxpress not run" in `logs/extract_its.log` |
| `blank-noits` | 20 pairs of random sequence | no pair merges; the ITSxpress failure above is recognised: "ITSxpress had no sequence to search for the ITS region in (no read pair merged); kept, without reads" |

Its five checks:

- each blank is a row of `report_tables/read_counts.tsv` with 0 reads after ITS extraction;
- each blank is a row of the DADA2 stats with 0 reads;
- the six real samples still have their reads.

The run warns about `blank-empty` at the start, names both blanks after ITS extraction, and the
report's summary page reads "Samples: 8 (5 with reads in the feature table)", "Without reads in the
feature table: blank-empty, blank-noits, siteC-rep2" (the last one a real sample of two reads, which
DADA2 leaves with none) and "Median non-chimeric reads/sample: 17 (of the samples with reads)".

The other scenarios are unchanged and still pass; the resume checks too (26 "already done, kept" for
the identical command).

## Outside the suite

Run by hand on the same code, all to the end: the same blanks (and a one-read sample, and one of
low-quality reads only) paired-end without ITS extraction, with read-length filtering, and
single-end with ITS extraction; a blank whose pairs merge but hold no ITS region. A single-end run
in which no sample has an ITS region stops at the import with "No sample has a read left after ITS
extraction: nothing to import."

Not addressed: on a dataset this small overall, `--sampling-depth` and `--max-rarefaction-depth`
above what the samples hold still end the run with QIIME2's own messages.

## Nothing found

No failure, and no check that had to be relaxed. Logs in this directory are from this run, written
to the default `validation/output/`.
