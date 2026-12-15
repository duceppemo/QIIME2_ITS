"""Main ITS pipeline: (optional) ITSxpress trim -> (optional) size filter ->
import -> DADA2 denoise -> phylogeny -> diversity -> taxonomy -> barplot ->
(optional) diversity/composition/classifier stats -> (optional) PDF report.

Every step goes through resume.StepRunner: re-running a command into the
same output folder picks up where the earlier run stopped, and redoes only
the steps whose inputs or settings changed since.
"""
import argparse
import getpass
import os
import platform
import signal
import socket
import subprocess
import sys
import tempfile
import traceback
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Optional

from qiime2_its import (biom_utils, classifier_memory, env_checks, fastq_utils, itsxpress_wrapper, metadata_utils,
                         provenance, qiime_wrapper, report, report_data, report_tables, resume, size_filter,
                         taxonomy)
from qiime2_its._version import __version__
from qiime2_its.itsxpress_wrapper import TAXA_CODES


# Kept under its original private name here; shared with report.py (which
# has to map these sanitized file-name components back to real column names).
_safe_filename_component = metadata_utils.safe_filename_component


# What scikit-learn (the sample classifiers) accepts as a seed; QIIME2's
# rarefaction and numpy take more. One out of range would only be refused
# hours into a run -- and, the classifiers being best-effort, as one
# "Skipping classifier" line per column rather than as an error.
_MAX_SEED = 2**32 - 1


@dataclass(frozen=True)
class Settings:
    """What one run is configured with: plain values, derived from the
    command line once (from_args()) and never changed afterwards. Building
    one has no side effects -- nothing is written or run -- so a Pipeline
    can be set up, inspected and tested without running it.
    """
    input_folder: Path
    output_folder: Path
    metadata_file: str
    classifier: str
    paired: bool  # False: single-end
    cpu: int
    parallel: int
    jobs_taxonomy: Optional[int]  # None: as many as cpu, fewer if they would not fit in memory
    reverse_complement: bool
    min_len: int
    max_len: int
    region: Optional[str]  # 'ITS1'/'ITS2' to extract with ITSxpress, or None
    taxa: str
    # DADA2 denoising. Defaults match qiime2's own (Illumina-tuned)
    # defaults; single-end/IonTorrent users typically want a higher
    # --max-ee (noisier reads) and --allow-one-off (homopolymer indels
    # otherwise get miscalled as one-off bimeras).
    max_ee: float
    max_ee_r: float
    trunc_q: int
    pooling_method: str
    chimera_method: str
    min_fold_parent_over_abundance: float
    allow_one_off: bool
    n_reads_learn: int
    sampling_depth: int
    max_rarefaction_depth: int
    seed: int
    skip_advanced_stats: bool
    skip_report: bool
    report_column: Optional[str]
    restart: bool
    qiime2_env: Optional[str]  # -q, if given: only compared with the active environment
    # Every argument as parsed, for run_metadata.json. Not part of what
    # makes two Settings equal (it holds nothing the fields above don't).
    cli_args: dict = field(compare=False)

    @classmethod
    def from_args(cls, args):
        """From build_parser()'s parsed arguments."""
        if args.se == args.pe:
            raise ValueError('You must state if reads are single-end or paired-end ("-se" or "-pe").')
        if args.extract_its1 and args.extract_its2:
            raise ValueError('You cannot choose both ITS1 and ITS2 for the same analysis.')
        if not 0 <= args.seed <= _MAX_SEED:
            raise ValueError(f'--seed must be between 0 and {_MAX_SEED}, not {args.seed}.')
        if args.jobs_taxonomy is not None and args.jobs_taxonomy < 1:
            raise ValueError(f'--jobs-taxonomy must be at least 1, not {args.jobs_taxonomy}.')
        cpu = env_checks.clamp_cpu(args.threads)
        return cls(
            input_folder=Path(args.input),
            output_folder=Path(args.output),
            metadata_file=args.metadata,
            classifier=args.classifier,
            paired=bool(args.pe),
            cpu=cpu,
            parallel=env_checks.clamp_parallel(args.parallel_processes, cpu),
            jobs_taxonomy=args.jobs_taxonomy,
            reverse_complement=args.reverse_complement,
            min_len=args.min_len,
            max_len=args.max_len,
            region='ITS1' if args.extract_its1 else 'ITS2' if args.extract_its2 else None,
            taxa=args.taxa,
            max_ee=args.max_ee,
            max_ee_r=args.max_ee_r if args.max_ee_r is not None else args.max_ee,
            trunc_q=args.trunc_q,
            pooling_method=args.pooling_method,
            chimera_method=args.chimera_method,
            min_fold_parent_over_abundance=args.min_fold_parent_over_abundance,
            allow_one_off=args.allow_one_off,
            n_reads_learn=args.n_reads_learn,
            sampling_depth=args.sampling_depth,
            max_rarefaction_depth=args.max_rarefaction_depth,
            seed=args.seed,
            skip_advanced_stats=args.skip_advanced_stats,
            skip_report=args.skip_report,
            report_column=args.report_metadata_column,
            restart=args.restart,
            qiime2_env=args.qiime2,
            cli_args=dict(vars(args)),
        )


class Pipeline:
    """Runs the pipeline `settings` describe. Constructing one does nothing;
    run() does everything."""

    def __init__(self, settings):
        if not isinstance(settings, Settings):
            # Pipeline(args) used to parse the arguments and run everything;
            # quietly doing neither would look like a run that worked.
            raise TypeError('Pipeline takes a Settings: Pipeline(Settings.from_args(args)).run()')
        self.settings = settings
        self.start_time = None
        self.active_env = None
        self.fastq_list = []
        self.sample_dict = {}
        self.steps = None
        # Both are needed at the start (they decide what can be reused) and
        # again for run_metadata.json at the end; asked for once.
        self._qiime_info_text = None
        self._bbduk_version_text = False  # None is an answer: not installed
        self._itsxpress_version_text = False  # likewise

    def run(self):
        cfg = self.settings
        self.start_time = datetime.now().astimezone()
        self.fastq_list = fastq_utils.list_fastq(cfg.input_folder)
        self.checks()
        cfg.output_folder.mkdir(parents=True, exist_ok=True)
        out = cfg.output_folder

        # The installed QIIME2 plugins are part of every step's identity: a
        # run resumed under another QIIME2 release redoes everything rather
        # than mix two releases' results under one provenance record.
        self.steps = steps = resume.StepRunner(
            out, __version__, environment=resume.combine(provenance.parse_qiime_info(self._qiime_info())),
            restart=cfg.restart)
        if steps.has_record:
            print(f'Resuming: {out} holds the results of an earlier run. Steps whose inputs and settings '
                  f'are unchanged are kept' + (' -- except that --restart redoes them all.' if cfg.restart
                                               else '; pass --restart to redo them all.'))
        else:
            # Once per output folder rather than on every run: it costs two
            # `qiime --help` calls, slow next to a resumed run that has
            # nothing left to do.
            self._check_seed_options()
        self._declare_inputs()

        reads = 'fastq'
        input_folder = cfg.input_folder
        if cfg.reverse_complement:
            rc_folder = out / 'rc_reads'
            original_fastq = self.fastq_list

            def reverse_complement():
                rc_folder.mkdir(parents=True, exist_ok=True)
                fastq_utils.rc_fastq_parallel(original_fastq, rc_folder, cfg.parallel)
            steps.step('reverse_complement', 'Reverse complementing reads', reverse_complement,
                       needs=['fastq'], outputs=['rc_reads'])
            reads = 'reverse_complement'
            input_folder = rc_folder
            self.fastq_list = fastq_utils.list_fastq(rc_folder)

        # Built from self.fastq_list as it stands now (i.e. after -rc, if
        # used, has already pointed it at the reverse-complemented copies)
        # so the QA report's "Input sample files" page and provenance record
        # the files actually fed into the pipeline, not the pre-RC originals.
        self.sample_dict = fastq_utils.parse_fastq_list(self.fastq_list)

        demux_qza = out / 'demux-seqs.qza'
        self._import_steps(reads, input_folder, demux_qza)

        steps.step('demux_summary', 'Summarizing imported reads',
                   lambda: qiime_wrapper.demux_summary(demux_qza, out / 'demux-seqs.qzv'),
                   needs=['import'], outputs=['demux-seqs.qzv'])

        repseq_qza = out / 'rep-seqs.qza'
        table_qza = out / 'table.qza'
        stats_qza = out / 'stats.qza'
        base_transition_stats_qza = out / 'base-transition-stats.qza'
        # Not -t/--threads: it changes how long DADA2 takes, not its result.
        dada2_params = dict(trunc_q=cfg.trunc_q, pooling_method=cfg.pooling_method,
                            chimera_method=cfg.chimera_method,
                            min_fold_parent_over_abundance=cfg.min_fold_parent_over_abundance,
                            allow_one_off=cfg.allow_one_off, n_reads_learn=cfg.n_reads_learn)

        def dada2():
            if cfg.paired:
                qiime_wrapper.dada2_denoise_paired(
                    demux_qza, repseq_qza, table_qza, stats_qza, base_transition_stats_qza,
                    n_threads=cfg.cpu, max_ee_f=cfg.max_ee, max_ee_r=cfg.max_ee_r, **dada2_params)
            else:
                qiime_wrapper.dada2_denoise_single(
                    demux_qza, repseq_qza, table_qza, stats_qza, base_transition_stats_qza,
                    n_threads=cfg.cpu, max_ee=cfg.max_ee, **dada2_params)
            qiime_wrapper.metadata_tabulate(stats_qza, out / 'stats.qzv')
        steps.step('dada2', 'Denoising data with DADA2', dada2, needs=['import'],
                   outputs=['rep-seqs.qza', 'table.qza', 'stats.qza', 'base-transition-stats.qza', 'stats.qzv'],
                   params=dict(dada2_params, paired=cfg.paired, max_ee=cfg.max_ee,
                               max_ee_r=cfg.max_ee_r if cfg.paired else None))

        biom_folder = out / 'biom_table'
        steps.step('export_biom', 'Exporting BIOM table', lambda: qiime_wrapper.export(table_qza, biom_folder),
                   needs=['dada2'], outputs=['biom_table/feature-table.biom'])

        steps.step('table_summary', 'Summarizing feature table',
                   lambda: qiime_wrapper.sample_summarize(cfg.metadata_file, table_qza, out / 'table.qzv',
                                                          out / 'feature-frequencies.qza',
                                                          out / 'sample-frequencies.qza'),
                   needs=['dada2', 'metadata'],
                   outputs=['table.qzv', 'feature-frequencies.qza', 'sample-frequencies.qza'])

        def seq_summary():
            qiime_wrapper.seq_summary(repseq_qza, out / 'rep-seqs.qzv')
            # Plain-text FASTA export, so the report can build a sequence-length
            # histogram without parsing rep-seqs.qzv's internal layout.
            qiime_wrapper.export(repseq_qza, out / 'rep_seqs_export')
        steps.step('seq_summary', 'Summarizing representative sequences', seq_summary,
                   needs=['dada2'], outputs=['rep-seqs.qzv', 'rep_seqs_export'])

        aligned_qza = out / 'aligned-rep-seqs.qza'
        masked_qza = out / 'masked-aligned-rep-seqs.qza'
        unrooted_qza = out / 'unrooted-tree.qza'
        rooted_qza = out / 'rooted-tree.qza'

        def phylogeny():
            # n_threads/n_jobs=cfg.cpu: both steps used to grab every core on
            # the machine ('auto' / 0) no matter what -t/--threads asked for.
            qiime_wrapper.phylogeny(repseq_qza, aligned_qza, masked_qza, unrooted_qza, rooted_qza,
                                    n_threads=cfg.cpu)
            qiime_wrapper.export(unrooted_qza, out)
        steps.step('phylogeny', 'Aligning representative sequences and building phylogenetic tree', phylogeny,
                   needs=['dada2'],
                   outputs=['aligned-rep-seqs.qza', 'masked-aligned-rep-seqs.qza', 'unrooted-tree.qza',
                            'rooted-tree.qza', 'tree.nwk'])

        steps.step('core_diversity', 'Analyzing alpha and beta diversity',
                   lambda: qiime_wrapper.core_diversity(cfg.cpu, cfg.metadata_file, rooted_qza, table_qza, out,
                                                        sampling_depth=cfg.sampling_depth,
                                                        random_seed=cfg.seed),
                   needs=['phylogeny', 'dada2', 'metadata'], outputs=['core-metrics-results'],
                   params={'sampling_depth': cfg.sampling_depth, 'seed': cfg.seed})

        def rarefaction():
            with tempfile.TemporaryDirectory(prefix='qiime2-its-') as temp_folder:
                # QIIME2 fails on a column name with a "/" in it.
                metadata_file = Path(temp_folder) / 'metadata.tsv'
                renamed = metadata_utils.write_without_slashes_in_column_names(cfg.metadata_file, metadata_file)
                if renamed is None:
                    metadata_file = cfg.metadata_file
                else:
                    names = ', '.join(f'"{old}" is "{new}"' for old, new in renamed.items())
                    print(f'\tIn alpha-rarefaction.qzv, {names}: QIIME2 cannot plot a column with a "/" in its name.')
                qiime_wrapper.rarefaction(metadata_file, rooted_qza, table_qza, out / 'alpha-rarefaction.qzv',
                                          max_depth=cfg.max_rarefaction_depth)
        steps.step('rarefaction', 'Creating rarefaction plot', rarefaction,
                   needs=['phylogeny', 'dada2', 'metadata'], outputs=['alpha-rarefaction.qzv'],
                   params={'max_depth': cfg.max_rarefaction_depth})

        taxonomy_qza = out / 'taxonomy.qza'

        def classify():
            # The one step whose memory grows with the thread count -- and
            # the hours of ITSxpress and DADA2 are behind it by now.
            n_jobs = cfg.jobs_taxonomy
            if n_jobs is None:
                try:
                    n_jobs, note = classifier_memory.fit_jobs(cfg.cpu, cfg.classifier, repseq_qza)
                except Exception as error:  # advice, whatever goes wrong with it: never what fails the step
                    n_jobs, note = cfg.cpu, (f'Taxonomy classification: memory needs could not be estimated '
                                             f'({type(error).__name__}: {error}); using the {cfg.cpu} workers '
                                             f'that -t allows.')
                if note:
                    print(note)
            qiime_wrapper.classify(cfg.classifier, repseq_qza, taxonomy_qza, n_jobs=n_jobs)
            qiime_wrapper.metadata_tabulate(taxonomy_qza, out / 'taxonomy.qzv')
        steps.step('taxonomy', 'Assigning taxonomy to representative sequences', classify,
                   needs=['dada2', 'classifier'], outputs=['taxonomy.qza', 'taxonomy.qzv'])

        def taxonomy_biom():
            qiime_wrapper.export(taxonomy_qza, biom_folder)
            taxonomy_tsv = biom_folder / 'taxonomy.tsv'
            biom_utils.rewrite_taxonomy_header(taxonomy_tsv)
            table_with_taxonomy_biom = biom_folder / 'table-with-taxonomy.biom'
            biom_utils.add_metadata(biom_folder / 'feature-table.biom', taxonomy_tsv, table_with_taxonomy_biom)
            biom_utils.convert_to_tsv(table_with_taxonomy_biom, taxonomy_tsv,
                                      biom_folder / 'table-with-taxonomy.biom.tsv')
        steps.step('taxonomy_biom', 'Exporting taxonomy and BIOM table with taxonomy', taxonomy_biom,
                   needs=['export_biom', 'taxonomy'],
                   outputs=['biom_table/taxonomy.tsv', 'biom_table/table-with-taxonomy.biom',
                            'biom_table/table-with-taxonomy.biom.tsv'])

        steps.step('barplot', 'Creating bar plot of sample composition',
                   lambda: qiime_wrapper.taxa_barplot(table_qza, taxonomy_qza, cfg.metadata_file,
                                                      out / 'taxa-bar-plots.qzv'),
                   needs=['dada2', 'taxonomy', 'metadata'], outputs=['taxa-bar-plots.qzv'])

        # The report's rarefaction curve. Not read out of alpha-rarefaction.qzv
        # above (a visualization's internals are no stable interface) but
        # computed from the feature table -- see stats.expected_observed_features().
        steps.step('rarefaction_table', 'Computing rarefaction curves for the report',
                   lambda: report_tables.write_rarefaction_table(out, cfg.max_rarefaction_depth),
                   needs=['taxonomy_biom'], outputs=[f'{report_tables.FOLDER}/{report_tables.RAREFACTION}'],
                   params={'max_depth': cfg.max_rarefaction_depth})

        steps.step('export_frequencies', 'Exporting sample read-frequency table',
                   lambda: qiime_wrapper.export(out / 'sample-frequencies.qza', out / 'sample_frequencies'),
                   needs=['table_summary'], outputs=['sample_frequencies'])
        steps.step('export_dada2_stats', 'Exporting DADA2 denoising stats',
                   lambda: qiime_wrapper.export(stats_qza, out / 'dada2_stats'),
                   needs=['dada2'], outputs=['dada2_stats'])

        self._run_advanced_stats(table_qza, taxonomy_qza)

        # Before the report, which is built from whatever the folder holds.
        steps.remove_orphans(keep=('report',))

        print('Writing run provenance metadata...')
        self._write_run_metadata()

        # When built, never reused: it shows run_metadata.json, rewritten
        # just above, and is what a newer qiime2-its is most likely to draw
        # differently. It needs every step, so that with --skip-report an
        # earlier run's report.pdf only survives if nothing has changed since.
        steps.step('report', 'Building PDF report',
                   lambda: report.build_report(out, cfg.metadata_file, cfg.report_column),
                   needs=steps.declared(), outputs=['report.pdf'], params={'report_column': cfg.report_column},
                   always=True, enabled=not cfg.skip_report)
        if not cfg.skip_report:
            print(f'Report written to {out / "report.pdf"}')

        print('DONE!')

    def _qiime_info(self):
        if self._qiime_info_text is None:
            self._qiime_info_text = qiime_wrapper.qiime_info()
        return self._qiime_info_text

    def _bbduk_version(self):
        if self._bbduk_version_text is False:
            self._bbduk_version_text = size_filter.bbduk_version()
        return self._bbduk_version_text

    def _itsxpress_version(self):
        if self._itsxpress_version_text is False:
            self._itsxpress_version_text = itsxpress_wrapper.version()
        return self._itsxpress_version_text

    @staticmethod
    def _check_seed_options():
        """--seed is passed to two QIIME2 actions, which older releases
        don't accept it for. Found out here rather than at core diversity,
        after DADA2 has run for hours -- or, for the sample classifiers,
        never: they are best-effort, and would each be "skipped"."""
        needed = [(['diversity', 'core-metrics-phylogenetic'], '--p-random-seed'),
                  (['sample-classifier', 'classify-samples'], '--p-random-state')]
        with ThreadPoolExecutor(max_workers=len(needed)) as executor:
            found = list(executor.map(lambda need: qiime_wrapper.has_option(*need), needed))
        missing = [f'"qiime {" ".join(action)}" has no {option}' for (action, option), ok in zip(needed, found)
                   if not ok]
        if missing:
            raise ValueError('This QIIME2 environment is too old for --seed: ' + '; '.join(missing) +
                             '. Update QIIME2 (2026.7 has both).')

    def _declare_inputs(self):
        """The run's three inputs, by content: a file that was only moved,
        copied or touched is the same input, and an edited one is not,
        whatever its name and date say."""
        cfg = self.settings
        print('Checking input files against what was already processed...' if self.steps.has_record
              else 'Fingerprinting input files...')
        digests = self.steps.file_digests([*self.fastq_list, cfg.metadata_file, cfg.classifier],
                                          workers=cfg.cpu)
        # With their path inside the input folder: the sample ID and read
        # direction are in the file name.
        self.steps.add_input('fastq', resume.combine(sorted(
            (os.path.relpath(fq, cfg.input_folder), digests[fq]) for fq in self.fastq_list)))
        self.steps.add_input('metadata', digests[cfg.metadata_file])
        self.steps.add_input('classifier', digests[cfg.classifier])

    def _run_advanced_stats(self, table_qza, taxonomy_qza):
        """Diversity group-significance tests, a genus-level composition
        table, and best-effort sample classification. Not part of the core
        pipeline the way DADA2/phylogeny/diversity are: every step here is
        either read-only reporting or explicitly skippable per metadata
        column when the data can't support it.

        With --skip-advanced-stats the steps are still declared, as disabled:
        that is what lets an earlier run's results be kept if they are still
        valid, and removed if they are not (see resume.StepRunner.step()).
        """
        cfg = self.settings
        steps = self.steps
        enabled = not cfg.skip_advanced_stats
        out = cfg.output_folder
        core_metrics_dir = out / 'core-metrics-results'
        metrics = report_tables.BETA_METRICS
        tables = report_tables.FOLDER

        def final_sample_ids():
            # Read when a step runs, not here: the export it comes from is
            # itself a step, which a first run only just completed.
            sample_freq_path = out / 'sample_frequencies' / 'metadata.tsv'
            sample_frequencies = (report_data.parse_sample_frequencies(sample_freq_path)
                                  if sample_freq_path.exists() else {})
            return metadata_utils.final_sample_ids(sample_frequencies, self.sample_dict)

        def eligible_columns():
            return metadata_utils.eligible_categorical_columns(cfg.metadata_file, final_sample_ids())

        def alpha_group_significance():
            if not metadata_utils.has_alpha_group_significance_column(cfg.metadata_file, final_sample_ids()):
                print('Skipping alpha diversity group significance: no metadata column has both a '
                      'repeated and a varying value.')
                return
            for metric in report_tables.ALPHA_METRICS:
                alpha_qza = core_metrics_dir / f'{metric}_vector.qza'
                if alpha_qza.exists():
                    # Best-effort, like the beta tests and the classifiers
                    # below. The check above counts every sample with reads;
                    # QIIME2 only those at or above the sampling depth, and
                    # refuses the whole metadata file if no column is left
                    # to test among them. That must not end a run for a
                    # visualization the report doesn't even read.
                    try:
                        qiime_wrapper.alpha_group_significance(
                            alpha_qza, cfg.metadata_file, out / f'alpha-group-significance-{metric}.qzv')
                    except subprocess.CalledProcessError:
                        print(f'\tSkipping {metric} group significance: the test failed '
                              f'(see the QIIME2 error above).')
        steps.step('alpha_group_significance', 'Testing alpha diversity group significance',
                   alpha_group_significance, needs=['core_diversity', 'metadata', 'export_frequencies'],
                   outputs=['alpha-group-significance-*.qzv'], enabled=enabled)

        # The two QIIME2 visualizations above and below are for people: the
        # report's own tests are computed from the exported artifacts
        # (stats.py), into the report_tables/ steps that follow.
        #
        # (These exports, like export_ordinations' below, land inside
        # core-metrics-results/: a redone core_diversity deletes them along
        # with its own output while their steps' records still stand. Sound
        # only because both steps need core_diversity, whose new token then
        # makes those records out of date.)
        def export_alpha_vectors():
            for metric in report_tables.ALPHA_METRICS:
                alpha_qza = core_metrics_dir / f'{metric}_vector.qza'
                if alpha_qza.exists():
                    qiime_wrapper.export(alpha_qza, core_metrics_dir / f'{metric}_vector_export')
        steps.step('export_alpha_vectors', 'Exporting alpha diversity values', export_alpha_vectors,
                   needs=['core_diversity'],
                   outputs=[f'core-metrics-results/{metric}_vector_export' for metric in report_tables.ALPHA_METRICS],
                   enabled=enabled)

        steps.step('alpha_tables', 'Computing alpha diversity group significance for the report',
                   lambda: report_tables.write_alpha_tables(out, cfg.metadata_file),
                   needs=['export_alpha_vectors', 'metadata'],
                   outputs=[f'{tables}/{report_tables.ALPHA_DIVERSITY}',
                            f'{tables}/{report_tables.ALPHA_GROUP_SIGNIFICANCE}'],
                   enabled=enabled)

        def beta_test_column(column, metadata_file):
            safe_column = _safe_filename_component(column)
            for metric in metrics:
                distance_qza = core_metrics_dir / f'{metric}_distance_matrix.qza'
                if distance_qza.exists():
                    # Same best-effort contract as the sample classifiers
                    # below: eligibility is computed here from the metadata
                    # file, QIIME2 decides for itself (e.g. after dropping
                    # samples below the sampling depth) -- one column it
                    # refuses must not abort a run this far in.
                    try:
                        qiime_wrapper.beta_group_significance(
                            distance_qza, metadata_file, column,  # raw name -- must match the metadata file
                            out / f'beta-group-significance-{safe_column}-{metric}.qzv')
                    except subprocess.CalledProcessError:
                        print(f'\tSkipping {metric} group significance for "{column}": the test failed '
                              f'(see the QIIME2 error above).')

        def beta_group_significance():
            with tempfile.TemporaryDirectory(prefix='qiime2-its-') as temp_folder:
                for column in eligible_columns():
                    # QIIME2 fails on a value with a "/" in it (a date, say).
                    metadata_file = Path(temp_folder) / 'metadata.tsv'
                    replacement = metadata_utils.write_column_without_slashes(cfg.metadata_file, column,
                                                                              metadata_file)
                    if replacement is None:
                        metadata_file = cfg.metadata_file
                    else:
                        print(f'\t"/" is shown as "{replacement}" in the values of "{column}" in '
                              f'beta-group-significance-*.qzv: QIIME2 cannot plot groups with a "/" in their name.')
                    beta_test_column(column, metadata_file)

        steps.step('beta_group_significance', 'Testing beta diversity group significance',
                   beta_group_significance, needs=['core_diversity', 'metadata', 'export_frequencies'],
                   outputs=['beta-group-significance-*.qzv'],
                   # Up to 0.5.1 the step completed without the tests of these
                   # columns: run it again when resuming such a run (only).
                   params=({'slash_in_values': 'replaced'}
                           if metadata_utils.has_slash_in_categorical_values(cfg.metadata_file) else None),
                   enabled=enabled)

        def export_ordinations():
            for metric in metrics:
                for kind, folder in (('pcoa_results', 'pcoa_export'), ('distance_matrix', 'distance_export')):
                    qza = core_metrics_dir / f'{metric}_{kind}.qza'
                    if qza.exists():
                        qiime_wrapper.export(qza, core_metrics_dir / f'{metric}_{folder}')
        steps.step('export_ordinations', 'Exporting PCoA ordinations and distance matrices', export_ordinations,
                   needs=['core_diversity'],
                   outputs=[f'core-metrics-results/{metric}_{folder}'
                            for metric in metrics for folder in ('pcoa_export', 'distance_export')],
                   enabled=enabled)

        # After the export just above: PERMANOVA reads the distance matrices.
        steps.step('beta_table', 'Computing beta diversity group significance for the report',
                   lambda: report_tables.write_beta_table(out, cfg.metadata_file, eligible_columns(), cfg.seed),
                   needs=['export_ordinations', 'metadata', 'export_frequencies'],
                   outputs=[f'{tables}/{report_tables.BETA_GROUP_SIGNIFICANCE}'],
                   params={'seed': cfg.seed, 'permutations': report_tables.PERMUTATIONS}, enabled=enabled)

        def taxa_collapse():
            # Genus (level 6) if the classifier resolved that deep for enough of
            # this dataset; qiime taxa collapse otherwise fails outright if the
            # requested level exceeds every feature's actual lineage depth,
            # which classifiers commonly don't reach for reads unrelated to
            # their training set.
            taxonomy_tsv_path = out / 'biom_table' / 'taxonomy.tsv'
            max_depth = taxonomy.max_lineage_depth(taxonomy_tsv_path) if taxonomy_tsv_path.exists() else 6
            collapse_level = min(6, max_depth) if max_depth > 0 else 1
            print(f'\tCollapsing to taxonomic level {collapse_level}.')
            collapsed_qza = out / 'table-genus.qza'
            qiime_wrapper.taxa_collapse(table_qza, taxonomy_qza, collapse_level, collapsed_qza)
            qiime_wrapper.relative_frequency(collapsed_qza, out / 'table-genus-relative.qza')
        steps.step('taxa_collapse', 'Collapsing feature table to genus level', taxa_collapse,
                   needs=['dada2', 'taxonomy', 'taxonomy_biom'],
                   outputs=['table-genus.qza', 'table-genus-relative.qza'], enabled=enabled)

        def sample_classifiers():
            sample_ids = final_sample_ids()
            for column in metadata_utils.eligible_categorical_columns(cfg.metadata_file, sample_ids):
                class_sizes = metadata_utils.class_sizes(cfg.metadata_file, column, sample_ids)
                smallest_class = min(class_sizes.values())
                if smallest_class < 2:
                    print(f'\tSkipping classifier for "{column}": at least one class has fewer than 2 samples.')
                    continue
                classifier_dir = out / f'sample-classifier-{_safe_filename_component(column)}'
                try:
                    qiime_wrapper.classify_samples(table_qza, cfg.metadata_file, column, classifier_dir,
                                                   cv=min(5, smallest_class), random_state=cfg.seed)
                    # What the report's accuracy table is computed from.
                    qiime_wrapper.export(classifier_dir / 'predictions.qza', classifier_dir / 'predictions_export')
                    qiime_wrapper.export(classifier_dir / 'test_targets.qza',
                                         classifier_dir / 'test_targets_export')
                except subprocess.CalledProcessError:
                    print(f'\tSkipping classifier for "{column}": training it, or exporting its results, '
                          f'failed (see the QIIME2 error above).')
        steps.step('sample_classifiers', 'Training sample classifiers for eligible metadata columns',
                   sample_classifiers, needs=['dada2', 'metadata', 'export_frequencies'],
                   outputs=['sample-classifier-*'], params={'seed': cfg.seed}, enabled=enabled)

        steps.step('classifier_table', 'Computing sample classifier accuracy for the report',
                   lambda: report_tables.write_classifier_table(out),
                   needs=['sample_classifiers'], outputs=[f'{tables}/{report_tables.CLASSIFIER_ACCURACY}'],
                   enabled=enabled)

    def _check_samples_without_reads(self):
        """A sample without a single read -- a negative control, a library
        that failed -- is no reason to stop: it is kept, goes through every
        step with 0 reads and shows as such in the report. (Through 0.5.0 it
        was refused here, to be taken out of the input folder and the
        metadata file by hand.) What is refused is what cannot be a sample
        without reads: one with reads in one of its two files only, and a
        run in which no sample has any."""
        cfg = self.settings
        empty_files = {fq for fq in self.fastq_list if fastq_utils.is_empty_fastq(fq)}
        if not empty_files:
            return
        samples = fastq_utils.parse_fastq_list(self.fastq_list)
        without_reads = sorted(sample for sample, reads in samples.items() if set(reads) <= empty_files)
        lopsided = sorted(sample for sample, reads in samples.items()
                          if set(reads) & empty_files and sample not in without_reads)
        if lopsided:
            raise ValueError('The following sample(s) have reads in one of their two fastq files and none in '
                             'the other: {}. A pair of files holds the same number of reads, in the same '
                             'order.'.format(', '.join(lopsided)))
        if len(without_reads) == len(samples):
            raise ValueError(f'None of the fastq files in {cfg.input_folder} holds a read.')

        # QIIME2 reads a .fastq.gz file without reads if it is a gzip file
        # (the 20-odd bytes `gzip` or a demultiplexer makes of nothing), and
        # refuses one of zero bytes ("File is uncompressed"). That only
        # matters when the import reads the input folder itself: ITSxpress,
        # BBDuk and -rc each write files of their own.
        imported_as_is = cfg.region is None and not (cfg.min_len > 0 or cfg.max_len > 0) \
            and not cfg.reverse_complement
        zero_bytes = sorted(str(fq) for fq in empty_files if os.path.getsize(fq) == 0)
        if imported_as_is and zero_bytes:
            raise ValueError('These fastq files are zero bytes long, which QIIME2 does not import as a gzip '
                             'file: {}. For a sample without reads, make each an empty gzip file instead: '
                             'gzip -c /dev/null > FILE'.format(', '.join(zero_bytes)))
        print('Warning: {} sample{} without a single read: {}. Kept in the run, with 0 reads.'.format(
            len(without_reads), ' is' if len(without_reads) == 1 else 's are', ', '.join(without_reads)))

    def _write_run_metadata(self):
        """Writes run_metadata.json: who ran this, when, with what exact
        command/parameters/inputs, against which QIIME2/plugin versions --
        for QA/audit purposes and for the PDF report's provenance pages.
        Written even with --skip-report, so it's available without one.
        """
        cfg = self.settings
        run_metadata = provenance.build_run_metadata(
            qiime2_its_version=__version__,
            command_line=provenance.format_command_line(sys.argv),
            start_time=self.start_time,
            end_time=datetime.now().astimezone(),
            username=getpass.getuser(),
            hostname=socket.gethostname(),
            platform_string=platform.platform(),
            conda_env=self.active_env,
            qiime_info_text=self._qiime_info(),
            bbduk_version_text=self._bbduk_version(),
            itsxpress_version=self._itsxpress_version(),
            input_folder=cfg.input_folder,
            metadata_file=cfg.metadata_file,
            classifier_file=cfg.classifier,
            output_folder=cfg.output_folder,
            sample_dict=self.sample_dict,
            parameters=cfg.cli_args,
            steps=self.steps.summary() if self.steps is not None else [],
        )
        provenance.write_run_metadata(cfg.output_folder / 'run_metadata.json', run_metadata)

    def _import(self, fastq_folder, output_qza):
        cfg = self.settings
        if cfg.paired:
            qiime_wrapper.import_fastq_pe(fastq_folder, output_qza)
        else:
            qiime_wrapper.import_fastq_se(fastq_folder, output_qza)

    def _import_steps(self, reads, input_folder, demux_qza):
        """The steps from the fastq files (`input_folder`, the output of the
        `reads` step/input) to `demux_qza`, the last of them always named
        "import".

        ITS extraction (ITSxpress) and size filtering (BBDuk) both work on
        fastq files, each sample on its own and several at a time: the
        reads are imported once, after them. (Through 0.4.1 ITSxpress ran
        as a QIIME2 plugin: import, trim sample after sample, export again
        for the clean-up and the size filter, import again.)
        """
        cfg = self.settings
        steps = self.steps
        out = cfg.output_folder
        layout = {'paired': bool(cfg.paired)}
        extract_its = cfg.region is not None
        size_filtering = cfg.min_len > 0 or cfg.max_len > 0
        tables = report_tables.FOLDER

        # What the reads are counted in after each step, for the report.
        stages = [('input', lambda: self.sample_dict)]

        def samples_in(folder):
            return fastq_utils.parse_fastq_list(fastq_utils.list_fastq(folder))

        def report_without_reads(folder, step):
            # Said where it happens, in the step's log too: a negative
            # control is meant to end here, a real sample is not.
            without_reads = fastq_utils.samples_without_reads(samples_in(folder))
            if without_reads:
                print(f'\tNo reads left after {step} (kept in the run, with 0 reads): {", ".join(without_reads)}')

        current, import_folder = reads, input_folder

        if extract_its:
            its_folder = out / 'its_reads'
            raw_samples = self.sample_dict

            def extract():
                itsxpress_wrapper.trim_parallel(raw_samples, its_folder, cfg.region, cfg.taxa, cfg.cpu, cfg.parallel,
                                                paired=cfg.paired)
                # ITSxpress can write records with an empty sequence (see
                # fastq_utils.remove_empties_se()).
                print('\tChecking for empty entries...')
                trimmed_fastq = fastq_utils.list_fastq(its_folder)
                if not cfg.paired:
                    fastq_utils.remove_empties_se_parallel(trimmed_fastq, cfg.parallel)
                else:
                    fastq_utils.remove_empties_pe_parallel(fastq_utils.parse_fastq_list(trimmed_fastq),
                                                           cfg.parallel)
                report_without_reads(its_folder, 'ITS extraction')
            # One step, not two: the clean-up rewrites the trimmed files in
            # place, so it can only ever be redone together with the trimming.
            steps.step('extract_its', 'Extracting ITS region with ITSxpress', extract, needs=[current],
                       outputs=['its_reads'],
                       params=dict(layout, region=cfg.region, taxa=cfg.taxa, itsxpress=self._itsxpress_version()))
            current, import_folder = 'extract_its', its_folder
            stages.append(('its_extracted', lambda: samples_in(its_folder)))

        if size_filtering:
            size_folder = out / 'size_filtered'
            unfiltered_folder = import_folder
            unfiltered_samples = None if extract_its else self.sample_dict

            def filter_by_size():
                size_folder.mkdir(parents=True, exist_ok=True)
                # (The input folder itself was listed, and checked, before the run.)
                sample_dict = unfiltered_samples or samples_in(unfiltered_folder)
                if not cfg.paired:
                    size_filter.size_select_se_parallel([files[0] for files in sample_dict.values()], size_folder,
                                                        cfg.min_len, cfg.max_len, cfg.cpu, cfg.parallel)
                else:
                    size_filter.size_select_pe_parallel(sample_dict, size_folder,
                                                        cfg.min_len, cfg.max_len, cfg.cpu, cfg.parallel)
                report_without_reads(size_folder, 'read-length filtering')
            steps.step('size_filter', 'Filtering reads based on size', filter_by_size, needs=[current],
                       outputs=['size_filtered'],
                       params=dict(layout, min_len=cfg.min_len, max_len=cfg.max_len,
                                   bbmap=provenance.parse_bbduk_version(self._bbduk_version())))
            current, import_folder = 'size_filter', size_folder
            stages.append(('size_filtered', lambda: samples_in(size_folder)))

        def import_reads():
            # (Reads given as they are were checked before the run.)
            if extract_its or size_filtering:
                processed = samples_in(import_folder)
                if processed and len(fastq_utils.samples_without_reads(processed)) == len(processed):
                    # DADA2's own account of this, 20 minutes on, is that
                    # "trunc_len (0) may be longer than read lengths".
                    after = ' and '.join(name for name, done in (('ITS extraction', extract_its),
                                                                 ('read-length filtering', size_filtering)) if done)
                    advice = ' and '.join(hint for hint, done in (
                        ('--taxa and the region against the primers used', extract_its),
                        ('--min-len/--max-len against the length of the reads', size_filtering)) if done)
                    raise ValueError(f'No sample has a read left after {after}: nothing to import. Check {advice}.')
            self._import(import_folder, demux_qza)

        steps.step('import', 'Importing processed reads into QIIME2' if (extract_its or size_filtering)
                   else 'Importing data into QIIME2',
                   import_reads,
                   needs=[current], outputs=['demux-seqs.qza'], params=layout)

        # Needs the last of the steps above, which only runs after the others:
        # their folders are then all there to be counted.
        steps.step('read_counts', 'Counting reads after each step for the report',
                   lambda: report_tables.write_read_counts(out, [(name, samples()) for name, samples in stages],
                                                           workers=cfg.cpu),
                   needs=[current], outputs=[f'{tables}/{report_tables.READ_COUNTS}'],
                   params={'stages': [name for name, _samples in stages]})

    def checks(self):
        cfg = self.settings
        if not self.fastq_list:
            raise ValueError('No fastq files found in the provided input folder.')

        # The fastq search is recursive, but QIIME2's Casava importer refuses
        # an input folder that contains any subfolder ("Contains a
        # subdirectory: ..."). An output folder nested inside the input
        # folder therefore breaks the import (it's created before importing),
        # and on a re-run its its_reads/, rc_reads/ etc. would be
        # picked up as extra input samples.
        input_resolved = cfg.input_folder.resolve()
        output_resolved = cfg.output_folder.resolve()
        if output_resolved == input_resolved or input_resolved in output_resolved.parents:
            raise ValueError(f'The output folder ({cfg.output_folder}) must not be the input folder or inside '
                             f'it ({cfg.input_folder}) -- choose an output folder elsewhere.')
        if not cfg.reverse_complement:
            # (-rc writes flat copies of every file to its own folder first,
            # so subfolders are fine there.)
            # Only the *folder* is resolved, never the file itself: an input
            # folder of symlinks to fastq files stored elsewhere is a common
            # layout (and what the message below recommends) that QIIME2
            # imports fine -- resolving the file would follow its symlink
            # and report its storage folder as a "subfolder".
            nested = sorted(str(fq) for fq in self.fastq_list if Path(fq).parent.resolve() != input_resolved)
            if nested:
                raise ValueError(
                    'QIIME2 imports fastq files from the top level of the input folder only, but these are in '
                    'subfolders: {}. Move (or symlink) every fastq file directly into {}.'.format(
                        ', '.join(nested), cfg.input_folder))

        # Neither file is touched until after DADA2 (the metadata) or after
        # phylogeny + diversity (the classifier) -- a typo in either path
        # otherwise only surfaces hours into a real run.
        for label, path in (('metadata', cfg.metadata_file), ('classifier', cfg.classifier)):
            if not Path(path).is_file():
                raise ValueError(f'The {label} file does not exist: {path}')

        fastq_utils.validate_casava_filenames(self.fastq_list)

        if cfg.paired:
            # parse_fastq_list only inserts a file at index 0 (R1) or 1 (R2),
            # so a sample missing one mate silently produces a 1-element list
            # instead of a 2-element pair here -- caught explicitly now, with
            # a clear message, instead of an IndexError deep inside a
            # ThreadPoolExecutor worker later (remove_empties_pe_parallel /
            # size_select_pe_parallel, both of which index reads[1] blindly).
            unpaired_samples = sorted(sample for sample, reads in
                                       fastq_utils.parse_fastq_list(self.fastq_list).items() if len(reads) != 2)
            if unpaired_samples:
                raise ValueError(
                    'The following sample(s) are missing an R1 or R2 mate file: {}. Paired-end mode '
                    '("-pe") requires exactly two files per sample.'.format(', '.join(unpaired_samples)))
        else:
            # QIIME2's single-end import refuses a folder with R2 files in it
            # ("Forward and reverse reads found"), which used to be the run's
            # first step. ITS extraction and size filtering now come before
            # the import, and would work their way through such a folder --
            # ITSxpress as paired-end, on the strength of the two files.
            several_files = sorted(sample for sample, reads in
                                   fastq_utils.parse_fastq_list(self.fastq_list).items() if len(reads) != 1)
            if several_files:
                raise ValueError(
                    'The following sample(s) have more than one fastq file: {}. Single-end mode ("-se") '
                    'takes one file per sample; use "-pe" for paired-end reads (an R1 and an R2 file per '
                    'sample).'.format(', '.join(several_files)))

        self._check_samples_without_reads()

        # Same reasoning as the file checks above: QIIME2 refuses a feature
        # table holding sample IDs absent from the metadata, but only once
        # `feature-table summarize` runs, i.e. after DADA2 has finished.
        metadata_ids = set(metadata_utils.read_metadata_table(cfg.metadata_file))
        missing_from_metadata = sorted(sample for sample in fastq_utils.parse_fastq_list(self.fastq_list)
                                        if sample not in metadata_ids)
        if missing_from_metadata:
            raise ValueError(
                'The following sample(s) have fastq files but no row in the metadata file {}: {}. Sample '
                'IDs are the part of each fastq file name before the first "_".'.format(
                    cfg.metadata_file, ', '.join(missing_from_metadata)))

        # Per-column outputs are named after safe_filename_component(column);
        # two columns sharing one sanitized name ("Host Plant"/"Host_Plant")
        # would overwrite each other's results and be indistinguishable to
        # the report.
        by_safe_name = {}
        for column in metadata_utils.parse_metadata_columns(cfg.metadata_file):
            by_safe_name.setdefault(_safe_filename_component(column), []).append(column)
        collisions = [' / '.join(f'"{c}"' for c in cols) for cols in by_safe_name.values() if len(cols) > 1]
        if collisions:
            raise ValueError('These metadata columns become the same name once characters outside '
                             '[A-Za-z0-9._-] are replaced by "_" for output file names -- rename one of '
                             'each: {}'.format('; '.join(collisions)))

        # Stashed on self (not just a local) so _write_run_metadata() records the
        # environment the pipeline actually ran under, not -q/--qiime2's
        # possibly-stale user-declared value -- the whole point of this check.
        self.active_env = env_checks.check_qiime2_env_active()
        if cfg.qiime2_env and cfg.qiime2_env != self.active_env:
            print(f'Warning: -q/--qiime2 was "{cfg.qiime2_env}" but the active conda environment is '
                  f'"{self.active_env}" -- continuing with the active environment.')

        if cfg.region and cfg.taxa not in TAXA_CODES:
            raise ValueError(f'--taxa must be one of: {", ".join(sorted(TAXA_CODES))}.')
        if cfg.region:
            env_checks.check_executable(
                'itsxpress', 'Install ITSxpress into your QIIME2 environment, e.g. '
                             '"conda install -c bioconda -c conda-forge itsxpress".')

        if cfg.min_len > 0 or cfg.max_len > 0:
            env_checks.check_executable(
                'bbduk.sh', 'Install BBTools/BBMap into your QIIME2 environment, e.g. '
                            '"conda install -c bioconda -c conda-forge bbmap".')
            # BBDuk parses its own arguments as key=value pairs (in=..., out=...,
            # minlength=...) -- confirmed empirically: a path containing "="
            # anywhere (output folder or fastq filename) truncates that argument
            # at the "=" and BBDuk fails with a cryptic "Can't read file" error
            # deep inside a ThreadPoolExecutor worker, instead of a clear message.
            bad_paths = sorted({str(p) for p in (cfg.output_folder, *self.fastq_list) if '=' in str(p)})
            if bad_paths:
                raise ValueError(
                    'BBDuk (used for --min-len/--max-len) parses its own arguments as key=value pairs, '
                    'so a path containing "=" breaks it -- rename or move: {}'.format(', '.join(bad_paths)))


def build_parser():
    parser = argparse.ArgumentParser(description='Run QIIME2 on ITS amplicon data using ITSxpress and DADA2')
    parser.add_argument('-q', '--qiime2', metavar='rachis-qiime2-2026.7', default=None, type=str,
                         help='No longer needed: the pipeline runs in whichever QIIME2 conda environment is '
                              'active, and records that one. Still accepted so that existing commands keep '
                              'working; a name other than the active environment only prints a warning.')
    parser.add_argument('-i', '--input', metavar='/input_folder/', required=True, type=str,
                         help='Input folder where the fastq reads are located. Mandatory.')
    parser.add_argument('-o', '--output', metavar='/output_folder/', required=True, type=str,
                         help='Output folder for QIIME2 files. Mandatory.')
    parser.add_argument('-m', '--metadata', metavar='qiime2_metadata.tsv', required=True, type=str,
                         help='Validated QIIME2 metadata file (samples description). Mandatory.')
    parser.add_argument('-c', '--classifier', metavar='unite_classifier_qiime2.qza', required=True, type=str,
                         help='Classifier for QIIME2. See "qiime2-its-train-unite" to compile one. Mandatory.')
    parser.add_argument('-t', '--threads', metavar='4', default=4, type=int,
                         help='Number of CPUs. Default is 4.')
    parser.add_argument('-p', '--parallel-processes', metavar='1', default=1, type=int,
                         help='Samples to process in parallel. For example, with 16 threads, using 4 '
                              'parallel processes will run 4 samples in parallel using 4 threads each. '
                              'ITS extraction gains most from it: ITSxpress makes little of many threads '
                              'on one sample, a lot of many samples at once. Default is 1.')
    # Not "--classifier-jobs", its first name: argparse takes any unambiguous
    # abbreviation of an option, and that one made those of --classifier
    # ambiguous. Nothing else starts with --j.
    parser.add_argument('--jobs-taxonomy', metavar='N', default=None, type=int,
                         help='Worker processes for taxonomy classification, the one step whose memory '
                              'grows with their number. Default: as many as -t, or fewer if that many are '
                              'estimated not to fit in the available memory with this classifier (the run '
                              'says so when it lowers the number). Give a number to use exactly that many.')
    parser.add_argument('-rc', '--reverse_complement', action='store_true',
                         help='Use this flag if your reads are in reverse complement, for example if you '
                              'sequenced from 5.8S to 18S. Optional.')
    parser.add_argument('--min-len', type=int, default=0,
                         help='Minimum read length to keep. Default is 0 (no minimum).')
    parser.add_argument('--max-len', type=int, default=0,
                         help='Maximum read length to keep. Default is 0 (no maximum).')
    parser.add_argument('--seed', metavar='42', type=int, default=42,
                         help='Seed for everything random that the report shows: the rarefaction behind the '
                              'diversity metrics, the sample classifiers, and the PERMANOVA permutations. '
                              'The same command gives the same numbers; run with another seed to see how '
                              'much a result depends on the draw. Default is 42.')
    parser.add_argument('--restart', action='store_true',
                         help='Redo every step. By default, running into an output folder that already holds '
                              'the results of an earlier run resumes it: steps whose inputs and settings have '
                              'not changed are kept, the others (and every step after them) are redone.')

    read_type = parser.add_mutually_exclusive_group(required=True)
    read_type.add_argument('-se', action='store_true', help='Reads are single-end (one fastq file per sample).')
    read_type.add_argument('-pe', action='store_true', help='Reads are paired-end (two fastq files per sample).')

    its_region = parser.add_mutually_exclusive_group()
    its_region.add_argument('--extract-its1', action='store_true',
                             help='Extract the ITS1 region with ITSxpress. Cannot be used with --extract-its2.')
    its_region.add_argument('--extract-its2', action='store_true',
                             help='Extract the ITS2 region with ITSxpress. Cannot be used with --extract-its1.')

    parser.add_argument('--taxa', metavar='Fungi', default='Fungi', choices=sorted(TAXA_CODES),
                         help='Taxon of interest for ITSxpress. One of: ' + ', '.join(sorted(TAXA_CODES)))

    dada2 = parser.add_argument_group(
        'DADA2 denoising',
        'QIIME2\'s DADA2 defaults are tuned for Illumina data. For noisier single-end platforms '
        '(e.g. IonTorrent), consider raising --max-ee and passing --allow-one-off: their higher '
        'per-base error rate means more real reads get discarded by the default max-expected-errors '
        'threshold, and homopolymer-driven indels get miscalled as one-off bimeras by the default '
        'chimera search.')
    dada2.add_argument('--max-ee', metavar='2.0', type=float, default=2.0,
                        help='Reads (forward reads, for paired-end) with more expected errors than this '
                             'are discarded. Default is 2.0.')
    dada2.add_argument('--max-ee-r', metavar='2.0', type=float, default=None,
                        help='Max expected errors for the reverse read (paired-end only). Defaults to '
                             '--max-ee.')
    dada2.add_argument('--trunc-q', metavar='2', type=int, default=2,
                        help='Truncate reads at the first quality score at or below this value. Default is 2.')
    dada2.add_argument('--pooling-method', choices=['independent', 'pseudo'], default='independent',
                        help='Sample pooling strategy for denoising. Default is independent.')
    dada2.add_argument('--chimera-method', choices=['consensus', 'none'], default='consensus',
                        help='Chimera removal method. Default is consensus.')
    dada2.add_argument('--min-fold-parent-over-abundance', metavar='1.0', type=float, default=1.0,
                        help='Minimum abundance fold-change a chimera\'s parent must have over the '
                             'candidate chimera. Default is 1.0.')
    dada2.add_argument('--allow-one-off', action='store_true',
                        help='Also flag one-mismatch/indel-from-exact bimeras as chimeric. Off by default; '
                             'consider enabling for homopolymer-heavy single-end data (e.g. IonTorrent).')
    dada2.add_argument('--n-reads-learn', metavar='1000000', type=int, default=1000000,
                        help='Minimum number of reads used to train the DADA2 error model. Default is '
                             '1000000 (fewer reads speed up small runs at some cost to error-model quality).')

    diversity = parser.add_argument_group('Diversity analysis')
    diversity.add_argument('--sampling-depth', metavar='1000', type=int, default=1000,
                            help='Rarefaction depth for core-metrics-phylogenetic. Samples with fewer '
                                 'reads than this are excluded. Default is 1000 -- lower this for small/'
                                 'pilot datasets.')
    diversity.add_argument('--max-rarefaction-depth', metavar='4000', type=int, default=4000,
                            help='Maximum depth for the alpha-rarefaction plot and the report\'s '
                                 'rarefaction curve. Default is 4000.')

    advanced = parser.add_argument_group(
        'Advanced stats and report',
        'Diversity group-significance tests, a genus-level composition table, best-effort sample '
        'classification per eligible metadata column, and a PDF summary report. Run by default '
        'after the core pipeline.')
    advanced.add_argument('--skip-advanced-stats', action='store_true',
                           help='Skip group-significance tests, taxonomy collapse, and sample '
                                'classification.')
    advanced.add_argument('--skip-report', action='store_true',
                           help='Skip building the PDF summary report.')
    advanced.add_argument('--report-metadata-column', metavar='COLUMN', default=None, type=str,
                           help='Categorical metadata column always shown in the PDF report\'s '
                                'alpha/beta diversity plots, even if it is not itself statistically '
                                'significant. Defaults to the first eligible (>=2 distinct values, '
                                '>=2 samples in at least two of them) categorical column. Any other eligible column '
                                'whose group-significance test comes back significant (p < 0.05) '
                                'gets its own plots too, regardless of this choice -- it only sets '
                                'the default. Group-significance tests and sample classification '
                                'still run against every eligible column either way.')

    parser.add_argument('--version', action='version', version=f'%(prog)s {__version__}')
    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()
    # Redirected to a file or a pipe, Python holds its own messages back in
    # a buffer while the tools it runs write straight through: a log then
    # shows every step's output first and all of this program's lines last.
    reconfigure = getattr(sys.stdout, 'reconfigure', None)  # no stdout at all when started with it closed
    if reconfigure is not None:
        reconfigure(line_buffering=True)
    try:
        Pipeline(Settings.from_args(args)).run()
    except resume.StepFailed as failure:
        cause = failure.__cause__
        if isinstance(cause, subprocess.CalledProcessError):
            # A tool's own account of its failure is just above, and in the
            # log; a traceback through this program's wrappers adds nothing.
            # Unless it was killed, which leaves no account at all.
            tool = Path(str(cause.cmd[0] if isinstance(cause.cmd, (list, tuple)) else cause.cmd)).name
            if cause.returncode < 0:
                try:
                    killer = signal.Signals(-cause.returncode).name
                except ValueError:
                    killer = f'signal {-cause.returncode}'
                reason = (f'{tool} was killed by {killer}' +
                          (' -- usually the system running out of memory' if killer == 'SIGKILL' else ''))
            else:
                reason = f'{tool} exited with status {cause.returncode}'
        else:
            traceback.print_exception(type(cause), cause, cause.__traceback__)
            reason = type(cause).__name__
        # Last, so that it is what's left on screen: where to look.
        sys.exit(f'The "{failure.step}" step failed ({reason}).' +
                 (f' Its complete output is in {failure.log_path}' if failure.log_path is not None else ''))


if __name__ == '__main__':
    main()
