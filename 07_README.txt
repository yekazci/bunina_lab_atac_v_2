########################################
# Bunina Lab Bulk ATAC-seq Pipeline    #
# Paired-End Mode                      #
########################################

========================================
WHAT IS NEW IN THIS RELEASE (2026-10-23)
========================================

1. DEDUPLICATION IS FIXED.  <- the reason this release exists
   The previous `remove_duplicates` rule ran `samtools rmdup -s`. On PAIRED data
   that is a SILENT NO-OP: `-s` only acts on reads lacking flag 0x1, and in a
   paired BAM there are none. The step reported nothing and removed nothing, so
   every downstream number was computed on duplicate-laden data.
   It is replaced with the samtools-recommended chain:
       sort -n | fixmate -m | sort | markdup -f
   and now emits dup_metrics.tsv and markdup_stats.txt per sample.

   THIS APPLIES TO EVERY RUN MADE WITH THE PREVIOUS VERSION. The step never
   removed anything for anyone, so there is nothing to check. How much it
   matters for a given dataset depends on the duplication rate of the
   libraries involved, which varies widely and is a number the old runs
   never produced.

2. QC SUMMARY (new rule, optional: par_general.qc_summary)
   qc_summary.sh -> qc_summary.R walks every pipeline stage and writes
   9.Run_Summary/run_summary.{tsv,txt}: per-sample read accounting, duplication,
   NRF, usable fragments, FRiP, TSS enrichment and ENCODE grades
   (ideal / acceptable / concerning), plus NOOP: flags when a filtering step
   removed exactly zero reads.

   KNOWN GAP, stated deliberately: the NOOP:remove_duplicates flag keys on
   dup_pct, which is NA when dup_metrics.tsv does not exist. So it CANNOT fire
   on runs made by the old rmdup-era pipeline -- exactly the runs that had the
   bug. The detector that works on any run is after_dedup == after_chrM.

3. MULTIQC (new rule, optional: par_general.run_multiqc)
   Runs MultiQC over the whole output tree into 9.Run_Summary/multiqc/.

4. ENCODE TSS ENRICHMENT (new rule: tss_enrich_encode)
   Runs ENCODE's own encode_task_tss_enrich.py inside ENCODE's container
   against human_refs/ENCFF493CCB.bed.gz (19,897 protein-coding GENCODE TSSs).

   THIS SCORE IS NOT COMPARABLE TO THE OLDER tss_enrichment RULE. That rule
   makes deepTools PROFILE PLOTS from a 50bp bigwig and an all-biotype Ensembl
   TSS set; this one makes the NUMBER, from the BAM at 10bp against ENCODE's
   protein-coding set. On the same library the two differed by more than 2x.
   ENCODE's <5 / 5-7 / >7 thresholds are calibrated on ENCODE's reference and
   may ONLY be applied to a score computed against it.

   The rule passes `--pwd` to apptainer. This is REQUIRED: the script writes a
   ~1.4 GB <prefix>.no_rg.bam relative to the process working directory, not
   into --out-dir. Without --pwd that lands in the pipeline folder.

5. ZERO-REMOVAL GUARDS on samtools_MAPQ_filter and samtools_remove_chrM
   Each now writes filter_metrics.tsv and warns loudly if the filter removed
   exactly 0 reads -- the failure mode that let the rmdup no-op hide for a year.
   samtools_remove_chrM previously had no log: directive at all; it has one now.

6. INVOCATION GUARD in modify_this.sh
   modify_this.sh derives all its paths from ${PWD} and CREATES config files
   that are missing, with no `set -e`. Running it from the wrong directory, or
   submitting it with sbatch, silently scattered a stray output directory,
   params.sh, runSnakefile.sh and an EMPTY config.yaml into the current
   directory, then launched a 24h job against them.
   Two filesystem checks now refuse both cases with distinct messages, before
   anything is written. Validated across 11 invocation scenarios.

7. RESOURCES: remove_duplicates raised to 4 CPUs / 20 GB.
   MEASURED, not guessed: peak RSS 6.76 GB, of which `sort -n` 3.46 GB and the
   coordinate `sort` 3.43 GB; markdup itself 0.01 GB because it streams and
   spills its mate buffer to disk. Memory is therefore roughly
   2 x threads x 768 MB and does NOT scale with library size -- but it DOES
   scale with `threads`, so raise one with the other.

8. slurm_status.sh + --parsable / --cluster-status in runSnakemakeWrapper.sh
   Lets Snakemake detect failed cluster jobs instead of hanging on them.

9. DEFAULT CHANGED: dryRun now ships as `true`.
   The Quick Start below has always said to dry-run first; the shipped default
   previously contradicted it.

NOT CHANGED, and worth knowing: the e-mail address in modify_this.sh and
runSnakefile.sh is the maintainer's. Set it to your own before a real run.


========================================
OVERVIEW
========================================
This pipeline processes paired-end bulk ATAC-seq FASTQ files through the following steps:

  1.  Adapter trimming                 (Trimmomatic)
  2.  Quality control                  (FastQC)
  3.  Alignment to genome              (Bowtie2)
  4.  MAPQ filtering                   (samtools)          [+ zero-removal guard]
  5.  Mitochondrial read removal       (samtools)          [+ zero-removal guard]
  6.  Duplicate removal                (samtools fixmate -m + markdup)   <- FIXED
  7.  Tn5 read shift correction        (awk + samtools)
  8.  Sorting, indexing, bigwig        (samtools + bamCoverage)
  9.  Peak calling                     (MACS2)
  10. Consensus peak generation        (bedtools)
  11. TSS enrichment PLOTS             (deeptools computeMatrix + plotProfile)
  12. TSS enrichment SCORE             (ENCODE encode_task_tss_enrich.py) <- NEW
  13. Fingerprint plot QC              (deeptools plotFingerprint)
  14. Fragment length distribution QC  (deeptools bamPEFragmentSize)
  15. FRiP score calculation           (bedtools + samtools)
  16. Read count matrix                (featureCounts)
  17. Run QC summary + ENCODE grading  (qc_summary.R)                    <- NEW
  18. MultiQC report                   (multiqc)                         <- NEW

Steps 17 and 18 are optional: qc_summary / run_multiqc in modify_this.sh.
Steps 11 and 12 are DIFFERENT MEASUREMENTS, not two views of one. See NOTES.

All steps are submitted as SLURM jobs and run in parallel where possible.

========================================
REQUIREMENTS
========================================
1. SLURM workload manager (HPC cluster).
2. Java (system-level, used by Trimmomatic JAR).
   Check with: java -version
3. Four conda environments with all required tools.
   See INSTALL_CONDA_ENV.txt for creation instructions.

   Default environment paths:
     atac_env_1    : /fast/AG_Bunina/software_2/conda_envs/atac_env_1
                     (snakemake=6.15.5, samtools=1.19.x, deeptools=3.5.5,
                      bedtools=2.31.1, fastqc=0.11.9, trimmomatic=0.39)
     atac_env_bt2  : /fast/AG_Bunina/software_2/conda_envs/atac_env_bt2
                     (bowtie2=2.3.4.3)
     atac_env_subread : /fast/AG_Bunina/software_2/conda_envs/atac_env_subread
                     (subread=2.0.3 — featureCounts)
     macs2_env     : /fast/AG_Bunina/software_2/conda_envs/macs2_env
                     (macs2=2.2.7.1)

4. Apptainer, for the ENCODE TSS score (step 12).
   Container: /fast/AG_Bunina/software_2/container_images/encode_atac_v1.7.1.sif

   NOTE: snakemake 6.15.5 is required. The pipeline is NOT compatible with
   snakemake 7.x.x — do not upgrade.

========================================
STEP 0 — VERIFY RAW DATA INTEGRITY (BEFORE ANYTHING ELSE)
========================================
Before merging or running the pipeline, verify that all raw FASTQ files
were received intact from the sequencing facility using their provided
MD5 checksum files.

Run from within the pipeline folder:

    bash verify_md5.sh /path/to/raw/sequencing/folder

Example:
    cd /fast/AG_Bunina/snakemake_pipelines/bunina_lab_atac
    bash verify_md5.sh /fast/AG_Bunina/Sequencing_results/your_run_folder

The script will check every FASTQ file against its .md5 checksum and
produce a log file in the pipeline folder with a full pass/fail report.

    - ALL OK              → safe to proceed to merging and the pipeline.
    - FAILURES DETECTED   → do NOT proceed. Contact the sequencing facility
                            and provide the log file.

Note: the raw sequencing folder is never modified by this script.

========================================
QUICK START
========================================
1. Copy the pipeline folder to your desired location:
      cp -rP /fast/AG_Bunina/snakemake_pipelines/bunina_lab_atacseq_conda /your/destination/

2. Change into the pipeline directory:
      cd /your/destination/bunina_lab_atacseq_conda

   The pipeline MUST be run from inside its own folder. modify_this.sh now
   refuses to run from anywhere else, and refuses to be submitted with sbatch.

3. Copy or symlink your FASTQ files into the test_data/ folder,
   OR set input_dir in modify_this.sh to your FASTQ directory.

4. Open modify_this.sh and set your parameters:
      vim modify_this.sh
   At minimum: email (ships as the maintainer's), input_dir, samples.

5. Dry run. dryRun=true is the SHIPPED DEFAULT, so just:
      bash modify_this.sh

6. If the dry run looks correct, set dryRun=false and run it again:
      bash modify_this.sh

========================================
FILE STRUCTURE
========================================
bunina_lab_atacseq_conda/
├── modify_this.sh           <- THE ONLY FILE YOU NEED TO EDIT
├── Snakefile_PE.sh          <- Pipeline workflow logic (do not edit)
├── config.yaml              <- Pipeline configuration (auto-updated by modify_this.sh)
├── params.sh                <- Runtime parameters (auto-updated by modify_this.sh)
├── runSnakefile.sh          <- SLURM submission script (auto-updated by modify_this.sh)
├── runSnakemakeWrapper.sh   <- Snakemake execution wrapper (do not edit)
├── cluster_resource.yaml    <- SLURM resource specifications per rule (do not edit)
├── human_refs/              <- Reference files (blacklist BED, Ensembl TSS BED,
│                              and ENCFF493CCB.bed.gz for the ENCODE TSS score)
├── qc_summary.sh           <- Wrapper for qc_summary.R (do not edit)
├── qc_summary.R            <- Per-stage read accounting + ENCODE grading
├── slurm_status.sh         <- Cluster-status helper for Snakemake (do not edit)
├── test_data/               <- Symlinks to example FASTQ files for testing
├── verify_md5.sh            <- MD5 checksum verification utility
├── merge_the_input_files.sh <- Lane-merging utility for multi-lane data
├── merge_the_input_files-EXAMPLE_symlink_staging.sh
│                            <- WORKED EXAMPLE from one project: symlink-only
│                               staging. Not a template; see its header.
├── INSTALL_CONDA_ENV.txt    <- Instructions for creating the conda environments
└── README.txt               <- This file

========================================
SAMPLE NAMING CONVENTION
========================================
FASTQ files must follow this naming pattern:
   {SAMPLE_ID}_R1.fastq.gz
   {SAMPLE_ID}_R2.fastq.gz

Examples:
   D19_R1.fastq.gz   D19_R2.fastq.gz
   D20_R1.fastq.gz   D20_R2.fastq.gz

If your files come from multiple sequencing lanes, use the provided
merge_the_input_files.sh script to merge and rename them first.

========================================
PARAMETERS (modify_this.sh)
========================================
Only edit modify_this.sh. Parameters are grouped into three sections:

--- SECTION 1: ALWAYS CHANGE ---
  dryRun        true for a test run, false for the real run.
                SHIPPED DEFAULT IS NOW true.
  email         Your email address for SLURM job notifications.
                SHIPS AS THE MAINTAINER'S — change it.
  input_dir     Path to the folder containing your FASTQ files.
  samples       List of sample IDs matching your FASTQ file prefixes.
                Example: samples=(D19 D20 D43 D44)

--- SECTION 2: CHANGE IF NEEDED ---
  outdir             Output directory (default: test_snakemake_out/ inside pipeline folder).
  nCores             Maximum concurrent SLURM jobs (default: 8).
  qc_summary         true/false — run summary table, step 17.            [NEW]
  run_multiqc        true/false — MultiQC report, step 18.               [NEW]
  GENOMELOC          Path to Bowtie2 genome index base (default: hg38 GRCh38 no-alt).
  tss_bed_file       TSS BED for the deeptools PROFILE PLOTS (default: hg38 Ensembl 107).
  encode_tss_bed     TSS BED for the ENCODE SCORE                        [NEW]
                     (default: human_refs/ENCFF493CCB.bed.gz).
  encode_sif         ENCODE apptainer container.                         [NEW]
  read_len           SEQUENCING read length, NOT post-trim (default 151). [NEW]
                     ENCODE shifts reads by -read_len/2 onto the Tn5 cut
                     site; a wrong value shifts the TSS score.
  blacklist_bed_file Path to hg38 blacklist BED file (default: ENCODE hg38-blacklist.v2).

--- DO NOT CHANGE ---
  All four conda environment paths and derived tool paths are set automatically.
  If you moved or recreated a conda environment, update only the relevant
  conda_atac_env_1 / conda_atac_bt2 / conda_atac_subread / conda_macs2_env
  variable in the DO NOT CHANGE block.

========================================
OUTPUT STRUCTURE
========================================
outdir/
├── 1.Trimming/              <- Trimmed FASTQ files (paired only; unpaired discarded)
├── 2.FastQC/                <- FastQC reports (.zip) for trimmed reads
├── 3.ALIGN/                 <- Bowtie2 alignment BAM files
├── 4.Postalignment/
│   ├── MAPQdir/             <- MAPQ-filtered BAMs (MAPQ >= 10)
│   │                           + filter_metrics.tsv                  [NEW]
│   ├── chrM/                <- Mitochondrial-read-removed BAMs
│   │                           + filter_metrics.tsv                  [NEW]
│   ├── RMdup/               <- Deduplicated BAMs, plus:          [CHANGED]
│   │                           *.q10.rmcM.markdup.bt2_s.bam
│   │                             duplicates MARKED (0x400), all reads kept.
│   │                             Retained on purpose: the decision stays
│   │                             reversible and auditable. ~size of input.
│   │                           *.q10.rmcM.rmDUP.bt2_s.bam
│   │                             duplicates REMOVED — this is what goes downstream.
│   │                           *.dup_metrics.tsv  *.markdup_stats.txt
│   └── adjustRSS/           <- Tn5 shift statistics and CSV files
├── 5.FINAL_OUTPUT/          <- Final analysis-ready BAMs, BAM indices, bigwig files
├── 6.MACS2_peaks/           <- Per-sample narrowPeak files, consensus peaks BED
├── 7.Postalignment_QC/
│   ├── TSS_results/
│   │   ├── TSS_matrices/          <- deeptools computeMatrix output
│   │   ├── TSS_enrichment_plots/  <- deeptools PROFILE PLOTS
│   │   └── encode/                <- ENCODE TSS SCORE + plots       [NEW]
│   │                                 *.tss_enrich.qc  = the number
│   ├── Frag_length_dist/    <- Fragment length distribution plots
│   ├── Frip_scores/         <- Per-sample FRiP scores and merged TSV
│   └── Fingerprint_scores/  <- Fingerprint plots
├── 8.FeatureCounts/         <- SAF file and consensus peak count matrix
├── 9.Run_Summary/                                                    [NEW]
│   ├── run_summary.tsv      <- machine-readable per-sample QC
│   ├── run_summary.txt      <- same table, aligned, with ENCODE thresholds
│   │                           and NOOP/LOW_* flags. READ THIS FIRST.
│   └── multiqc/             <- MultiQC report (multiqc_report.html)
└── Logs_and_Benchmarks/     <- Log files for all pipeline steps

========================================
REFERENCE FILES
========================================
Genome index (Bowtie2):
    /fast/AG_Bunina/annotations/hg38/GRCh38_noalt_as/GRCh38_noalt_as

TSS BED file, deeptools profile plots (Ensembl GRCh38.107):
    human_refs/ensembl_tss_GRCh38.107.bed

TSS BED file, ENCODE score (19,897 protein-coding GENCODE TSSs):   [NEW]
    human_refs/ENCFF493CCB.bed.gz

Blacklist BED file (ENCODE hg38-blacklist.v2):
    human_refs/hg38-blacklist.v2.bed

ENCODE apptainer container (TSS score):                            [NEW]
    /fast/AG_Bunina/software_2/container_images/encode_atac_v1.7.1.sif

========================================
NOTES
========================================
- Always run a dry run (dryRun=true) before the real run to check that all
  paths and sample names are correctly resolved. It is now the shipped default.
- SET email TO YOUR OWN ADDRESS. It ships as the maintainer's, in both
  modify_this.sh and runSnakefile.sh.
- Run modify_this.sh with bash, FROM INSIDE the pipeline folder. It refuses
  anything else. Previously, running it elsewhere scattered a stray output
  directory, params.sh, runSnakefile.sh and an EMPTY config.yaml into whatever
  directory you happened to be in.
- THE TWO TSS NUMBERS ARE NOT COMPARABLE. Step 11 makes deeptools profile
  plots from a 50bp bigwig against an all-biotype Ensembl TSS set; step 12
  makes a NUMBER, from the BAM at 10bp against ENCODE's protein-coding set.
  On the same library the two differ by more than 2x. ENCODE's <5 / 5-7 / >7
  thresholds apply ONLY to the step-12 score. Do not compare a TSS value from
  an older run against a new one.
- READ 9.Run_Summary/run_summary.txt AFTER EVERY RUN. A NOOP: flag means a
  filtering step removed exactly zero reads — the failure mode that hid the
  old rmdup bug for a year. Investigate any NOOP immediately.
- FASTQ files in test_data/ are symlinks. Reference files in human_refs/ are
  REAL FILES (corrected 2026-10-23 — the previous claim that they were symlinks
  was wrong), so the folder is self-contained apart from test_data/.
  The original files are protected and will not be affected if this folder is deleted.
- The pipeline is designed for hg38 (GRCh38) by default. For other genomes,
  update GENOMELOC, tss_bed_file, encode_tss_bed and blacklist_bed_file in
  modify_this.sh.
- snakemake 6.15.5 is required. Do not upgrade — the pipeline is not compatible
  with snakemake 7.x.x.
- The four-environment conda architecture (atac_env_1, atac_env_bt2,
  atac_env_subread, macs2_env) is required due to irreconcilable dependency
  conflicts between old and new tool versions. See INSTALL_CONDA_ENV.txt.
- For questions or issues, contact: yusufenes.kazci@mdc-berlin.de
