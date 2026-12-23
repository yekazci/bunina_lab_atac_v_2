# Bunina Lab bulk ATAC-seq pipeline (v2, paired-end)

This pipeline takes paired-end ATAC-seq FASTQ files as input and returns a consensus-peak count matrix with
per-sample QC graded against ENCODE thresholds. It was built with Snakemake, and it runs on SLURM.

## What it does

18 steps. Snakemake submits them as SLURM jobs and runs in parallel wherever the dependency
graph allows.

| | step | tool |
|---|---|---|
| 1-3 | adapter trimming, FastQC, alignment | Trimmomatic, FastQC, Bowtie2 |
| 4-5 | MAPQ filter, mitochondrial read removal | samtools |
| 6 | duplicate removal | `samtools fixmate -m` + `markdup` |
| 7-8 | Tn5 shift correction, sorting, bigwig | awk, samtools, deeptools |
| 9-10 | peak calling, consensus peaks | MACS2, bedtools |
| 11-15 | TSS enrichment, fingerprint, fragment length, FRiP | deeptools, ENCODE, bedtools |
| 16 | read count matrix | featureCounts |
| 17-18 | QC summary with ENCODE grading, aggregate report | custom R, MultiQC |

Output lands in a numbered tree, `1.Trimming/` through `9.Run_Summary/`. Read
`9.Run_Summary/run_summary.txt` first. One row per sample, ENCODE thresholds applied, with
flags raised where a step removed nothing or a metric fell short.

## What changed in v2?

v1 removed duplicates with `samtools rmdup -s`. That command does nothing on paired-end data.
It ran, exited zero, and left every duplicate in place, so everything downstream was computed
on duplicate-inflated libraries. v2 uses `samtools fixmate -m` followed by `markdup`. Across
24 libraries the fix removed 18 to 31 percent of reads.

In this version, I tried to make any potential bug not to be missed but to crash. So, hopefully, in v2, that
kind of failure will be visible:

- `RMdup/` keeps the marked BAM beside the deduplicated one, so the call stays auditable
  instead of having to be trusted.
- The MAPQ and chrM filters write `filter_metrics.tsv` and raise a `NOOP` flag when they
  remove nothing. That flag is what would have caught the original bug.
- `qc_summary.R` grades every sample against ENCODE thresholds rather than printing raw
  numbers and leaving the reader to judge.

## TSS enrichment, and why it runs in a container

v1 computed TSS enrichment in R from 50 bp bigwigs. The arithmetic was correct, reproducing
deeptools' own aggregation to the decimal. The inputs were not.

Measuring one library and changing one variable at a time:

| what was measured | score |
|---|---|
| local R, 50 bp bigwig, Ensembl TSS | 11.63 |
| ENCODE script, our BAM, Ensembl TSS | 17.18 |
| ENCODE script, our BAM, ENCODE TSS | 25.97 |

Two inputs explain the gap. `bamCoverage --binSize 50` turns coverage into a 50 bp step
function, which flattens the nucleosome-free peak that the score takes its maximum over.
ENCODE instead reads the BAM at 10 bp with reads shifted onto the Tn5 cut site. The
annotation accounts for most of the rest.

Rebuilding bigwigs at 10 bp for QC alone would still have been an approximation, so v2 runs
ENCODE's own `encode_task_tss_enrich.py` inside ENCODE's published image:

```bash
apptainer build encode_atac_v1.7.1.sif \
  docker://quay.io/encode-dcc/atac-seq-pipeline:v1.7.1
```

Point `modify_this.sh` at the image. Two details in that rule took some finding. The input
must be the deduplicated unshifted BAM, because ENCODE's script applies its own read shift
and feeding it the already Tn5-shifted BAM would shift twice. And `chrom.sizes` comes from
the BAM header rather than from ENCODE, because a contig naming mismatch (`chrMT` against
`chrM`) produced negative coordinates on the first attempt.

This gives an ENCODE-compliant method.

## Requirements

SLURM, conda, Java for the Trimmomatic JAR, and Apptainer for the TSS step. Setup is in
`INSTALL_CONDA_ENV.txt` and `CONDA_ENV_NOTES.md`. `human_refs/` ships the hg38 blacklist and
Ensembl TSS reference, with provenance recorded in `read_me.txt`.

## Quick start

```bash
nano params.sh        # FASTQ directory, output directory
nano config.yaml      # sample names, parameters
nano modify_this.sh   # optional steps, container path
bash runSnakefile.sh
```

`slurm_status.sh` reports job state. `verify_md5.sh` checks inputs before a run starts.

## Limits

Paired-end and hg38 only. Single-end would need a separate Snakefile.

`test_data/` holds symlinks to FASTQs kept outside the repository, so the bundled test will
not run from a fresh clone.

Steps 17 and 18 are optional, toggled in `modify_this.sh`.

## Credit

Builds on Trimmomatic, FastQC, Bowtie2, samtools, MACS2, bedtools, deeptools, featureCounts
and MultiQC, and uses the ENCODE ATAC-seq pipeline's TSS enrichment script. Please cite them.
