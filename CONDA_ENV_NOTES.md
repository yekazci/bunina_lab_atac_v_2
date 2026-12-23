# CONDA Environment Notes — Bunina Lab ATAC-seq Pipeline

**Author:** ykazci
**Created:** June 2026
**Pipeline:** bunina_lab_atac (conda version)

---

## Overview

This pipeline uses four separate conda environments. A single unified environment
is not possible because macs2=2.2.7.1 requires old Python ABI incompatible with
the modern tool stack, and bowtie2=2.3.4.3 / subread=2.0.3 require old zlib builds
that conflict with each other and deeptools/samtools when combined in one environment.

The four-environment architecture is the minimum required to install all tools at
their exact provenance versions.

---

## Environment 1: atac_env_1

**Path:**
```
/fast/AG_Bunina/software_2/conda_envs/atac_env_1
```

**Purpose:** Primary environment. Contains snakemake, samtools, deeptools, bedtools,
fastqc, and trimmomatic. Used for the majority of pipeline rules.

**Installed software and confirmed versions:**

| Tool | Requested | Installed | Verified |
|---|---|---|---|
| snakemake | 6.15.5 | 6.15.5 | `snakemake --version` |
| samtools | 1.19 | 1.19.2 | `samtools --version` |
| bamCoverage (deeptools) | 3.5.5 | 3.5.5 | `bamCoverage --version` |
| bedtools | 2.31.1 | 2.31.1 | `bedtools --version` |
| fastqc | 0.11.9 | 0.11.9 | `fastqc --version` |
| trimmomatic | 0.39 | 0.39 | `trimmomatic -version` |

**Note on samtools version:** samtools installed as 1.19.2 (patch release of 1.19).
This is expected and correct — the patch version does not affect any biological result.
The conda solver selected 1.19.2 as the closest available build to the requested 1.19.

**Trimmomatic adapter file location:**
```
/fast/AG_Bunina/software_2/conda_envs/atac_env_1/share/trimmomatic/adapters/NexteraPE-PE.fa
```
Verified identical (byte-for-byte) to the adapter file in the provenance pipeline:
`/fast/AG_Bunina/software_2/Trimmomatic-0.39/adapters/NexteraPE-PE.fa`

**Recreation command:**
```bash
conda create -p /fast/AG_Bunina/software_2/conda_envs/atac_env_1 \
  -c conda-forge -c bioconda \
  "samtools=1.19" \
  "deeptools=3.5.5" \
  "snakemake=6.15.5" \
  "fastqc=0.11.9" \
  "trimmomatic=0.39" \
  "bedtools=2.31.1"
```

**Known issues:** None.

---

## Environment 2: atac_env_bt2

**Path:**
```
/fast/AG_Bunina/software_2/conda_envs/atac_env_bt2
```

**Purpose:** Bowtie2 alignment only. Isolated because bowtie2=2.3.4.3 requires
old zlib builds that conflict with the modern tool stack in atac_env_1.

**Installed software and confirmed versions:**

| Tool | Requested | Installed | Verified |
|---|---|---|---|
| bowtie2 | 2.3.4.3 | 2.3.4.3 | `bowtie2 --version` |

**Recreation command:**
```bash
conda create -p /fast/AG_Bunina/software_2/conda_envs/atac_env_bt2 \
  -c conda-forge -c bioconda \
  "bowtie2=2.3.4.3"
```

**Known issues:**
- bowtie2=2.3.4.3 requires Python ≤3.7 and old zlib <1.3.0. These requirements
  are incompatible with deeptools=3.5.5 (requires Python ≥3.8) and samtools=1.19
  (requires modern openssl via htslib). This is why bowtie2 must be isolated.

---

## Environment 3: atac_env_subread

**Path:**
```
/fast/AG_Bunina/software_2/conda_envs/atac_env_subread
```

**Purpose:** featureCounts (subread) only. Isolated for the same zlib reason as bowtie2.

**Installed software and confirmed versions:**

| Tool | Requested | Installed | Verified |
|---|---|---|---|
| subread (featureCounts) | 2.0.3 | 2.0.3 | `featureCounts -v` |

**Recreation command:**
```bash
conda create -p /fast/AG_Bunina/software_2/conda_envs/atac_env_subread \
  -c conda-forge -c bioconda \
  "subread=2.0.3"
```

**Known issues:**
- subread=2.0.3 requires zlib >=1.2.13,<1.3.0 as a standalone package. This build
  conflicts with the modern zlib stack pulled by deeptools and samtools. Isolation
  into its own environment resolves the conflict.

---

## Environment 4: macs2_env

**Path:**
```
/fast/AG_Bunina/software_2/conda_envs/macs2_env
```

**Purpose:** MACS2 peak calling only. Pre-existing environment from the previous
ATAC-seq pipeline — not recreated for this pipeline. Do NOT modify or reinstall.

**Installed software and confirmed versions:**

| Tool | Requested | Installed | Verified |
|---|---|---|---|
| macs2 | 2.2.7.1 | 2.2.7.1 | `macs2 --version` |

**Recreation command (only if env is lost or corrupted):**
```bash
conda create -p /fast/AG_Bunina/software_2/conda_envs/macs2_env \
  -c conda-forge -c bioconda \
  "macs2=2.2.7.1"
```

**Known issues:**
- macs2=2.2.7.1 requires old Python ABI (3.6/3.7/3.8/3.9) incompatible with
  all other tools in this pipeline. Must remain in its own isolated environment.
- macs2 can be difficult to install on systems with different glibc versions.
  If installation fails on a new HPC, install macs2 via pip inside a Python 3.9
  virtual environment as a fallback.

---

## Dependency conflict summary

The following table explains why each tool required its own environment:

| Conflict | Cause |
|---|---|
| bowtie2=2.3.4.3 vs deeptools/samtools | bowtie2 requires Python ≤3.7 and zlib <1.3.0; deeptools requires Python ≥3.8; samtools requires modern openssl |
| subread=2.0.3 vs deeptools/samtools | subread requires old standalone zlib <1.3.0 build no longer coexisting with modern packages |
| macs2=2.2.7.1 vs everything | macs2 requires old Python ABI (cp36/cp37/cp38/cp39) incompatible with modern Python stack |

All conflicts were confirmed empirically via conda solver error output on June 2026.
The minimum number of environments required to install all tools at exact provenance
versions is four.

---

## Version provenance

All tool versions were matched to the Guix profile used in the previous ATAC-seq pipeline:

```
/fast/AG_Bunina/common_guix_profiles/bulk_atac
```

Guix profile package list (recorded June 2026):
```
bowtie2         2.3.4.3   (Guix package name: bowtie)
samtools        1.19
deeptools       3.5.5     (Guix package name: python-deeptools)
bedtools        2.31.1
subread         2.0.3
fastqc          0.11.9
snakemake       6.15.5
macs2           2.2.7.1   (from separate macs2_env, pre-existing)
trimmomatic     0.39      (carried over from rnaseq_env, not in Guix profile)
```

**Snakemake version note:** The pipeline uses snakemake=6.15.5, NOT 7.x.x.
The pipeline is not compatible with snakemake 7.x.x. Do not upgrade.
