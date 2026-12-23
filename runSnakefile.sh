#!/usr/bin/env bash
# This tells the OS to run this script with bash, found at whatever path env reports.

#SBATCH --job-name=bulk_atacseq
# job-name: the name shown in the SLURM queue (squeue). Keep it short and descriptive.

#SBATCH --mail-user=yusufenes.kazci@mdc-berlin.de
# mail-user: fallback email address for SLURM notifications.
# This is overridden dynamically by the --mail-user flag passed via sbatch
# in modify_this.sh. Update modify_this.sh to change the email, not this line.

#SBATCH --mail-type=BEGIN,END,FAIL
# mail-type: send email when the job starts, ends, or fails.

#SBATCH --output=slurm_output_%j.txt
# output: path for the standard output log. %j is replaced by the SLURM job ID.
# Each submission gets a uniquely named log file.

#SBATCH --error=slurm_error_%j.txt
# error: path for the standard error log. Separate from stdout so errors are easy to find.

#SBATCH --time=24:00:00
# time: maximum wall-clock time before SLURM kills this job.
# 24 hours is a safe upper bound for the full ATAC-seq pipeline on a typical cohort.

#SBATCH --mem=32G
# mem: total RAM requested for the Snakemake orchestrator job itself.
# Individual rule jobs request their own memory via cluster_resource.yaml.

#SBATCH --cpus-per-task=2
# cpus-per-task: cores for the Snakemake orchestrator. 2 is sufficient —
# the orchestrator only dispatches jobs, it does not run tools itself.

#SBATCH --gres=localtmp:10G
# gres: temporary local storage. Always required on this HPC — the default
# 100 MB is insufficient for even lightweight orchestration tasks.

#SBATCH --export=ALL
# export: export all environment variables from the submitting shell to the job.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : runSnakefile.sh
# PURPOSE: SLURM job script for the ATAC-seq Snakemake pipeline.
#          Sources params.sh to load all runtime parameters, then sources
#          runSnakemakeWrapper.sh to execute Snakemake on the cluster.
#          This script is submitted by modify_this.sh via sbatch and must
#          never be run directly by the user.
#
# INPUTS :
#   - params.sh         : runtime parameters (sourced below).
#   - config.yaml       : pipeline configuration (path defined in params.sh).
#   - Snakefile_PE.sh   : workflow logic (path defined in params.sh).
#   - cluster_resource.yaml : per-rule SLURM resource specs (path in params.sh).
#
# OUTPUTS:
#   - All pipeline outputs as defined in config.yaml outdir.
#   - slurm_output_%j.txt and slurm_error_%j.txt in the pipeline directory.
#
# NOTES  :
#   - pipeline_dir is set automatically by modify_this.sh before submission.
#     Do not edit it manually here.
#   - All tool paths are sourced from params.sh, which inherits them from
#     modify_this.sh. No tool paths are hardcoded in this script.
# ══════════════════════════════════════════════════════════════════════════════

########################
# PATHS AND PARAMETERS #
########################

# Absolute path to the pipeline folder.
# This is set automatically by modify_this.sh before each sbatch call.
# Do not edit this line manually.
pipeline_dir="/fast/AG_Bunina/Yusuf/Project_Endothelial_and_Stroke/Datasets/HCMEC/bulk_atac_analysis/25_08_26/pipelines/for_group_shipment_bunina_lab_atac_24_10_2026_at_16_50"

# We source params.sh to load all runtime parameters into this job's environment.
# params.sh defines: configFile, snakefile, clusterConfig, nCores, dryRun,
# snakemakeLoc. All downstream scripts depend on these variables.
. "${pipeline_dir}/params.sh"

########################
# RUN AUTOMATED SCRIPT #
########################

# We source runSnakemakeWrapper.sh to execute Snakemake with the parameters
# loaded above. Sourcing (. script) rather than executing (bash script) ensures
# all variables from params.sh are visible inside the wrapper.
. "${pipeline_dir}/runSnakemakeWrapper.sh"
