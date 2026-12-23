#!/usr/bin/env bash
# This tells the OS to run this script with bash, found at whatever path env reports.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : runSnakemakeWrapper.sh
# PURPOSE: Execute Snakemake for the ATAC-seq pipeline, either in dry-run
#          mode (simulation only) or real mode (cluster job submission).
#          This script is sourced by runSnakefile.sh inside the SLURM job
#          and must never be run directly by the user.
#
# REQUIRES (sourced from params.sh via runSnakefile.sh):
#   - snakemakeLoc : full path to the snakemake binary (atac_env_1).
#   - dryRun       : boolean — true = dry run, false = real run.
#   - nCores       : maximum concurrent cluster jobs.
#   - snakefile    : full path to Snakefile_PE.sh.
#   - configFile   : full path to config.yaml.
#   - clusterConfig: full path to cluster_resource.yaml.
#
# NOTES  :
#   - snakemake 6.15.5 is required. This pipeline is NOT compatible with
#     snakemake 7.x.x — do not upgrade the snakemakeLoc binary.
#   - All tool calls within Snakemake rules use full absolute paths from
#     config.yaml. No tool is called by bare name inside the rules.
#   - The --gres flag in the cluster string passes localtmp requests from
#     cluster_resource.yaml to each SLURM rule job. This is mandatory on
#     this HPC — the default 100 MB localtmp is insufficient.
# ══════════════════════════════════════════════════════════════════════════════

# We create log directories for each Snakemake rule before the pipeline starts.
# Snakemake does not create these automatically and will fail if they are absent.
for dir in \
  adapter_trim \
  fastqc \
  ALIGN \
  samtools_MAPQ_filter \
  samtools_remove_chrM \
  remove_duplicates \
  adjust_RSS \
  bigwig \
  call_peaks_macs2 \
  consensus_peaks \
  tss_enrichment \
  fingerprint_plot \
  fragment_length_distribution \
  frip_score \
  merge_frip_scores \
  featureCounts
do
  mkdir -p "snakemake_logs/${dir}"
  # mkdir -p: create the log subdirectory; do not fail if it already exists.
done

# We check whether dryRun is set to true and branch accordingly.
# In dry-run mode, Snakemake prints the jobs it would execute without running them.
# In real mode, Snakemake submits each rule as an independent SLURM job.

if [[ "${dryRun}" == true ]]; then
  # Dry-run mode: simulate the workflow without executing any jobs.
  # --cluster sbatch : use sbatch as the cluster submission command.
  # --jobs           : maximum concurrent jobs (used for display in dry-run).
  # -s               : path to the Snakefile.
  # --configfile     : path to config.yaml.
  # --dryrun         : simulate only — no jobs are submitted.
  # --cores 1        : required by Snakemake even in dry-run mode.
  "${snakemakeLoc}" \
    --cluster sbatch \
    --jobs "${nCores}" \
    -s "${snakefile}" \
    --configfile "${configFile}" \
    --dryrun \
    --cores 1

else
  # Real mode: submit each rule as an independent SLURM job.
  # --cluster        : the sbatch command string passed to each rule job.
  #   {cluster.nCPUs}  : CPU count from cluster_resource.yaml for this rule.
  #   {cluster.memory} : RAM in MB from cluster_resource.yaml for this rule.
  #   {cluster.gres}   : localtmp request from cluster_resource.yaml.
  #                      Mandatory on this HPC — default 100 MB is too small.
  #   {cluster.maxTime}: wall-clock time limit from cluster_resource.yaml.
  #   {cluster.name}   : job name, set dynamically per rule and wildcard.
  #   {cluster.output} : stdout log path per rule.
  #   {cluster.error}  : stderr log path per rule.
  # --jobs 96        : maximum concurrent cluster jobs across all rules.
  # -s               : path to the Snakefile.
  # --restart-times 3: retry failed jobs up to 3 times before giving up.
  # --cluster-config : path to cluster_resource.yaml for per-rule resources.
  # --configfile     : path to config.yaml for pipeline parameters.
  # --latency-wait 60: wait up to 60 seconds for output files to appear on the
  #                    shared filesystem after a job completes. Prevents false
  #                    failures caused by NFS latency on this HPC.
  # --rerun-incomplete: re-run any rule whose output files are incomplete,
  #                    e.g. from a previously interrupted run.
  # --keep-going     : if one rule fails, continue running independent rules
  #                    rather than stopping the entire pipeline immediately.
  "${snakemakeLoc}" \
    --cluster 'sbatch --parsable --cpus-per-task={cluster.nCPUs} --mem={cluster.memory} --gres={cluster.gres} --time={cluster.maxTime} --job-name={cluster.name} --output={cluster.output} -e {cluster.error}' \
    --jobs 96 \
    -s "${snakefile}" \
    --restart-times 3 \
    --cluster-status "${pipeline_dir}/slurm_status.sh" \
    --cluster-config "${clusterConfig}" \
    --configfile "${configFile}" \
    --latency-wait 60 \
    --rerun-incomplete \
    --keep-going

fi
