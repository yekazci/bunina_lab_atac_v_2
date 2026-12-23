#!/usr/bin/env bash
# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : slurm_status.sh
# PURPOSE: Tell Snakemake whether a submitted SLURM job is still running, has
#          succeeded, or has failed. Passed to Snakemake via --cluster-status.
#
# WHY IT EXISTS: without --cluster-status, Snakemake decides a job's fate ONLY
#          from marker files that the job itself writes (.jobfinished /
#          .jobfailed). When SLURM kills a job — TIMEOUT, OOM, node failure —
#          the job dies before writing either marker, so Snakemake waits
#          forever: no error, no progress. That is the 8.6-hour hang observed
#          in the A6383 RNA run (claude_reports/pipeline_run_A6383_stall_diagnosis.md).
#
#          It also means --restart-times never fires, because a failure that is
#          never detected cannot be retried.
#
# USAGE  : Snakemake calls this with one argument, the SLURM job ID, and reads
#          exactly one word from stdout: "running", "success" or "failed".
#          Not run by hand.
#
# NOTE   : sacct is the system SLURM client (/usr/bin/sacct), as are sbatch and
#          squeue. That is correct and unavoidable — the scheduler client must
#          be the one that talks to this cluster's slurmdbd.
# ══════════════════════════════════════════════════════════════════════════════

jobid="$1"
# arg 1: the SLURM job ID, supplied by Snakemake.

state=$(sacct -j "${jobid}" --format=State --noheader --parsable2 2>/dev/null | head -1)
# --format=State  : we only need the state column.
# --noheader      : omit the header row so the first line IS the state.
# --parsable2     : pipe-delimited, no trailing delimiter — stable to parse.
# head -1         : sacct lists the job and its sub-steps (.batch, .extern);
#                   the FIRST row is the job itself, which is the one we want.
# 2>/dev/null     : a transient sacct/slurmdbd hiccup must not print noise into
#                   the single word Snakemake is parsing.

case "${state}" in
  COMPLETED*)
    echo success
    ;;
  RUNNING*|PENDING*|COMPLETING*|CONFIGURING*|SUSPENDED*|RESIZING*|REQUEUED*|"")
    echo running
    ;;
    # THE EMPTY CASE IS LOAD-BEARING. For a few seconds after submission sacct
    # has no record of the job yet and returns nothing. Mapping that to "failed"
    # would make Snakemake abandon jobs that are perfectly healthy — the usual
    # way this script gets written wrong. Unknown-yet means still running.
  *)
    echo failed
    ;;
    # Everything else — FAILED, TIMEOUT, CANCELLED, OUT_OF_MEMORY, NODE_FAIL,
    # BOOT_FAIL, DEADLINE, PREEMPTED — is a real failure. Snakemake can now see
    # it, report it, and apply --restart-times.
esac
