#!/bin/bash
# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : qc_summary.sh
# PURPOSE: Thin wrapper around qc_summary.R. Holds NO scientific logic -- it only
#          prepares a clean R environment and invokes the interpreter by absolute path.
#
# WHY A WRAPPER AT ALL: this cluster leaks Guix R library paths into the shell via
#          R_LIBS / R_LIBS_USER / R_LIBS_SITE. Verified on 2026-10-20: without the unset
#          below, the first entry of .libPaths() inside r_homer_plot_env resolves to a
#          DIFFERENT environment's library (conda_based_r45_main_rlibs). The convention is
#          documented in CONDA_R_ENV_NOTES.txt of the HOMER pipeline and is followed here
#          verbatim: unset the vars, call Rscript by absolute path, use --vanilla, and let
#          the R script set .libPaths() itself as its first line.
#
#          The conda environment is NEVER activated.
# ══════════════════════════════════════════════════════════════════════════════
set -euo pipefail

rscript=""; outdir=""; samples=""; out_tsv=""; out_txt=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --rscript)  rscript="$2";  shift 2 ;;
    --outdir)   outdir="$2";   shift 2 ;;
    --samples)  samples="$2";  shift 2 ;;
    --out-tsv)  out_tsv="$2";  shift 2 ;;
    --out-txt)  out_txt="$2";  shift 2 ;;
    *) echo "ERROR: unknown argument '$1'" >&2; exit 1 ;;
  esac
done

for v in rscript outdir samples out_tsv out_txt; do
  if [[ -z "${!v}" ]]; then echo "ERROR: --${v//_/-} is required" >&2; exit 1; fi
done

# Mirrors verify_executable() in the HOMER pipeline's run_homer.sh: fail with a clear
# message here rather than letting R fail obscurely later.
if [[ ! -x "${rscript}" ]]; then
  echo "ERROR: Rscript not found or not executable: ${rscript}" >&2
  echo "       Check par_postalign_qc.rscriptLoc in config.yaml." >&2
  exit 1
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
r_script="${script_dir}/qc_summary.R"
if [[ ! -f "${r_script}" ]]; then
  echo "ERROR: qc_summary.R not found beside this wrapper: ${r_script}" >&2
  exit 1
fi

# CRITICAL -- see header.
unset R_LIBS R_LIBS_USER R_LIBS_SITE

echo "[$(date '+%F %T')] qc_summary: $(basename "${rscript}") on ${outdir}"
"${rscript}" --vanilla "${r_script}" \
  --outdir  "${outdir}" \
  --samples "${samples}" \
  --out-tsv "${out_tsv}" \
  --out-txt "${out_txt}"
echo "[$(date '+%F %T')] qc_summary: done"
