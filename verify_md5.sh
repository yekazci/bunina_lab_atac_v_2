#!/usr/bin/env bash
# this tells the OS to run this script with bash, found at whatever path env reports.
# using /usr/bin/env bash instead of /bin/bash makes this portable across machines
# where bash may live in a different location.

set -euo pipefail
# set -e  : exit immediately if any command returns a non-zero exit code.
#           without this, bash continues past failures silently.
# set -u  : treat unset variables as errors and exit.
#           without this, a typo in a variable name silently expands to empty string.
# set -o pipefail : if any command in a pipe fails, the whole pipe fails.
#           without this, "failing_command | tee output.txt" reports success
#           because tee succeeded even though the upstream command did not.
# together these three settings make bash behave safely by default.

trap 'echo "SCRIPT FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
# trap: a built-in bash command that registers a handler for a signal or condition.
# ERR: the condition — fires whenever a command exits with a non-zero status.
# ${LINENO}: a special bash variable that holds the current line number.
# $?: the exit code of the command that just failed.
# >&2: redirect this message to stderr so it appears in error logs.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : verify_md5.sh
# PURPOSE: verify the integrity of all raw FASTQ files in a sequencing run
#          folder delivered by the sequencing facility, by checking each file
#          against its accompanying .md5 checksum file.
#          run this script BEFORE merging lanes or starting the pipeline.
#          if any file fails, do not proceed — contact the facility.
#
# INPUTS :
#   - a raw sequencing folder containing:
#       *.fastq.gz      — the raw FASTQ files from the facility.
#       *.fastq.gz.md5  — one MD5 checksum file per FASTQ, provided by facility.
#
# OUTPUTS:
#   - a verification log file written to the directory from which this script
#     is run (i.e. the pipeline folder), not inside the raw sequencing folder:
#       md5_verification_YYYYMMDD_HHMMSS.log
#   - console output showing pass/fail per file and a final summary.
#
# TOOLS  :
#   - md5sum (GNU coreutils, pre-installed on all Linux systems)
#
# USAGE  :
#   cd /path/to/pipeline/folder
#   bash verify_md5.sh /path/to/raw/sequencing/folder
#
# NOTES  :
#   - always run this script from within the pipeline folder so the log file
#     lands there, keeping the raw sequencing folder completely untouched.
#   - md5sum reads the filename from inside the .md5 file and looks for that
#     file in the same directory. this is why we cd into the raw folder before
#     running md5sum — but we save the pipeline folder path first.
#   - if the facility did not provide .md5 files, use gzip -t instead to
#     test for truncated or corrupted gzip files (no reference needed).
# ══════════════════════════════════════════════════════════════════════════════

# ── CONFIGURATION ─────────────────────────────────────────────────────────────
# all parameters are declared here. nothing is hardcoded downstream.
# to adapt this script, edit only this block.

RAW_FOLDER="${1:-}"
# the path to the raw sequencing folder, passed as the first argument ($1).
# ${1:-} expands to empty string if no argument is given, which set -u would
# otherwise treat as an error. we handle the missing argument explicitly below.

# ── END CONFIGURATION ─────────────────────────────────────────────────────────

# ── DERIVED PATHS ─────────────────────────────────────────────────────────────
# these variables are computed from the configuration above.
# do not edit these directly — edit the configuration block instead.

PIPELINE_DIR="${PWD}"
# capture the current working directory BEFORE we cd into the raw folder.
# ${PWD}: a special bash variable that always holds the current directory path.
# we save it here so the log file can be written to the pipeline folder even
# after we cd into the raw sequencing folder below.

TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
# date +"%Y%m%d_%H%M%S" prints the current date and time as e.g. 20260512_143207.
# $(...) captures the output of the command into the variable TIMESTAMP.
# used to give the log file a unique name so each run produces its own log.

LOG_FILE="${PIPELINE_DIR}/md5_verification_${TIMESTAMP}.log"
# full path to the log file for this run.
# written to the pipeline folder (captured above), not the raw sequencing folder.
# the timestamp in the name ensures each run produces a uniquely named log.

# ── END DERIVED PATHS ─────────────────────────────────────────────────────────

# ── HELPER FUNCTIONS ──────────────────────────────────────────────────────────

log_progress() {
  # function contract ──────────────────────────────────────────────────────────
  #   name    : log_progress
  #   purpose : print a timestamped progress message to stdout so the run log
  #             shows exactly when each step occurred.
  #   param 1 : message — string — the message to print.
  #   returns : nothing. side effect: prints one line to stdout.
  # ────────────────────────────────────────────────────────────────────────────
  local message="${1}"
  # local: declares this variable as local to the function, not visible outside it.
  # ${1}: the first argument passed to the function.

  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
  # date '+%Y-%m-%d %H:%M:%S' prints the current date and time in a readable format.
  # the whole line reads e.g.: [2026-05-12 14:32:07] verification started.
}

# ── END HELPER FUNCTIONS ──────────────────────────────────────────────────────

log_progress "SCRIPT STARTED: verify_md5.sh."

# ── BLOCK 1: validate inputs ──────────────────────────────────────────────────
# we check that the user provided a folder path and that the folder exists
# and contains .md5 files before doing any real work.

if [[ -z "${RAW_FOLDER}" ]]; then
  # -z: true if the string is empty (zero length).
  # this fires if the user ran the script without providing a folder path.
  echo "ERROR: no folder path provided." >&2
  echo "Usage: bash verify_md5.sh /path/to/raw/sequencing/folder" >&2
  exit 1
  # exit 1: terminate the script with a non-zero code, signaling failure.
fi

if [[ ! -d "${RAW_FOLDER}" ]]; then
  # -d: true if the path exists and is a directory.
  # !: negation — true if the condition is false (i.e. folder does not exist).
  echo "ERROR: folder not found: ${RAW_FOLDER}" >&2
  exit 1
fi

log_progress "input folder confirmed: ${RAW_FOLDER}."

# we count the number of .md5 files in the folder to confirm they exist.
N_MD5=$(ls "${RAW_FOLDER}"/*.md5 2>/dev/null | wc -l)
# ls "${RAW_FOLDER}"/*.md5 lists all files ending in .md5 in the folder.
# 2>/dev/null: redirect stderr to /dev/null so that "no files found" does not
#              print an error — we handle that case ourselves below.
# wc -l: count the number of lines, i.e. the number of .md5 files found.
# $(...): capture the output into N_MD5.

if [[ "${N_MD5}" -eq 0 ]]; then
  # -eq: numeric equality test. true if N_MD5 equals zero.
  echo "ERROR: no .md5 files found in: ${RAW_FOLDER}" >&2
  echo "Make sure your sequencing facility provided .md5 files alongside the FASTQs." >&2
  exit 1
fi

log_progress "found ${N_MD5} .md5 files to verify."

# ── BLOCK 2: run md5 verification ─────────────────────────────────────────────
# we change into the raw folder so that md5sum can find the FASTQ files by name.
# md5sum reads the filename from inside the .md5 file and looks for it in the
# current directory — this is why the cd is required.
# note: PIPELINE_DIR and LOG_FILE were captured before this cd, so the log
# will still be written to the pipeline folder.

cd "${RAW_FOLDER}"
# cd: change the current working directory to the raw folder.

log_progress "beginning verification. log will be saved to: ${LOG_FILE}."

N_PASSED=0
# counter for files that passed verification. starts at zero.

N_FAILED=0
# counter for files that failed verification. starts at zero.

for MD5FILE in *.md5; do
  # for each .md5 file in the current directory, MD5FILE takes that filename in turn.
  # *.md5: a glob pattern that expands to all files ending in .md5.

  # tool contract ──────────────────────────────────────────────────────────────
  #   tool   : md5sum
  #   purpose: read the checksum and filename from inside MD5FILE, compute the
  #            checksum of the corresponding FASTQ file, and compare the two.
  #   input  : one .md5 file containing: "<checksum>  <filename>"
  #   output : "filename: OK" on success, "filename: FAILED" on mismatch.
  #   flag -c: check mode — read checksums from a file and verify them.
  #   flag --quiet: suppress "OK" lines; only print failures.
  #            analytically: for large datasets with hundreds of files, printing
  #            OK for every file floods the terminal. we only need to see failures.
  # ────────────────────────────────────────────────────────────────────────────

  RESULT=$(md5sum -c --quiet "${MD5FILE}" 2>&1 || true)
  # md5sum -c --quiet "${MD5FILE}": verify the file named inside MD5FILE.
  # 2>&1: merge stderr into stdout so we capture both in RESULT.
  # || true: prevent set -e from exiting if md5sum returns non-zero (i.e. a failure).
  #          we want to collect all failures, not stop at the first one.
  # $(...): capture the output into RESULT.

  if [[ -z "${RESULT}" ]]; then
    # -z: true if RESULT is empty, meaning md5sum printed nothing — the file passed.
    (( N_PASSED++ )) || true
    # (( N_PASSED++ )): increment the pass counter by 1.
    # || true: required because (( expression )) returns exit code 1 when the
    #          result of the arithmetic expression is zero (i.e. when N_PASSED was 0
    #          before incrementing). set -e would otherwise terminate the script.
    echo "PASSED: ${MD5FILE%.md5}" | tee -a "${LOG_FILE}"
    # ${MD5FILE%.md5}: strip the .md5 suffix to show just the FASTQ filename.
    # tee -a: print to stdout AND append to the log file simultaneously.
    # -a: append mode — do not overwrite the log file, add to it.
  else
    # RESULT is not empty — md5sum printed a failure message.
    (( N_FAILED++ )) || true
    # increment the failure counter by 1.
    # || true: same reason as above — protects against set -e when counter was zero.
    echo "FAILED: ${RESULT}" | tee -a "${LOG_FILE}"
    # print the failure message to stdout and the log file.
  fi

done
# end of the for loop. all .md5 files have been checked.

# ── BLOCK 3: summary ──────────────────────────────────────────────────────────
# we print a final summary so the result is visible at a glance.

echo "" | tee -a "${LOG_FILE}"
echo "════════════════════════════════════════" | tee -a "${LOG_FILE}"
echo " VERIFICATION SUMMARY" | tee -a "${LOG_FILE}"
echo "════════════════════════════════════════" | tee -a "${LOG_FILE}"

printf " Passed : %d\n" "${N_PASSED}" | tee -a "${LOG_FILE}"
printf " Failed : %d\n" "${N_FAILED}" | tee -a "${LOG_FILE}"

printf " Result : %s\n" \
  "$( [[ "${N_FAILED}" -eq 0 ]] && echo "ALL OK — safe to proceed." || echo "FAILURES DETECTED — do NOT proceed." )" \
  | tee -a "${LOG_FILE}"
# printf formats the result line.
# the embedded $(...) runs a conditional:
#   if N_FAILED equals zero, print "ALL OK — safe to proceed."
#   otherwise print "FAILURES DETECTED — do NOT proceed."
# [[ ... ]]: bash conditional test block.
# -eq: numeric equality. true if N_FAILED is 0.
# &&: if the test passed, run the next command.
# ||: otherwise run this command.

echo "════════════════════════════════════════" | tee -a "${LOG_FILE}"
echo " Log saved to: ${LOG_FILE}" | tee -a "${LOG_FILE}"
echo "════════════════════════════════════════" | tee -a "${LOG_FILE}"

log_progress "SCRIPT COMPLETE."

# ── RE-ENTRY STATE SUMMARY ────────────────────────────────────────────────────
# if you are returning to this script after an interruption, read this block.
#
# what this script produced:
#   - a log file in the pipeline folder:
#       md5_verification_${TIMESTAMP}.log
#     containing PASSED/FAILED status for every .md5 file checked.
#     the raw sequencing folder was not modified in any way.
#
# what to do next:
#   - if result is ALL OK   : proceed to merge_the_input_files.sh
#   - if result is FAILURES : do NOT merge or run the pipeline.
#                             contact the sequencing facility with the log file.
#
# to recheck a specific file manually:
#   cd /path/to/raw/folder
#   md5sum -c samplename.fastq.gz.md5
# ─────────────────────────────────────────────────────────────────────────────

if [[ "${N_FAILED}" -gt 0 ]]; then
  # -gt: greater than. true if N_FAILED is greater than zero.
  exit 1
  # exit with a non-zero code so that calling scripts or SLURM detect the failure.
fi