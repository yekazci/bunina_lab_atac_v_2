#!/bin/bash
# ══════════════════════════════════════════════════════════════════════════════
# WORKED EXAMPLE — NOT a template, NOT part of the pipeline.
#
# The pipeline's own stub is merge_the_input_files.sh (comment-only, generic).
# THIS file is a real, working staging script kept from one specific project
# (A6382, 24 libraries, hCMEC/D3) because the approach is reusable even though
# the sample names and paths are not:
#
#   * SYMLINKS ONLY -- never copies or concatenates multi-GB FASTQs. The lanes
#     were already merged upstream, so staging is just naming.
#   * readlink -f on every source, so a symlinked source resolves to a real file.
#   * a broken-link guard: every created link is verified to resolve before the
#     script reports success.
#   * `ln -s` WITHOUT -f, so an existing link is an error rather than a silent
#     overwrite of a previous staging run.
#
# TO REUSE: change the sample list, the source directory and the filename
# pattern. Everything below the configuration block is generic.
#
# The sample names (G1_C1 ... G3_T5) and the A6382 paths below are from that
# project and WILL NOT EXIST on your system.
# ══════════════════════════════════════════════════════════════════════════════

# ^ "shebang": tells the OS to run this file with bash.

# ─────────────────────────────────────────────────────────────────────────────
# Input staging for THIS run: HCMEC ATAC repeat, sequencing run A6382.
#
# THERE IS NOTHING TO MERGE. Every library in this run was sequenced on a
# SINGLE lane, so each sample has exactly one R1 file and one R2 file. The
# template this file replaces concatenated four lanes per read with `cat`;
# with one lane there is nothing to concatenate. SO WE ONLY CREATE SYMLINKS,
# NAMED IN THE FORM THE PIPELINE EXPECTS. That is the whole job.
#
# The pipeline requires (Snakefile_PE.sh, rule adapter_trim):
#     INPUT_DIR/{sample}_R1.fastq.gz
#     INPUT_DIR/{sample}_R2.fastq.gz
# The source filenames carry a run prefix, an S-number and a lane that the
# pipeline cannot parse, hence the rename:
#     A6382_L_01_G1_C1_S4_L001_R1_001.fastq.gz  ->  G1_C1_R1.fastq.gz
#
# WHY SYMLINKS AND NOT COPIES
#   Copying would duplicate ~200 GB to no purpose. Every downstream tool
#   (Trimmomatic, bowtie2, FastQC) opens these read-only and follows symlinks
#   normally. The links point at the FULLY RESOLVED file in the sequencing
#   archive, not at the fastq_data entry, which is itself a symlink — one hop
#   instead of two, and still valid if fastq_data is ever tidied up.
#
# WHAT IS STAGED
#   24 of the 33 libraries in this run. The other 9 (A83_LSD1C_*, A85_LSD1B_*,
#   Control_*) belong to a different experiment and are deliberately excluded;
#   they are listed at the bottom of SAMPLES below so the exclusion is visible
#   rather than implied by a pattern.
#
# THE LANE IS NOT THE L_NN PREFIX — DO NOT DERIVE IT
#   It is tempting to read A6382_L_02_... as "lane 2". For 30 of 33 libraries
#   that happens to hold, and for 3 it does NOT:
#       A6382_L_02_G3_T3_S18_L003_R1_001.fastq.gz   prefix 02, lane L003
#       A6382_L_03_G3_T4_S26_L004_R1_001.fastq.gz   prefix 03, lane L004
#       A6382_L_04_G3_T5_S17_L002_R1_001.fastq.gz   prefix 04, lane L002
#   So the glob below matches on the SAMPLE STEM only, with the prefix, the
#   S-number and the lane all left as wildcards. Hardcoding any of them would
#   silently miss these three samples.
#
# RUN
#   Verify checksums first (README step 0), then from this folder:
#       bash merge_the_input_files.sh
#   This is 48 symlinks. It takes a second and needs no SLURM job.
#   Re-running is safe: existing links are skipped, never overwritten.
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail
# The single most important line for safety. Bash's defaults are dangerous:
#   -e  exit immediately if any command fails, instead of carrying on and
#       reporting success after something went wrong.
#   -u  treat use of an undefined variable as an error, instead of silently
#       substituting an empty string. A typo'd $DST would otherwise become ""
#       and we would write to "/G1_C1_R1.fastq.gz".
#   -o pipefail  make a pipeline fail if ANY stage fails, not just the last.

# ── Configuration ────────────────────────────────────────────────────────────
# NOTE: no spaces around "=" — bash would read `SRC = "..."` as the command
# `SRC` with arguments.
SRC="/fast/project/PG_Bunina_Huebner_Mouse-SC/yek/HCMEC_ATAC_repeat/fastq_data"
DEST="/fast/project/PG_Bunina_Huebner_Mouse-SC/yek/HCMEC_ATAC_repeat/merged_fastq"

# The 24 libraries to stage. The name on the left is the sample stem as it
# appears in the source filename, and it becomes the pipeline's {sample}
# wildcard verbatim — these 24 strings must match the sample list in
# modify_this.sh exactly.
#
# G1/G2/G3 = the three replicate groups; C = control, T = treated.
SAMPLES=(
  G1_C1 G1_C2 G1_C3 G1_C4 G1_T1 G1_T2 G1_T4 G1_T5
  G2_C1 G2_C2 G2_C3 G2_C4 G2_T1 G2_T3 G2_T5 G2_T6
  G3_C1 G3_C2 G3_C3 G3_C4 G3_T1 G3_T3 G3_T4 G3_T5
)
# DELIBERATELY EXCLUDED — a different experiment, not part of this analysis:
#   A83_LSD1C_B1  A83_LSD1C_B2  A83_LSD1C_F1
#   A85_LSD1B_D1  A85_LSD1B_E1  A85_LSD1B_H1
#   Control_A90   Control_Cl1   Control_Cl4

[ -d "${SRC}" ] || { echo "ERROR: source not found: ${SRC}" >&2; exit 1; }
# `[ ... ]` is the test command; -d asks "is this an existing directory?".
# `A || B` runs B only if A FAILED. The { ...; } braces group the two commands
# into one unit; the semicolon before } is required by bash's grammar.
# >&2 sends the message to standard error, where errors belong.

mkdir -p "${DEST}"
# -p: create parents as needed, and do not error if it already exists.

echo "[$(date '+%F %T')] staging ${#SAMPLES[@]} samples: ${SRC} -> ${DEST}"
# "${#SAMPLES[@]}" is the NUMBER of elements in the array — # means "length
# of", [@] means "all elements".

n_linked=0
n_skipped=0

# ── Link R1 and R2 for every sample ──────────────────────────────────────────
for sample in "${SAMPLES[@]}"; do
  for read in R1 R2; do
  # A `for` loop over two literal words: first pass `read` holds "R1", second
  # "R2". The body between `do` and `done` runs once per value.

    out="${DEST}/${sample}_${read}.fastq.gz"

    if [ -e "${out}" ]; then
    # -e is "exists", and it FOLLOWS symlinks — so this is true only for a link
    # that resolves to a real file. This is the idempotency guard: re-running
    # does the missing work and never overwrites good output.
      echo "  SKIP ${sample} ${read}: already present -> ${out}"
      n_skipped=$(( n_skipped + 1 ))
      continue
      # `continue` jumps straight to the next iteration of the loop.
    elif [ -L "${out}" ]; then
    # -L is "is a symlink", and unlike -e it does NOT follow the link. Reaching
    # here means the link exists but its target does not: a broken link left by
    # an earlier mistake. We stop rather than quietly replacing it, because a
    # dangling link in merged_fastq means something upstream moved.
      echo "ERROR: ${out} exists but is a BROKEN symlink; investigate before rerunning" >&2
      exit 1
    fi

    mapfile -t matches < <(ls -1 "${SRC}"/*_"${sample}"_S[0-9]*_L[0-9][0-9][0-9]_"${read}"_001.fastq.gz 2>/dev/null)
    # Three separate ideas on one line:
    #
    # 1. The GLOB. [0-9] matches exactly one digit, * matches anything. The
    #    leading *_ absorbs the run prefix (A6382_L_01_) whatever it is, and
    #    L[0-9][0-9][0-9] absorbs the lane — neither is assumed, per the note
    #    in the header. Writing _R1_001 / _R2_001 explicitly is what excludes
    #    the I1/I2 index reads, which the pipeline does not use.
    #    Note the quoting: "${SRC}" and "${sample}" are quoted so a space would
    #    be safe, but the bracket patterns are left UNQUOTED — quoting them
    #    would stop bash expanding them and we would search for a literal
    #    "[0-9]".
    #
    # 2. < <(...) is "process substitution": it makes the output of the command
    #    inside look like a file that mapfile can read. The space between the
    #    two < characters matters.
    #
    # 3. mapfile -t reads those lines into the ARRAY `matches`, one element per
    #    line; -t strips the trailing newline from each.
    #
    # 2>/dev/null suppresses `ls`'s complaint when nothing matches; the count
    # check immediately below is what actually reports that case, with a more
    # useful message.

    if [ "${#matches[@]}" -ne 1 ]; then
    # -ne is numeric "not equal" (for strings you would use !=). Exactly one
    # file is expected: zero means the sample name is wrong or the data is
    # missing, and more than one would mean this run is NOT single-lane after
    # all — in which case this script is the wrong tool and the lane-merging
    # template should be used instead. Either way, stop.
      echo "ERROR: ${sample} ${read}: expected exactly 1 source file, found ${#matches[@]}" >&2
      printf '        %s\n' "${matches[@]}" >&2
      # printf reuses its format string until its arguments run out, so this
      # prints every element on its own indented line. The quoted "${arr[@]}"
      # form expands to one properly-quoted word per element.
      exit 1
    fi

    src_file="${matches[0]}"
    # Array elements are indexed from 0, so [0] is the single match.

    target=$(readlink -f "${src_file}")
    # $( ... ) is "command substitution": run the command and substitute its
    # printed output here. The entries in fastq_data are themselves symlinks
    # into /fast/AG_Bunina/Sequencing_results/..., so a naive link would give a
    # two-hop chain. readlink -f follows the chain to the end and prints the
    # real file, which is what we link to instead.

    [ -s "${target}" ] || { echo "ERROR: ${sample} ${read}: target missing or empty: ${target}" >&2; exit 1; }
    # -s is "exists AND has size greater than zero". This catches a source
    # symlink whose target has been moved, deleted, or never finished copying,
    # BEFORE we create a link to it.

    ln -s "${target}" "${out}"
    # No -f flag, deliberately: -f would overwrite an existing destination, and
    # merged_fastq is write-once. The guards above already established that
    # nothing is there, so a failure here is a genuine surprise and -e will
    # stop the script.

    echo "  OK ${sample} ${read}: $(basename "${src_file}") -> ${sample}_${read}.fastq.gz"
    n_linked=$(( n_linked + 1 ))
    # $(( ... )) is ARITHMETIC evaluation — bash does integer maths here.
  done
done

# ── Final tally ──────────────────────────────────────────────────────────────
expected=$(( ${#SAMPLES[@]} * 2 ))
present=$(ls -1 "${DEST}"/*_R[12].fastq.gz 2>/dev/null | wc -l)
# wc -l counts lines, so this counts the staged files actually on disk — an
# independent check, rather than trusting the counters we incremented above.

echo "[$(date '+%F %T')] linked ${n_linked}, skipped ${n_skipped}; ${present} of ${expected} files present in ${DEST}"

if [ "${present}" -ne "${expected}" ]; then
  echo "ERROR: expected ${expected} staged files, found ${present}" >&2
  exit 1
fi

echo "Staging complete. Sample names for modify_this.sh:"
printf '  %s\n' "${SAMPLES[@]}"
# Printed so the 24 names can be copied straight into the pipeline config
# without retyping them and risking a mismatch.
