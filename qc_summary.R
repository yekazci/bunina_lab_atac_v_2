# MUST be the first statement: Rscript runs with --vanilla, and this cluster leaks Guix R
# library paths. See CONDA_R_ENV_NOTES.txt (HOMER pipeline) and qc_summary.sh.
.libPaths("/fast/AG_Bunina/software_2/conda_envs/r_homer_plot_env_rlibs")

# ══════════════════════════════════════════════════════════════════════════════
# qc_summary.R -- per-sample read accounting across every pipeline stage, graded against
# ENCODE ATAC-seq data standards (https://www.encodeproject.org/atac-seq/).
#
# WHY: the samtools rmdup no-op went undetected for a year because a filtering step reported
# nothing and nobody differenced its before/after read counts. Both numbers existed in
# separate files the whole time. This script performs that subtraction for every stage and
# raises a NOOP: flag whenever a filter removed exactly zero reads.
#
# CONTRACT
#   inputs  : an ATAC output tree + a comma-separated sample list
#   outputs : run_summary.tsv (machine-readable) and run_summary.txt (aligned)
#   missing files yield NA -- never an error. A run seeded mid-pipeline legitimately lacks
#   the trimming and alignment artefacts, and that must not abort the rule.
# ══════════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(optparse); library(dplyr); library(readr)
  library(stringr);  library(purrr); library(tibble); library(glue)
})

opt <- optparse::parse_args(optparse::OptionParser(option_list = list(
  optparse::make_option("--outdir",  type = "character", help = "ATAC output tree (ROOT_dir)"),
  optparse::make_option("--samples", type = "character", help = "comma-separated sample IDs"),
  optparse::make_option("--out-tsv", type = "character", dest = "out_tsv"),
  optparse::make_option("--out-txt", type = "character", dest = "out_txt"))))

stopifnot(!is.null(opt$outdir), !is.null(opt$samples))
samples <- stringr::str_split_1(opt$samples, ",") |> stringr::str_trim()
root    <- opt$outdir
cat(glue::glue("qc_summary: {length(samples)} samples under {root}"), "\n")

# ── ENCODE ATAC-seq standards, GRCh38 ────────────────────────────────────────
# Graded ideal / acceptable / concerning rather than pass-fail.
ENCODE <- list(
  tss        = c(concerning = 5,   ideal = 7),    # GRCh38 RefSeq TSS
  frip       = c(concerning = 0.2, ideal = 0.3),
  align_pct  = c(concerning = 80,  ideal = 95),
  nrf        = c(ideal = 0.9),                    # non-redundant fraction
  usable_frg = c(ideal = 25e6))                   # non-dup, non-chrM FRAGMENTS

grade_fn <- function(x, concerning, ideal) {
  dplyr::case_when(is.na(x) ~ NA_character_, x < concerning ~ "concerning",
                   x < ideal ~ "acceptable", TRUE ~ "ideal")
}

# ── small readers; every one returns NA rather than erroring on a missing file ─
read_first_num_fn <- function(path, pattern) {
  if (!file.exists(path)) return(NA_real_)
  hit <- readr::read_lines(path) |> stringr::str_subset(pattern) |> head(1)
  if (!length(hit)) return(NA_real_)
  as.numeric(stringr::str_extract(hit, "[0-9]+\\.?[0-9]*"))
}
# All four flagstat files share one format; line 1 is "<N> + 0 in total (...)".
flagstat_total_fn <- function(path) read_first_num_fn(path, "in total")
keyval_fn <- function(path, key) {
  if (!file.exists(path)) return(NA_real_)
  hit <- readr::read_lines(path) |> stringr::str_subset(paste0("^", key, ":")) |> head(1)
  if (!length(hit)) return(NA_real_)
  as.numeric(stringr::str_extract(hit, "[0-9]+"))
}
count_lines_fn <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  length(readr::read_lines(path))
}
# filter_metrics.tsv is written by samtools_MAPQ_filter and samtools_remove_chrM: the
# authoritative record of what each filter actually removed. This is the file whose absence
# let the rmdup no-op hide -- read it in preference to inferring from flagstat differences,
# because it is the only source that knows the PRE-filter count once intermediates are cleaned.
filter_removed_pct_fn <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  tryCatch({
    m <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
    if (!"removed_pct" %in% names(m) || !nrow(m)) NA_real_ else as.numeric(m$removed_pct[1])
  }, error = function(e) NA_real_)
}
# ══════════════════════════════════════════════════════════════════════════════
# TSS enrichment — READ THIS BEFORE RE-ADDING A LOCAL IMPLEMENTATION
#
# A local implementation USED TO LIVE HERE (tss_enrich_fn). It was DELETED on
# 2026-10-21 and replaced by rule tss_enrich_encode, which runs ENCODE's own script
# inside ENCODE's container. We now only READ its one-line output.
#
# The deleted function was NOT arithmetically wrong. It implemented ENCODE's formula
# correctly — mean across regions per bin, normalise by the outer 100bp, take the max —
# and reproduced deeptools' own plotProfile aggregation to the decimal. It read the
# WRONG INPUTS. Measured on one library, each variable isolated in turn:
#
#     local implementation (50bp bigwig + Ensembl TSS)     11.63   <- what we reported
#     ENCODE script, our BAM + Ensembl TSS                 17.18   (+48%, substrate)
#     ENCODE script, our BAM + ENCODE TSS                  25.97   (+51%, annotation)
#     ENCODE script, MAPQ 30 instead of MAPQ 10            17.27   (+0.5%, negligible)
#
#   SUBSTRATE: bamCoverage --binSize 50 makes the bigwig a 50bp step function of
#     full-read coverage. computeMatrix's 10bp bins merely resample it. ENCODE reads
#     the BAM at 10bp with reads shifted -readLen/2 onto the Tn5 cut site. Averaging
#     over 50bp blunts the nucleosome-free peak — exactly the max() the formula takes.
#   ANNOTATION: ours was Ensembl GRCh38.107, 61,806 TSSs of all biotypes; ENCODE's is
#     19,897 protein-coding GENCODE TSSs (ENCFF493CCB). Inaccessible non-coding TSSs
#     dilute the aggregate. ENCODE's <5 / 5-7 / >7 thresholds are calibrated on THEIR
#     set, so ONLY an ENCODE-reference score may be graded against them.
#
# Our reported value was therefore LESS THAN HALF ENCODE's. Fixing it locally would
# have meant rebuilding bigwigs at 10bp purely for QC and still approximating.
#
# CONSEQUENCE FOR HISTORICAL NUMBERS: TSS values in
# claude_reports/atac_a6382_run_qc_assessment.md (8.08-11.19) were produced the OLD
# way and are NOT COMPARABLE to anything this script now reports. Expect roughly 2x.
# ══════════════════════════════════════════════════════════════════════════════
read_encode_tss_fn <- function(path) {
  # One float, written by ENCODE's encode_task_tss_enrich.py. No trailing newline,
  # so read_lines()[1] rather than scan() with a line assumption.
  if (!file.exists(path)) return(NA_real_)
  v <- suppressWarnings(as.numeric(readr::read_lines(path)[1]))
  if (length(v) != 1L || is.na(v)) NA_real_ else v
}
# featureCounts: header is a full BAM path, so match the column by basename.
fc_assigned_fn <- function(path, sample) {
  if (!file.exists(path)) return(c(assigned = NA_real_, total = NA_real_))
  fc  <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
  col <- which(basename(names(fc)) == paste0(sample, ".final_s.bam"))
  if (!length(col)) return(c(assigned = NA_real_, total = NA_real_))
  c(assigned = fc[[col]][fc$Status == "Assigned"], total = sum(fc[[col]], na.rm = TRUE))
}

p <- function(...) file.path(root, ...)

rows <- purrr::map(samples, function(s) {
  trim_sum  <- p("1.Trimming",     glue::glue("{s}.trimmomatic.summary.txt"))
  align_log <- p("Logs_and_Benchmarks", glue::glue("alignment.{s}.log"))
  dupm      <- p("4.Postalignment/RMdup", glue::glue("{s}.dup_metrics.tsv"))

  raw_pairs <- read_first_num_fn(trim_sum, "Input Read Pairs")
  align_pct <- read_first_num_fn(align_log, "overall alignment rate")
  after_q10 <- flagstat_total_fn(p("4.Postalignment/MAPQdir", glue::glue("{s}.stats")))
  after_cM  <- flagstat_total_fn(p("4.Postalignment/chrM",
                                   glue::glue("{s}.q10.rmcM.bt2_s.bam.stats")))
  after_dup <- flagstat_total_fn(p("4.Postalignment/RMdup", glue::glue("{s}.ST.rmDUP.txt")))
  final_rd  <- flagstat_total_fn(p("4.Postalignment/adjustRSS", glue::glue("{s}.ST.adRSS.txt")))

  dup <- if (file.exists(dupm)) readr::read_tsv(dupm, show_col_types = FALSE,
                                                progress = FALSE) else NULL
  dup_n   <- if (is.null(dup)) NA_real_ else dup$duplicates[1]
  dup_pct <- if (is.null(dup)) NA_real_ else dup$dup_pct[1]
  lib_size <- keyval_fn(p("4.Postalignment/RMdup",
                          glue::glue("{s}.markdup_stats.txt")), "ESTIMATED_LIBRARY_SIZE")

  frips <- p("7.Postalignment_QC/Frip_scores", "frip_scores.tsv")
  frip  <- if (file.exists(frips)) {
    f <- readr::read_tsv(frips, show_col_types = FALSE, progress = FALSE)
    v <- f$frip_score[f$sample == s]; if (length(v)) as.numeric(v) else NA_real_
  } else NA_real_

  fc  <- fc_assigned_fn(p("8.FeatureCounts", "counts.txt.summary"), s)
  tss <- read_encode_tss_fn(p("7.Postalignment_QC/TSS_results/encode",
                            glue::glue("{s}.tss_enrich.qc")))

  # NRF and usable fragments -- both only meaningful now that dedup actually removes reads.
  nrf        <- if (is.na(after_dup) || is.na(after_cM) || after_cM == 0) NA_real_ else after_dup / after_cM
  usable_frg <- if (is.na(after_dup)) NA_real_ else after_dup / 2

  tibble::tibble(
    sample = s, raw_pairs = raw_pairs, align_pct = align_pct,
    after_q10 = after_q10,
    # Prefer the rule's own filter_metrics.tsv; fall back to the flagstat difference, which
    # is only computable when the preceding stage's flagstat survives.
    q10_removed_pct = filter_removed_pct_fn(
      p("4.Postalignment/MAPQdir", glue::glue("{s}.filter_metrics.tsv"))),
    after_chrM = after_cM,
    chrM_removed_pct = dplyr::coalesce(
      filter_removed_pct_fn(p("4.Postalignment/chrM", glue::glue("{s}.filter_metrics.tsv"))),
      if (is.na(after_q10) || is.na(after_cM) || after_q10 == 0) NA_real_
      else 100 * (after_q10 - after_cM) / after_q10),
    duplicates = dup_n, dup_pct = dup_pct, after_dedup = after_dup,
    nrf = nrf, usable_fragments = usable_frg, est_library_size = lib_size,
    pbc1 = NA_real_, pbc2 = NA_real_,          # need position-level BAM passes; deferred
    final_reads = final_rd,
    peaks = count_lines_fn(p("6.MACS2_peaks", glue::glue("{s}_peaks.narrowPeak"))),
    frip = frip, tss_enrichment = tss,
    assigned_pct = if (is.na(fc[["total"]]) || fc[["total"]] == 0) NA_real_
                   else 100 * fc[["assigned"]] / fc[["total"]],
    count_mismatch = !is.na(fc[["total"]]) && !is.na(final_rd) && fc[["total"]] != final_rd)
})

# q10 removal % needs the pre-filter total, which only the bt2_sort BAM holds; when that BAM
# has been cleaned up the percentage is genuinely unknowable, so it stays NA by design.
summary_tbl <- dplyr::bind_rows(rows) |>
  dplyr::mutate(
    grade_tss   = grade_fn(tss_enrichment, ENCODE$tss[["concerning"]],  ENCODE$tss[["ideal"]]),
    grade_frip  = grade_fn(frip,           ENCODE$frip[["concerning"]], ENCODE$frip[["ideal"]]),
    grade_align = grade_fn(align_pct,      ENCODE$align_pct[["concerning"]],
                                           ENCODE$align_pct[["ideal"]]),
    flags = purrr::pmap_chr(
      list(chrM_removed_pct, dup_pct, tss_enrichment, frip, align_pct, nrf,
           usable_fragments, count_mismatch),
      function(cm, dp, ts, fr, al, nr, uf, cmm) {
        f <- c(
          if (!is.na(cm) && cm == 0)                       "NOOP:remove_chrM",
          if (!is.na(dp) && dp == 0)                       "NOOP:remove_duplicates",
          if (!is.na(ts) && ts < ENCODE$tss[["concerning"]])        "LOW_TSS",
          if (!is.na(fr) && fr < ENCODE$frip[["concerning"]])       "LOW_FRIP",
          if (!is.na(al) && al < ENCODE$align_pct[["concerning"]])  "LOW_ALIGN",
          if (!is.na(nr) && nr < ENCODE$nrf[["ideal"]])             "LOW_NRF",
          if (!is.na(uf) && uf < ENCODE$usable_frg[["ideal"]])      "LOW_USABLE_FRAGS",
          if (isTRUE(cmm))                                 "COUNT_MISMATCH")
        if (!length(f)) "-" else paste(f, collapse = ",")
      }))

readr::write_tsv(summary_tbl, opt$out_tsv)

# Human-readable companion: the same table plus the thresholds it was graded against, so a
# reader never has to look up what "concerning" meant.
con <- file(opt$out_txt, open = "wt")
writeLines(c(
  "ATAC run summary", strrep("=", 100),
  glue::glue("output tree : {root}"),
  glue::glue("samples     : {length(samples)}"),
  glue::glue("generated   : {format(Sys.time(), '%Y-%m-%d %H:%M:%S')}"), "",
  "ENCODE ATAC-seq standards (GRCh38) used for grading:",
  "  TSS enrichment    concerning <5   | acceptable 5-7    | ideal >7",
  "  FRiP              concerning <0.2 | acceptable 0.2-0.3| ideal >0.3",
  "  Alignment rate    concerning <80% | acceptable 80-95% | ideal >95%",
  "  NRF                                                   | ideal >0.9",
  "  Usable fragments                                      | ideal >=25M fragments",
  "  (PBC1/PBC2 require position-level BAM passes -- reported as NA)", "",
  "NOOP: flags mean a filtering step removed exactly zero reads -- the failure mode that",
  "went undetected in the samtools rmdup bug. Investigate any NOOP immediately.", "",
  strrep("-", 100)), con)
utils::capture.output(print(as.data.frame(summary_tbl), row.names = FALSE)) |> writeLines(con)
close(con)

cat("\n"); print(as.data.frame(summary_tbl), row.names = FALSE)
flagged <- summary_tbl |> dplyr::filter(flags != "-")
cat(glue::glue("\n{nrow(flagged)} of {nrow(summary_tbl)} samples carry flags.\n"))
if (any(stringr::str_detect(summary_tbl$flags, "NOOP"))) {
  cat("\n*** NOOP FLAG RAISED -- a filtering step removed zero reads. Investigate. ***\n")
}
cat("\n"); sessionInfo()
