#######################################
# General stuff to make things easier #
#######################################

# ruleDisplayMessage: printed at the start of each rule for easy log scanning.
ruleDisplayMessage = "\n\n########################\n# START EXECUTING RULE #\n########################\n"

###########################################
# Onstart, onsuccess and onerror handlers #
###########################################

# onsuccess: executed when the entire workflow completes without error.
onsuccess:
    print("\n\n###############################\n# Workflow finished, no error #\n###############################\n\n")

# onerror: executed if any rule fails and the workflow is aborted.
onerror:
    print("\n\n#####################\n# An error occurred #\n#####################\n\n")

# onstart: executed before any rule runs. Dry-runs do not trigger this handler.
onstart:
    print("Reading samples and metadata....\n")
    print("Running workflow for the following samples:\n " + ' \n '.join(map(str, allSamplesUnique)))


#############################
# DIRECTORIES AND VARIABLES #
#############################

# We read all unique sample IDs from the config file.
allSamplesUnique = config["samples"]

# We define all output directory paths relative to the root output directory.
# All paths are derived from a single ROOT_dir variable so that changing
# outdir in config.yaml is the only edit needed to redirect all outputs.
ROOT_dir           = config["par_general"]["outdir"]
INPUT_DIR          = config["par_general"]["input_dir"]
TRIM_dir           = ROOT_dir + "/1.Trimming"
FASTQC_dir         = ROOT_dir + "/2.FastQC"
ALIGN_dir          = ROOT_dir + "/3.ALIGN"
POSTALIGN_dir      = ROOT_dir + "/4.Postalignment"
MAPQ_dir           = POSTALIGN_dir + "/MAPQdir"
chrM_dir           = POSTALIGN_dir + "/chrM"
RSS_dir            = POSTALIGN_dir + "/adjustRSS"
RMdup_dir          = POSTALIGN_dir + "/RMdup"
FINAL_dir          = ROOT_dir + "/5.FINAL_OUTPUT"
MACS2_dir          = ROOT_dir + "/6.MACS2_peaks"
POSTALIGN_QC_dir   = ROOT_dir + "/7.Postalignment_QC"
FeatureCounts_dir  = ROOT_dir + "/8.FeatureCounts"
TSS_enrichment_dir = POSTALIGN_QC_dir + "/TSS_results"
TSS_matrix_dir     = TSS_enrichment_dir + "/TSS_matrices"
TSS_plot_dir       = TSS_enrichment_dir + "/TSS_enrichment_plots"
Fragment_dir       = POSTALIGN_QC_dir + "/Frag_length_dist"
FRiP_dir           = POSTALIGN_QC_dir + "/Frip_scores"
Fingerprint_dir    = POSTALIGN_QC_dir + "/Fingerprint_scores"
LOG_BENCHMARK_dir  = ROOT_dir + "/Logs_and_Benchmarks"
SUMMARY_dir        = ROOT_dir + "/9.Run_Summary"
TSS_encode_dir     = TSS_enrichment_dir + "/encode"


#########
# RULES #
#########


rule all:
  input:
    expand("{dir}/{sample}" + "_2.trimmed_fastqc.zip", dir = FASTQC_dir, sample = allSamplesUnique),
    expand("{dir}/{sample}" + ".final_output_bam.bw",  dir = FINAL_dir,  sample = allSamplesUnique),
    expand("{dir}/{sample}_peaks.narrowPeak",           dir = MACS2_dir,  sample = allSamplesUnique),
    MACS2_dir + "/consensus_peaks.bed",
    MACS2_dir + "/consensus_peaks.filtered.bed",
    expand(TSS_matrix_dir  + "/{sample}.matrix.gz",             sample = allSamplesUnique),
    expand(TSS_plot_dir    + "/{sample}_TSS_enrichment.png",    sample = allSamplesUnique),
    # ADDED 2026-10-21. ENCODE's own TSS enrichment SCORE. The two TSS outputs are
    # complementary, not redundant: tss_enrichment (above) makes the deeptools profile
    # PLOTS from the all-biotype Ensembl set; tss_enrich_encode makes the NUMBER, from
    # ENCODE's protein-coding reference. They are not comparable to each other.
    expand(TSS_encode_dir  + "/{sample}.tss_enrich.qc",         sample = allSamplesUnique),
    expand(Fragment_dir    + "/{sample}_fragment_length.png",   sample = allSamplesUnique),
    expand(FRiP_dir        + "/{sample}_frip.txt",              sample = allSamplesUnique),
    expand(Fingerprint_dir + "/{sample}_fingerprint_plot.png",  sample = allSamplesUnique),
    FRiP_dir          + "/frip_scores.tsv",
    FeatureCounts_dir + "/consensus_filtered_peaks.saf",
    FeatureCounts_dir + "/counts.txt",
    # ADDED 2026-10-20. Conditional targets: when the switches are false these evaluate to an
    # empty list, so the rules are completely inert and the DAG is unchanged.
    ([SUMMARY_dir + "/run_summary.tsv"]       if config["par_general"]["qc_summary"]  else []),
    ([SUMMARY_dir + "/multiqc/multiqc_report.html"] if config["par_general"]["run_multiqc"] else [])


rule adapter_trim:
  input:
    seqfile  = INPUT_DIR + "/{sample}_R1.fastq.gz",
    seqfile2 = INPUT_DIR + "/{sample}_R2.fastq.gz"
  output:
    trimmed  = TRIM_dir + "/{sample}_1.trimmed.fq",
    trimmed2 = TRIM_dir + "/{sample}_2.trimmed.fq",
    # ADDED 2026-10-20. Trimmomatic prints its one-line run summary
    #   "Input Read Pairs: N Both Surviving: N (x%) ... Dropped: N (x%)"
    # to STDERR, which this rule previously discarded entirely. -trimlog (below) writes a
    # per-READ log, not the summary, so the raw read count was unrecoverable from the output
    # tree -- confirmed absent from two completed runs of this pipeline. Declared as an OUTPUT rather
    # than a second log: entry so `-trimlog {log}` keeps working unchanged, and so Snakemake
    # removes the file if the job fails.
    trim_summary = TRIM_dir + "/{sample}.trimmomatic.summary.txt"
  params:
    trimmLoc  = config["adapters"]["trimmomaticLoc"],
    adapt     = config["adapters"]["trim_adapt"],
    illumina  = config["par_trimming"]["ILLUMINACLIP_par"],
    trailing  = config["par_trimming"]["TRAILING"],
    minlen    = config["par_trimming"]["MINLEN"],
    phred     = config["par_trimming"]["phred"]
  log:
    LOG_BENCHMARK_dir + "/trimming.{sample}.log"
  message:
    "{ruleDisplayMessage}Trimming adapters with Trimmomatic PE for {input.seqfile:q} and {input.seqfile2:q} using {params.adapt:q}. This may take a while..."
  threads: 4
  shell:
    """
    java -jar {params.trimmLoc} PE \
      -threads {threads} \
      -{params.phred} \
      -trimlog {log} \
      {input.seqfile} {input.seqfile2} \
      {output.trimmed} {TRIM_dir}/{wildcards.sample}_R1_unpaired.fq \
      {output.trimmed2} {TRIM_dir}/{wildcards.sample}_R2_unpaired.fq \
      ILLUMINACLIP:{params.adapt:q}:{params.illumina} \
      TRAILING:{params.trailing} \
      MINLEN:{params.minlen} \
      2> {output.trim_summary}
    """


rule fastqc:
  input:
    r1 = rules.adapter_trim.output.trimmed,
    r2 = rules.adapter_trim.output.trimmed2
  output:
    r1 = FASTQC_dir + "/{sample}_1.trimmed_fastqc.zip",
    r2 = FASTQC_dir + "/{sample}_2.trimmed_fastqc.zip"
  params:
    fastqc = config["par_postalign_qc"]["fastqcLoc"]
  log:
    LOG_BENCHMARK_dir + "/fastqc.{sample}.log"
  message:
    "{ruleDisplayMessage}Running FastQC on trimmed reads for {input:q} ..."
  threads: 4
  shell:
    """
    {params.fastqc} -o {FASTQC_dir:q} {input.r1} -t {threads} && \
    {params.fastqc} -o {FASTQC_dir:q} {input.r2} -t {threads}
    """


rule ALIGN:
  input:
    r1 = rules.adapter_trim.output.trimmed,
    r2 = rules.adapter_trim.output.trimmed2
  output:
    bam = ALIGN_dir + "/{sample}.bt2_s.bam"
  params:
    bowtie2       = config["par_align"]["bowtie2Loc"],
    samtools      = config["par_postalign"]["samtoolsLoc"],
    ref_genome    = config["par_align"]["GENOMELOC"],
    window_search = config["par_align"]["WindowSearchPE"]
  log:
    LOG_BENCHMARK_dir + "/alignment.{sample}.log"
  message:
    "{ruleDisplayMessage}Aligning {input:q} to genome with Bowtie2. This may take a while..."
  threads: 8
  shell:
    """
    {params.bowtie2} -p {threads} -X {params.window_search} --very-sensitive -t \
      -x {params.ref_genome} \
      -1 {input.r1} -2 {input.r2} 2> {log} | \
    {params.samtools} view -bS - > {output.bam}
    """


rule samtools_MAPQ_filter:
  input:
    bam = rules.ALIGN.output.bam
  output:
    MAPQsort = MAPQ_dir + "/{sample}.bt2_sort.bam",
    index    = MAPQ_dir + "/{sample}.bt2_sort.bam.bai",
    MAPQf    = MAPQ_dir + "/{sample}.q10.bt2_f.bam",
    index2   = MAPQ_dir + "/{sample}.q10.bt2_f.bam.bai",
    stats    = MAPQ_dir + "/{sample}.stats",
    csv      = MAPQ_dir + "/{sample}.csv.gz",
    # ADDED 2026-10-20 — see the note on remove_duplicates. A filtering step must state how much
    # it filtered; the rmdup no-op survived a year because nobody differenced before/after.
    filter_metrics = MAPQ_dir + "/{sample}.filter_metrics.tsv"
  params:
    samtools = config["par_postalign"]["samtoolsLoc"],
    MAPQ     = config["par_postalign"]["MAPQ"]
  log:
    LOG_BENCHMARK_dir + "/MAPQf.{sample}.log"
  threads: 4
  shell:
    """
    (
    set -euo pipefail
    {params.samtools} sort -o {output.MAPQsort:q} --threads {threads} {input.bam:q}
    {params.samtools} index {output.MAPQsort:q}
    {params.samtools} view -b -q {params.MAPQ} -F 4 {output.MAPQsort:q} > {output.MAPQf:q}
    {params.samtools} index {output.MAPQf:q}
    {params.samtools} flagstat {output.MAPQf:q} > {output.stats:q}
    {params.samtools} view {output.MAPQf:q} | cut -f3,5,9 | gzip -f > {output.csv:q}

    # ── accounting ──────────────────────────────────────────────────────────
    n_in=$({params.samtools} view -c -@ {threads} {output.MAPQsort:q})
    n_out=$({params.samtools} view -c -@ {threads} {output.MAPQf:q})
    removed=$((n_in - n_out))

    # Hard-fail only on structurally impossible outcomes.
    if [ "$n_out" -eq 0 ]; then
      echo "ERROR: MAPQ filter left 0 reads for {wildcards.sample}" >&2
      exit 1
    fi
    if [ "$n_out" -gt "$n_in" ]; then
      echo "ERROR: {wildcards.sample}: output ($n_out) exceeds input ($n_in)" >&2
      exit 1
    fi
    # Zero removal WARNS rather than fails: a library with no reads below MAPQ {params.MAPQ} and
    # none unmapped is improbable but not impossible, so failing could reject valid data. The
    # zero is still surfaced here and flagged NOOP: in the run summary.
    if [ "$removed" -eq 0 ]; then
      echo "WARNING: MAPQ filter removed 0 reads for {wildcards.sample}." >&2
      echo "         Reference: 8.6-10.2% on a 24-sample hCMEC/D3 run. Possible no-op -- investigate." >&2
    fi

    printf 'step\\treads_in\\treads_out\\tremoved\\tremoved_pct\\n' > {output.filter_metrics}
    printf 'samtools_MAPQ_filter\\t%s\\t%s\\t%s\\t%s\\n' "$n_in" "$n_out" "$removed" \
      "$(awk -v r="$removed" -v t="$n_in" 'BEGIN {{ printf "%.2f", 100*r/t }}')" \
      >> {output.filter_metrics}
    cat {output.filter_metrics}
    ) > {log} 2>&1
    """


rule samtools_remove_chrM:
  input:
    bam = rules.samtools_MAPQ_filter.output.MAPQf
  output:
    final_bam = chrM_dir + "/{sample}.q10.rmcM.bt2_s.bam",
    index2    = chrM_dir + "/{sample}.q10.rmcM.bt2_s.bam.bai",
    stats     = chrM_dir + "/{sample}.q10.rmcM.bt2_s.bam.stats",
    # ADDED 2026-10-20 — same rationale as samtools_MAPQ_filter: report what was filtered.
    filter_metrics = chrM_dir + "/{sample}.filter_metrics.tsv"
  params:
    samtools = config["par_postalign"]["samtoolsLoc"]
  log:
    # ADDED 2026-10-20. This rule previously had NO log directive at all, so its stderr went
    # only to the SLURM job file and was never kept with the output.
    LOG_BENCHMARK_dir + "/removeChrM.{sample}.log"
  threads: 1
  shell:
    """
    (
    set -euo pipefail
    {params.samtools} idxstats {input.bam:q} | cut -f 1 | grep chr | \
      grep -Pv "chrM|chrUn|random|hap" | \
      xargs {params.samtools} view -b {input.bam:q} > {output.final_bam:q}
    {params.samtools} index {output.final_bam:q}
    {params.samtools} flagstat {output.final_bam:q} > {output.stats:q}

    # ── accounting ──────────────────────────────────────────────────────────
    n_in=$({params.samtools} view -c -@ {threads} {input.bam:q})
    n_out=$({params.samtools} view -c -@ {threads} {output.final_bam:q})
    removed=$((n_in - n_out))

    if [ "$n_out" -eq 0 ]; then
      echo "ERROR: chrM removal left 0 reads for {wildcards.sample}" >&2
      exit 1
    fi
    if [ "$n_out" -gt "$n_in" ]; then
      echo "ERROR: {wildcards.sample}: output ($n_out) exceeds input ($n_in)" >&2
      exit 1
    fi
    # WARN rather than fail: a library genuinely free of mitochondrial reads is improbable but
    # not impossible. Surfaced here and flagged NOOP: in the run summary.
    if [ "$removed" -eq 0 ]; then
      echo "WARNING: chrM removal removed 0 reads for {wildcards.sample}." >&2
      echo "         Reference: 3.7-12.8% on a 24-sample hCMEC/D3 run. Possible no-op -- investigate." >&2
    fi

    printf 'step\\treads_in\\treads_out\\tremoved\\tremoved_pct\\n' > {output.filter_metrics}
    printf 'samtools_remove_chrM\\t%s\\t%s\\t%s\\t%s\\n' "$n_in" "$n_out" "$removed" \
      "$(awk -v r="$removed" -v t="$n_in" 'BEGIN {{ printf "%.2f", 100*r/t }}')" \
      >> {output.filter_metrics}
    cat {output.filter_metrics}
    ) > {log} 2>&1
    """


# ══════════════════════════════════════════════════════════════════════════════
# REWRITTEN 2026-10-17.
#
# The previous implementation ran `samtools rmdup -s`, which is a SILENT NO-OP on paired-end data:
# -s acts only on reads lacking the paired flag 0x1, and these BAMs are 100% paired. It exited 0,
# wrote a byte-identical copy of its input, and printed nothing at all. Every sample of both runs
# processed with it was affected; ~16-20% of reads are unremoved PCR duplicates, at a rate that
# rises with sequencing depth. Mechanism proved in claude_reports/rmdup_noop_mechanism.md.
#
# This version uses the supported `samtools markdup` chain: it MARKS before filtering, writes its
# own statistics, captures its log, and ASSERTS that it actually removed something.
# ══════════════════════════════════════════════════════════════════════════════
rule remove_duplicates:
  input:
    chrM_bam = rules.samtools_remove_chrM.output.final_bam
  output:
    # The marked BAM keeps every read, with duplicates flagged 0x400. Retaining it is the point of
    # mark-then-filter: the decision stays reversible and auditable. ~3.6 GB per sample.
    marked_bam    = RMdup_dir + "/{sample}.q10.rmcM.markdup.bt2_s.bam",
    marked_index  = RMdup_dir + "/{sample}.q10.rmcM.markdup.bt2_s.bam.bai",
    # NAME DELIBERATELY UNCHANGED from the old rule, so adjust_RSS and everything downstream
    # need no edit. This is the file with duplicates actually removed.
    rmDUP_bam     = RMdup_dir + "/{sample}.q10.rmcM.rmDUP.bt2_s.bam",
    index         = RMdup_dir + "/{sample}.q10.rmcM.rmDUP.bt2_s.bam.bai",
    flagstat_txt  = RMdup_dir + "/{sample}.ST.rmDUP.txt",
    markdup_stats = RMdup_dir + "/{sample}.markdup_stats.txt",
    dup_metrics   = RMdup_dir + "/{sample}.dup_metrics.tsv"
  params:
    samtools = config["par_postalign"]["samtoolsLoc"],
    # Sort scratch stays inside the output tree. Never /tmp.
    tmp_pfx  = RMdup_dir + "/{sample}.sorttmp"
  log:
    rmDup_log = RMdup_dir + "/{sample}.rmDup.log"
  threads: 4
  shell:
    """
    (
    set -euo pipefail

    echo "[$(date '+%F %T')] remove_duplicates: {wildcards.sample}"

    # markdup needs the MC and ms tags that only `fixmate -m` writes, and fixmate needs name order.
    # The four stages are PIPED, so none of the ~3.6 GB intermediates is ever written to disk.
    #   sort -n     name order, required by fixmate
    #   fixmate -m  add mate-coordinate (MC) and mate-score (ms) tags
    #   sort        back to coordinate order, required by markdup
    #   markdup -f  mark duplicates (0x400) AND write its statistics to a file
    {params.samtools} sort -n -@ {threads} -T {params.tmp_pfx}.n -O bam {input.chrM_bam:q} \
      | {params.samtools} fixmate -m -@ {threads} - - \
      | {params.samtools} sort -@ {threads} -T {params.tmp_pfx}.c -O bam - \
      | {params.samtools} markdup -@ {threads} -f {output.markdup_stats} - {output.marked_bam}
    {params.samtools} index -@ {threads} {output.marked_bam}

    # Filter the marked duplicates out. -F 1024 drops anything flagged 0x400.
    {params.samtools} view -@ {threads} -b -F 1024 {output.marked_bam} > {output.rmDUP_bam}
    {params.samtools} index -@ {threads} {output.rmDUP_bam}
    {params.samtools} flagstat -@ {threads} {output.rmDUP_bam} > {output.flagstat_txt}

    # ── ASSERTIONS ──────────────────────────────────────────────────────────
    # The old rule's defining failure was that it removed nothing and said nothing. These checks
    # turn that exact outcome into a visible job failure instead of a silent pass.
    n_in=$({params.samtools} view -c -@ {threads} {output.marked_bam})
    n_dup=$({params.samtools} view -c -@ {threads} -f 1024 {output.marked_bam})
    n_out=$({params.samtools} view -c -@ {threads} {output.rmDUP_bam})

    if [ "$n_dup" -eq 0 ]; then
      echo "ERROR: markdup flagged 0 duplicates in {wildcards.sample}." >&2
      echo "       Refusing to pass an unmodified BAM off as deduplicated." >&2
      exit 1
    fi
    if [ "$((n_in - n_dup))" -ne "$n_out" ]; then
      echo "ERROR: read accounting failed for {wildcards.sample}:" >&2
      echo "       marked=$n_in - duplicates=$n_dup != kept=$n_out" >&2
      exit 1
    fi

    # Duplication rate as a first-class output, not a number nobody computes.
    printf 'sample\\treads_in\\tduplicates\\tdup_pct\\treads_out\\n' > {output.dup_metrics}
    printf '%s\\t%s\\t%s\\t%s\\t%s\\n' \
      "{wildcards.sample}" "$n_in" "$n_dup" \
      "$(awk -v d="$n_dup" -v t="$n_in" 'BEGIN {{ printf "%.2f", 100*d/t }}')" \
      "$n_out" >> {output.dup_metrics}
    cat {output.dup_metrics}

    rm -f {params.tmp_pfx}.n*.bam {params.tmp_pfx}.c*.bam
    echo "[$(date '+%F %T')] done: {wildcards.sample}"
    ) > {log.rmDup_log} 2>&1
    """


# The adjust_RSS rule shifts reads to account for the Tn5 transposase 9 bp binding offset.
# Forward strand reads (+4 bp) and reverse strand reads (-5 bp) are adjusted separately.
# This +4/-5 correction is the standard approximation for Tn5's 9 bp binding footprint
# and is required for accurate nucleosome-free region and peak calling analysis.

rule adjust_RSS:
  input:
    rmcM_bam = rules.remove_duplicates.output.rmDUP_bam
  output:
    bam   = FINAL_dir + "/{sample}.final.bam",
    stats = RSS_dir   + "/{sample}.ST.adRSS.txt",
    csv   = RSS_dir   + "/{sample}.adRSS.csv"
  params:
    samtools = config["par_postalign"]["samtoolsLoc"]
  threads: 1
  shell:
    """
    time \
    cat \
      <({params.samtools} view -H {input.rmcM_bam:q}) \
      <({params.samtools} view -F 16 {input.rmcM_bam:q} | awk 'BEGIN {{OFS = "\\t"}} ; {{$4=$4+4; print $0}}') \
      <({params.samtools} view -f 16 {input.rmcM_bam:q} | awk 'BEGIN {{OFS = "\\t"}} ; {{$4=$4-5; print $0}}') | \
    {params.samtools} view -S -b -o {output.bam:q} - &&
    {params.samtools} flagstat {output.bam:q} > {output.stats:q} &&
    {params.samtools} view {output.bam:q} | cut -f3,5,9 | gzip -f > {output.csv:q}
    """


rule bigwig:
  input:
    rules.adjust_RSS.output.bam
  output:
    bam_final = FINAL_dir + "/{sample}.final_s.bam",
    index     = FINAL_dir + "/{sample}.final_s.bam.bai",
    bw        = FINAL_dir + "/{sample}.final_output_bam.bw"
  params:
    samtools    = config["par_postalign"]["samtoolsLoc"],
    bamCoverage = config["par_postalign_qc"]["bamCoverageLoc"]
  message:
    "{ruleDisplayMessage}Sorting, indexing, and converting {input:q} to bigwig..."
  threads: 4
  shell:
    """
    {params.samtools} sort -o {output.bam_final:q} --threads {threads} {input:q} &&
    {params.samtools} index {output.bam_final:q} &&
    {params.bamCoverage} \
      -b {output.bam_final:q} \
      -o {output.bw} \
      --binSize 50 \
      --effectiveGenomeSize 2864785220 \
      --normalizeUsing RPGC \
      --numberOfProcessors {threads} \
      --minMappingQuality 10
    """


rule call_peaks_macs2:
  input:
    bam = FINAL_dir + "/{sample}.final_s.bam"
  params:
    macs2      = config["par_postalign_qc"]["macs2Loc"],
    sampleName = "{sample}"
  output:
    peak = MACS2_dir + "/{sample}_peaks.narrowPeak"
  log:
    out = LOG_BENCHMARK_dir + "/macs2.{sample}.out",
    err = LOG_BENCHMARK_dir + "/macs2.{sample}.err"
  message:
    "{ruleDisplayMessage}Calling peaks on {input.bam:q} with MACS2..."
  threads: 1
  shell:
    """
    {params.macs2} callpeak \
      -t {input.bam} \
      -f BAM -g hs -n {params.sampleName} \
      --outdir {ROOT_dir}/6.MACS2_peaks \
      --nomodel --shift -100 --extsize 200 -q 0.01 \
      > {log.out} 2> {log.err}
    """


rule consensus_peaks:
  input:
    expand(MACS2_dir + "/{sample}_peaks.narrowPeak", sample = allSamplesUnique)
  output:
    peaks          = MACS2_dir + "/consensus_peaks.bed",
    filtered_peaks = MACS2_dir + "/consensus_peaks.filtered.bed"
  params:
    bedtools  = config["par_postalign_qc"]["bedtoolsLoc"],
    blacklist = config["par_postalign_qc"]["blacklist_bed_file"]
  log:
    LOG_BENCHMARK_dir + "/consensus_peaks.log"
  message:
    "{ruleDisplayMessage}Merging all MACS2 narrowPeak files to create consensus peaks..."
  threads: 1
  shell:
    """
    cat {input} | sort -k1,1 -k2,2n | {params.bedtools} merge -i - > {output.peaks}

    {params.bedtools} intersect -v -a {output.peaks} -b {params.blacklist} > {output.filtered_peaks}
    """


rule tss_enrichment:
  input:
    bw = FINAL_dir + "/{sample}.final_output_bam.bw"
  params:
    computeMatrix = config["par_postalign_qc"]["computeMatrixLoc"],
    plotProfile   = config["par_postalign_qc"]["plotProfileLoc"],
    tss           = config["par_postalign_qc"]["tss_bed_file"]
  output:
    matrix = TSS_matrix_dir + "/{sample}.matrix.gz",
    plot   = TSS_plot_dir   + "/{sample}_TSS_enrichment.png"
  threads: 4
  log:
    LOG_BENCHMARK_dir + "/TSS_enrichment.{sample}.log"
  message:
    "{ruleDisplayMessage}Computing TSS enrichment matrix and plot for {input.bw:q} ..."
  shell:
    """
    {params.computeMatrix} reference-point \
      --referencePoint TSS \
      -b 2000 -a 2000 \
      -R {params.tss} \
      -S {input.bw} \
      --skipZeros \
      --sortRegions descend \
      --sortUsing mean \
      -o {output.matrix} \
      -p {threads} > {log} 2>&1

    {params.plotProfile} -m {output.matrix} -out {output.plot}
    """


rule fingerprint_plot:
  input:
    bam = FINAL_dir + "/{sample}.final_s.bam"
  params:
    plotFingerprint = config["par_postalign_qc"]["plotFingerprintLoc"]
  output:
    plot = Fingerprint_dir + "/{sample}_fingerprint_plot.png"
  threads: 1
  log:
    LOG_BENCHMARK_dir + "/{sample}_Fingerprint_plot.log"
  message:
    "{ruleDisplayMessage}Generating fingerprint plot for {input.bam:q} ..."
  shell:
    """
    {params.plotFingerprint} \
      -b {input.bam} \
      -plot {output.plot} > {log} 2>&1
    """


rule fragment_length_distribution:
  input:
    bam = FINAL_dir + "/{sample}.final_s.bam"
  params:
    bamPEFragmentSize = config["par_postalign_qc"]["bamPEFragmentSizeLoc"],
    sampleName        = "{sample}"
  output:
    png = Fragment_dir + "/{sample}_fragment_length.png"
  threads: 4
  log:
    LOG_BENCHMARK_dir + "/Fragment_length.{sample}.log"
  message:
    "{ruleDisplayMessage}Computing fragment length distribution for {input.bam:q} ..."
  shell:
    """
    {params.bamPEFragmentSize} \
      -b {input.bam} \
      --verbose \
      --maxFragmentLength 1000 \
      --histogram {output.png} \
      --plotTitle {params.sampleName} \
      --samplesLabel "" \
      --binSize 500 \
      --distanceBetweenBins 500000 \
      -p {threads} > {log} 2>&1
    """


rule frip_score:
  input:
    bam   = FINAL_dir + "/{sample}.final_s.bam",
    peaks = MACS2_dir + "/consensus_peaks.filtered.bed"
  params:
    bedtools = config["par_postalign_qc"]["bedtoolsLoc"],
    samtools = config["par_postalign"]["samtoolsLoc"]
  output:
    score = FRiP_dir + "/{sample}_frip.txt"
  log:
    LOG_BENCHMARK_dir + "/FRiP_score.{sample}.log"
  message:
    "{ruleDisplayMessage}Calculating FRiP score for {input.bam:q} ..."
  shell:
    """
    FRIP=$(echo "scale=4; \
    $({params.bedtools} intersect -a "{input.bam}" -b "{input.peaks}" -bed | wc -l) / \
    $({params.samtools} view -c "{input.bam}")" | bc)

    echo "$FRIP" > "{output.score}"
    """


rule merge_frip_scores:
  input:
    expand(FRiP_dir + "/{sample}_frip.txt", sample = config["samples"])
  output:
    FRiP_dir + "/frip_scores.tsv"
  message:
    "{ruleDisplayMessage}Merging all individual FRiP scores into a single file ..."
  shell:
    """
    echo -e "sample\\tfrip_score" > {output}
    for f in {input}; do
        sample=$(basename "$f" _frip.txt)
        score=$(grep -o '[0-9.]*$' "$f")
        echo -e "${{sample}}\\t${{score}}"
    done | sort >> {output}
    """


rule featureCounts:
  input:
    bams  = expand(FINAL_dir + "/{sample}.final_s.bam", sample = config["samples"]),
    peaks = MACS2_dir + "/consensus_peaks.filtered.bed"
  params:
    featureCounts = config["par_postalign_qc"]["featureCountsLoc"]
  output:
    saf    = FeatureCounts_dir + "/consensus_filtered_peaks.saf",
    counts = FeatureCounts_dir + "/counts.txt"
  log:
    LOG_BENCHMARK_dir + "/featureCounts.log"
  threads: 16
  message:
    "{ruleDisplayMessage}Generating count matrix with featureCounts..."
  shell:
    """
    awk 'BEGIN{{OFS="\\t"; print "GeneID","Chr","Start","End","Strand"}} \
    {{print "peak"NR, $1, $2, $3, "."}}' \
    {input.peaks} > {output.saf}

    {params.featureCounts} -F SAF \
      -a {output.saf} \
      -o {output.counts} \
      -T {threads} \
      --read2pos 5 \
      -p \
      {input.bams} > {log} 2>&1
    """


# ══════════════════════════════════════════════════════════════════════════════
# ADDED 2026-10-20 — run summary and MultiQC. Both are OPTIONAL and default OFF
# (par_general.qc_summary / par_general.run_multiqc). When off, rule all's conditional
# targets are empty lists and neither rule enters the DAG.
#
# WHY THIS EXISTS: the samtools rmdup no-op survived a year undetected because a filtering
# step reported nothing and nobody differenced its before/after counts. The information was
# present the whole time -- chrM/*.stats and RMdup/*.ST.rmDUP.txt sat side by side for 120
# samples -- but the subtraction was never performed. This rule performs it, for every stage,
# and grades the result against ENCODE ATAC-seq standards.
# ══════════════════════════════════════════════════════════════════════════════

rule qc_summary:
  input:
    # Declared outputs of the per-sample rules, so the DAG ordering is correct. Logs and the
    # optional metric files are read opportunistically by the R script, NOT declared here --
    # they are absent when a run is seeded mid-pipeline, and must not block the rule.
    bams   = expand(FINAL_dir + "/{sample}.final_s.bam",      sample = config["samples"]),
    peaks  = expand(MACS2_dir + "/{sample}_peaks.narrowPeak", sample = config["samples"]),
    tss    = expand(TSS_matrix_dir + "/{sample}.matrix.gz",   sample = config["samples"]),
    frip   = FRiP_dir          + "/frip_scores.tsv",
    counts = FeatureCounts_dir + "/counts.txt"
  output:
    tsv = SUMMARY_dir + "/run_summary.tsv",
    txt = SUMMARY_dir + "/run_summary.txt"
  params:
    # workflow.basedir is the directory holding this Snakefile, so the wrapper travels with the
    # pipeline copy. No `import os` needed, and no dependence on the invocation's cwd.
    wrapper  = workflow.basedir + "/qc_summary.sh",
    rscript  = config["par_postalign_qc"]["rscriptLoc"],
    outdir   = ROOT_dir,
    samples  = ",".join(config["samples"])
  log:
    LOG_BENCHMARK_dir + "/qc_summary.log"
  message:
    "{ruleDisplayMessage}Tabulating per-sample QC across all stages, graded against ENCODE standards ..."
  threads: 1
  shell:
    """
    bash {params.wrapper:q} \
      --rscript {params.rscript:q} \
      --outdir  {params.outdir:q} \
      --samples {params.samples:q} \
      --out-tsv {output.tsv:q} \
      --out-txt {output.txt:q} \
      > {log} 2>&1
    """


rule multiqc:
  input:
    # Depends on the same end-of-pipeline artefacts, so MultiQC only runs once everything that
    # it would scan actually exists.
    bams   = expand(FINAL_dir + "/{sample}.final_s.bam", sample = config["samples"]),
    counts = FeatureCounts_dir + "/counts.txt"
  output:
    html = SUMMARY_dir + "/multiqc/multiqc_report.html"
  params:
    multiqc = config["par_postalign_qc"]["multiqcLoc"],
    scandir = ROOT_dir,
    outdir  = SUMMARY_dir + "/multiqc"
  log:
    LOG_BENCHMARK_dir + "/multiqc.log"
  message:
    "{ruleDisplayMessage}Running MultiQC over the output tree ..."
  threads: 1
  shell:
    """
    (
    set -euo pipefail
    # --force: overwrite a previous report rather than writing multiqc_report_1.html, which
    #          would leave the declared output missing and fail the rule.
    {params.multiqc:q} --force --outdir {params.outdir:q} {params.scandir:q}
    ) > {log} 2>&1
    """


# ══════════════════════════════════════════════════════════════════════════════
# ADDED 2026-10-21 — TSS enrichment computed by ENCODE'S OWN SCRIPT, in ENCODE's
# container. This REPLACES a local R implementation that was deleted from
# qc_summary.R. Read this before changing anything here.
#
# WHY IT REPLACED THE LOCAL VERSION
#   Measured on one library, each variable isolated:
#
#     qc_summary.R  (50bp bigwig + Ensembl TSS)      11.63   <- what we reported
#     ENCODE script, our BAM + Ensembl TSS           17.18   (+48%, signal substrate)
#     ENCODE script, our BAM + ENCODE TSS            25.97   (+51%, annotation)
#     ENCODE script, MAPQ 30 instead of MAPQ 10      17.27   (+0.5%, negligible)
#
#   The local ARITHMETIC was correct — it reproduced deeptools' own plotProfile
#   aggregation to the decimal. Two inputs were wrong:
#     1. SUBSTRATE. bamCoverage --binSize 50 makes the bigwig a 50bp step function
#        of full-read coverage. ENCODE reads the BAM at 10bp with reads shifted
#        -readLen/2 onto the Tn5 cut site. Averaging over 50bp blunts the
#        nucleosome-free peak — precisely the max() the formula takes.
#     2. ANNOTATION. See human_refs/read_me.txt.
#
#   Converging the local version would have meant rebuilding bigwigs at 10bp
#   purely for QC and still approximating. Do not reinstate it.
#
# FIVE THINGS THAT WILL BREAK THIS IF CHANGED CARELESSLY
#   1. INPUT MUST BE rmDUP_bam, NEVER final_s.bam. ENCODE's script applies its own
#      -readLen/2 shift. final_s.bam has ALREADY had the Tn5 +4/-5 shift applied by
#      adjust_RSS, so feeding it would DOUBLE-SHIFT. rmDUP_bam is deduplicated,
#      chrM-filtered and unshifted — exactly ENCODE's "nodup BAM from task filter".
#   2. OUTPUT NAMES. The script derives its output prefix from the input BAM
#      basename (strip_ext_bam), so it writes {sample}.q10.rmcM.rmDUP.bt2_s.*.
#      We rename to {sample}.* afterwards. Remove the rename and the declared
#      outputs will not match what is produced, and the rule will fail.
#   3. chrom.sizes IS DERIVED FROM THE BAM HEADER, deliberately. Do NOT substitute
#      ENCODE's GRCh38_EBV.chrom.sizes: a contig-naming mismatch is what broke the
#      first attempt (Ensembl 'chrMT' vs our 'chrM'), producing negative coordinates
#      and a MalformedBedLineError. Deriving from the BAM guarantees agreement.
#   4. The >=2kb-from-chromosome-end filter is a NO-OP for ENCFF493CCB
#      (19,897 -> 19,897, verified). It is kept only to protect a future swapped-in
#      BED. Do not delete it as dead code.
#   5. `apptainer exec --pwd {params.workdir}` on the script invocation. The script
#      writes a ~1.4GB intermediate ("<prefix>.no_rg.bam") relative to the process
#      CWD, NOT into --out-dir. Without --pwd that CWD is this pipeline directory.
#      See the comment at the call site before removing it.
#
# apptainer is called BY BARE NAME with a command -v guard, matching the lab's
# chrombpnet pipeline convention: it is node infrastructure (like sbatch/sacct),
# not a conda-env tool.
#
# STATUS: TESTED — ENCODE's reference implementation, run in their container,
# reproducing on our data. NOT validated against a published ENCODE value for a
# public dataset, so "ENCODE-compliant method" is supportable; "validated against
# ENCODE results" is not.
# ══════════════════════════════════════════════════════════════════════════════

rule tss_enrich_encode:
  input:
    bam = rules.remove_duplicates.output.rmDUP_bam
  output:
    qc  = TSS_encode_dir + "/{sample}.tss_enrich.qc",
    png = TSS_encode_dir + "/{sample}.tss_enrich.png",
    big = TSS_encode_dir + "/{sample}.large_tss_enrich.png"
  params:
    sif      = config["par_postalign_qc"]["encodeSifLoc"],
    tss      = config["par_postalign_qc"]["encodeTssBed"],
    read_len = config["par_postalign_qc"]["readLen"],
    samtools = config["par_postalign"]["samtoolsLoc"],
    workdir  = TSS_encode_dir + "/{sample}_work",
    script   = "/software/atac-seq-pipeline/src/encode_task_tss_enrich.py"
  log:
    LOG_BENCHMARK_dir + "/tss_enrich_encode.{sample}.log"
  message:
    "{ruleDisplayMessage}Computing ENCODE TSS enrichment for {wildcards.sample} ..."
  threads: 1
  shell:
    """
    (
    set -euo pipefail

    command -v apptainer >/dev/null 2>&1 || {{
      echo "ERROR: apptainer not found on this node." >&2
      exit 1
    }}
    [ -f {params.sif:q} ] || {{
      echo "ERROR: ENCODE SIF not found: {params.sif}" >&2
      echo "       Check par_postalign_qc.encodeSifLoc in config.yaml." >&2
      exit 1
    }}
    # Verify the script INSIDE the image. A host-side test cannot see into the SIF,
    # so a relocated-but-broken image would otherwise fail obscurely much later.
    apptainer exec {params.sif:q} test -f {params.script:q} < /dev/null || {{
      echo "ERROR: {params.script} missing inside {params.sif} — wrong or corrupt image." >&2
      exit 1
    }}

    rm -rf {params.workdir:q} && mkdir -p {params.workdir:q}

    # chrom.sizes from THIS BAM's header — see note 3 above.
    {params.samtools} view -H {input.bam:q} \
      | awk '$1=="@SQ"{{sub("SN:","",$2); sub("LN:","",$3); print $2"\\t"$3}}' \
      > {params.workdir:q}/chrom.sizes

    # Safety filter — no-op for ENCFF493CCB, see note 4 above.
    zcat -f {params.tss:q} \
      | awk 'NR==FNR{{len[$1]=$2; next}} ($1 in len) && $2>2000 && $3<len[$1]-2000' \
          {params.workdir:q}/chrom.sizes - \
      > {params.workdir:q}/tss.bed
    echo "TSS regions after filter: $(wc -l < {params.workdir:q}/tss.bed)"

    # The script writes <bam-basename-without-.bam>.* into --out-dir.
    #
    # --pwd IS LOAD-BEARING, DO NOT DROP IT. encode_task_tss_enrich.py honours
    # --out-dir only for its declared outputs. The read-group-stripped BAM copy it
    # makes on the way (~1.4GB, "<prefix>.no_rg.bam") is written RELATIVE TO THE
    # PROCESS CWD, which apptainer otherwise sets to the directory Snakemake
    # launched from — i.e. this pipeline directory. The script deletes it on
    # success, so a completed run leaves nothing and the leak is invisible; on
    # FAILURE it stays, and 24 failed samples would drop ~34GB of stray BAMs into
    # the pipeline tree. Pointing the container CWD at the per-sample work dir
    # means the stray lands where `rm -rf {params.workdir}` already cleans up, on
    # both paths.
    #
    # --pwd rather than a host-side `cd`: every path in this rule is absolute
    # (they all derive from config par_general.outdir), so a `cd` would work
    # today, but it would silently break the moment someone configured a relative
    # outdir. --pwd changes nothing outside the container.
    apptainer exec --bind /fast:/fast --pwd {params.workdir:q} {params.sif:q} \
      python {params.script:q} \
        --nodup-bam {input.bam:q} \
        --tss       {params.workdir:q}/tss.bed \
        --chrsz     {params.workdir:q}/chrom.sizes \
        --read-len  {params.read_len} \
        --out-dir   {params.workdir:q} < /dev/null

    prefix=$(basename {input.bam:q} .bam)       # see note 2 above
    mv {params.workdir:q}/"${{prefix}}".tss_enrich.qc        {output.qc:q}
    mv {params.workdir:q}/"${{prefix}}".tss_enrich.png       {output.png:q}
    mv {params.workdir:q}/"${{prefix}}".large_tss_enrich.png {output.big:q}

    score=$(cat {output.qc:q})
    echo "ENCODE TSS enrichment for {wildcards.sample}: ${{score}}"
    # Sanity floor only. ENCODE grading (<5 concerning / 5-7 acceptable / >7 ideal)
    # is applied in the run summary, not here — a low-but-real score is a finding,
    # not a job failure. Zero or unparseable means the computation did not happen.
    awk -v s="${{score}}" 'BEGIN{{ if (s+0 <= 0) exit 1 }}' || {{
      echo "ERROR: non-positive/unparseable TSS score for {wildcards.sample}: ${{score}}" >&2
      exit 1
    }}

    # The script leaves a read-group-stripped BAM copy (~1.4GB) behind.
    rm -rf {params.workdir:q}
    ) > {log} 2>&1
    """
