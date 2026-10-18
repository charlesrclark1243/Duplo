# deduplicate.smk - Clustering and deduplication rules
# Uses Dedup2 C++ binaries for efficient read deduplication
#
# Pipeline stages:
#   1. extract_read_metadata - Extract read lengths from trimmed FASTQ
#   2. length_cluster - Group reads by length (1% tolerance)
#   3. split_bins - Split oversized bins for parallel processing
#   4. similarity_cluster_all - Per-bin similarity clustering + rep selection
#      (parallel via shell script, controlled concurrency)
#   5. collect_merge_input - Prepare merge inputs for split bins (shuffle+split)
#   6. merge_loop - Iterative merge clustering until convergence
#      (parallel via shell script, controlled concurrency)
#   7. assemble_final_clusters - Expand rep clusters to original reads
#   8a. extract_consensus_inputs - Prepare per-cluster FASTAs + quality strings
#   8b. run_consensus_msa - Run spoa on each cluster in parallel
#   8c. build_consensus_fastq - Build consensus reads + duplicate read set
#
# Host removal is performed AFTER deduplication output generation (see host_removal.smk)

import re

# Constrain wildcards to prevent ambiguous rule matching.
#
# This must be the exact set of sample names, not a permissive pattern. Several rules produce
# "{sample}_<suffix>.json" outputs whose names are themselves valid "{sample}_..." matches, so a
# loose pattern lets Snakemake invent samples: it resolved "bc03_presplit_clusters.json" as
# apply_anchor_split with sample="bc03_presplit", then needed
# "bc03_presplit_presplit_clusters.json", and recursed until PeriodicWildcardError.
_SAMPLE_RE = "|".join(re.escape(s) for s in SAMPLES) if SAMPLES else "[^/]+"


wildcard_constraints:
    sample=_SAMPLE_RE,

# C++ binary directory (relative to workflow root)
CPP_BIN_DIR = config.get("cpp_bin_dir", "cpp/bin")

# --- Configurable ------------------------------------------------------------
LENGTH_TOLERANCE = config.get("length_tol", 0.045)
JACCARD_THRESHOLD = config.get("seq_jaccard_threshold", 0.10)
KMER_SIZE = config.get("seq_kmer_size", 15)
SEQ_MAX_BIN_SIZE = config.get("seq_max_bin_size", 40000)
# edlib re-scores every dashing2 candidate; Jaccard only selects candidates and is never an
# edge score on its own. seq_edit_frac is the maximum accepted edit distance as a fraction of
# the longer read -- a divergence budget, not an identity -- and it also sets that path's edge
# floor to (1 - seq_edit_frac), so the aligner's ceiling and the graph's floor stay consistent.
SEQ_EDIT_FRAC = config.get("seq_edit_frac", 0.30)
ENDPOINT_MAX_BIN_SIZE = config.get("endpoint_max_bin_size", 10000)
MAX_MERGE_ITERATIONS = config.get("seq_max_iterations", 10)
ENDPOINT_MAX_ITERATIONS = config.get("endpoint_max_iterations", 15)
# 0.70 default, matching config/config.yaml. A config omitting this key used to fall back to
# 0.5, which on the current binary means a genuine 0.5 -- 30 edits on a 60bp anchor record,
# dense enough that Leiden stops subdividing and the endpoint filter silently does nothing.
ENDPOINT_ANI_THRESHOLD = config.get("endpoint_ani_threshold", 0.7)
RUN_VISUALIZATION = config.get("run_visualization", False)

# --- Ablation only: partitioner overrides ---------------------------------------
# Not pipeline parameters and not in config/config.yaml. The pipeline partitions read similarity
# with single-linkage connected components ("cc") and the endpoint filter with Leiden-CPM
# ("leiden"); experiments/ablations/ swaps each in turn. At the defaults no flag is passed, so the
# commands are exactly the pipeline's own.
SEQ_PARTITION = config.get("seq_partition", "cc")
ANCHOR_PARTITION = config.get("anchor_partition", "leiden")
# CPM resolution for the read graph when seq_partition is "leiden". Fixed a priori to the
# endpoint filter's resolution, not tuned.
SEQ_LEIDEN_RESOLUTION = config.get("seq_leiden_resolution", 0.05)
for _k, _v in (("seq_partition", SEQ_PARTITION), ("anchor_partition", ANCHOR_PARTITION)):
    if _v not in ("cc", "leiden"):
        raise ValueError(f"{_k} must be 'cc' or 'leiden', not {_v!r}")
SEQ_PARTITION_FLAG = (
    f"--partition leiden --leiden-resolution {SEQ_LEIDEN_RESOLUTION}"
    if SEQ_PARTITION == "leiden" else ""
)
# Ablation only (2026-10-16): compare reads in both orientations in similarity clustering.
if str(config.get("both_orientations", "false")).lower() in ("1", "true", "yes"):
    SEQ_PARTITION_FLAG = (SEQ_PARTITION_FLAG + " --both-orientations").strip()
ANCHOR_PARTITION_FLAG = "--partition cc" if ANCHOR_PARTITION == "cc" else ""

# --- Hard-coded: fixed constants, not knobs ----------------------------------
MIN_LENGTH_CLUSTER_SIZE = 2      # a bin needs two reads to hold a duplicate pair
TARGET_KMERS = 1024              # sketch size for the dashing2 prefilter
OVERLAP_FACTOR = 2               # each read appears in this many merge sub-bins
K_REPS = int(config.get("k_reps", 8))  # representatives per cluster sent to the merge step (8; a knob only for the 2026-10 sweep)
CONVERGENCE_TOLERANCE = 0.005    # converge when the rep count moves less than 0.5%
ANCHOR_LEN = 30                  # bases taken from each read end
ANCHOR_RESOLUTION = 0.05         # Leiden-CPM resolution for the endpoint split

# --- Concurrency: derived from the profile, not configured -------------------
# threads_per_job sets how wide one per-bin job runs; the NUMBER of concurrent jobs follows from
# the cores the profile grants, so `--cores` (or the slurm profile's set-threads) is what scales
# the stage and the declared `threads` stays honest.
#
# The per-job cost is not always threads_per_job. Similarity clustering shells out to
# `dashing2 -p N`, which is N workers PLUS a main thread, so a 4-thread job really occupies 5.
# Budgeting for 4 is how a rule declaring 16 ends up running 20. The endpoint filter passes
# --no-sketch-prefilter, so dashing2 never launches and its jobs cost exactly threads_per_job.
THREADS_PER_JOB = max(1, int(config.get("threads_per_job", 4)))
SEQ_JOB_COST = THREADS_PER_JOB + 1   # + dashing2's main thread
ANCHOR_JOB_COST = THREADS_PER_JOB    # no dashing2 on this path


def _profile_cores(default=16):
    """Cores the active profile grants. The slurm executor may leave --cores unset, and there
    set-threads overrides the declaration anyway, so the fallback only has to be sane."""
    try:
        cores = int(workflow.cores)
    except (TypeError, ValueError, AttributeError):
        return default
    return cores if cores > 0 else default


CLUSTER_THREADS = _profile_cores()


def seq_jobs(wildcards, threads):
    return max(1, threads // SEQ_JOB_COST)


def anchor_jobs(wildcards, threads):
    return max(1, threads // ANCHOR_JOB_COST)


# Valgrind memory debugging (for development only - very slow!)
# Enable with: --config run_valgrind=True
RUN_VALGRIND = config.get("run_valgrind", False)
VALGRIND_CMD = "valgrind --leak-check=full --show-leak-kinds=all --track-origins=yes" if RUN_VALGRIND else ""


# =============================================================================
# READ METADATA EXTRACTION (Step 1)
# =============================================================================

rule extract_read_metadata:
    """Step 1: Extract read lengths from trimmed FASTQ for clustering."""
    input:
        fastq=f"{OUTDIR}/{{sample}}_trimmed.fastq.gz",
    output:
        json=f"{OUTDIR}/{{sample}}_alignments.json",
        logfile=f"{OUTDIR}/{{sample}}_extract_metadata.log",
    params:
        cpp_bin=CPP_BIN_DIR,
        valgrind=VALGRIND_CMD,
    benchmark:
        f"{BENCHDIR}/{{sample}}_extract_metadata.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_extract_metadata_snakemake.log"
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_extract_metadata \
            --infile {input.fastq} \
            --outfile {output.json} \
            --logfile {output.logfile}
        """


# =============================================================================
# LENGTH-BASED CLUSTERING (Step 2)
# =============================================================================

rule length_cluster:
    """Step 2: Group reads by length (default 1% tolerance)."""
    input:
        json=f"{OUTDIR}/{{sample}}_alignments.json",
        reads=f"{OUTDIR}/{{sample}}_trimmed.fastq.gz",
    output:
        json=f"{OUTDIR}/{{sample}}_length_bins.json",
        outdir=temp(directory(f"{OUTDIR}/{{sample}}_length_bins_dir")),
        logfile=f"{OUTDIR}/{{sample}}_length_bins.log",
    params:
        tol=LENGTH_TOLERANCE,
        min_size=MIN_LENGTH_CLUSTER_SIZE,
        cpp_bin=CPP_BIN_DIR,
        valgrind=VALGRIND_CMD,
    benchmark:
        f"{BENCHDIR}/{{sample}}_length_cluster.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_length_cluster_snakemake.log"
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_length_cluster \
            --windows-json {input.json} \
            --reads {input.reads} \
            --outfile {output.json} \
            --outdir {output.outdir} \
            --logfile {output.logfile} \
            --tol {params.tol} \
            --min-size {params.min_size}
        """


# =============================================================================
# SPLIT BINS (Step 3)
# =============================================================================

rule split_bins:
    """Step 3: Split oversized length bins for parallel processing."""
    input:
        bins_json=f"{OUTDIR}/{{sample}}_length_bins.json",
        bins_dir=f"{OUTDIR}/{{sample}}_length_bins_dir",
    output:
        split_json=f"{OUTDIR}/{{sample}}_split_bins.json",
        split_dir=temp(directory(f"{OUTDIR}/{{sample}}_split_bins_dir")),
    params:
        max_bin_size=SEQ_MAX_BIN_SIZE,
        cpp_bin=CPP_BIN_DIR,
        valgrind=VALGRIND_CMD,
    benchmark:
        f"{BENCHDIR}/{{sample}}_split_bins.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_split_bins_snakemake.log"
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_split_bins \
            --bins-json {input.bins_json} \
            --bins-dir {input.bins_dir} \
            --out-json {output.split_json} \
            --out-dir {output.split_dir} \
            --max-bin-size {params.max_bin_size}
        """


# =============================================================================
# PER-BIN SIMILARITY CLUSTERING + REP SELECTION (Step 4)
# =============================================================================

rule similarity_cluster_all:
    """Step 4: Cluster all bins by similarity and select representatives.

    Runs duplo_similarity_cluster + duplo_select_representatives for each bin
    in parallel via shell script with controlled concurrency. Candidate pairs
    come from dashing2's Jaccard-passing pairs.
    """
    input:
        split_json=f"{OUTDIR}/{{sample}}_split_bins.json",
        split_dir=f"{OUTDIR}/{{sample}}_split_bins_dir",
    output:
        done=touch(f"{OUTDIR}/{{sample}}_bin_cluster_done.flag"),
    params:
        clusters_dir=f"{OUTDIR}/{{sample}}_bin_clusters",
        reps_dir=f"{OUTDIR}/{{sample}}_bin_reps",
        intermediate_dir=f"{OUTDIR}/{{sample}}_bin_intermediate",
        log_dir=f"{LOGDIR}/{{sample}}_bin_cluster_logs",
        cpp_bin=CPP_BIN_DIR,
        max_jobs=seq_jobs,
        threads_per_job=THREADS_PER_JOB,
        jaccard_threshold=JACCARD_THRESHOLD,
        edit_frac=SEQ_EDIT_FRAC,
        kmer_sizes=KMER_SIZE,
        target_kmers=TARGET_KMERS,
        k_reps=K_REPS,
        partition_flag=SEQ_PARTITION_FLAG,
        cleanup_flag="" if RUN_VISUALIZATION else "--cleanup-intermediates",
    conda:
        "../envs/duplo.yaml"
    threads: CLUSTER_THREADS
    benchmark:
        f"{BENCHDIR}/{{sample}}_similarity_cluster_all.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_similarity_cluster_all_snakemake.log"
    shell:
        """
        bash workflow/scripts/parallel_bin_cluster.sh \
            --split-json {input.split_json} \
            --bins-dir {input.split_dir} \
            --clusters-dir {params.clusters_dir} \
            --reps-dir {params.reps_dir} \
            --intermediate-dir {params.intermediate_dir} \
            --log-dir {params.log_dir} \
            --cpp-bin {params.cpp_bin} \
            --max-jobs {params.max_jobs} \
            --threads-per-job {params.threads_per_job} \
            --jaccard-threshold {params.jaccard_threshold} \
            --edit-frac {params.edit_frac} \
            --kmer-sizes {params.kmer_sizes} \
            --target-kmers {params.target_kmers} \
            --k-reps {params.k_reps} \
            {params.partition_flag} \
            {params.cleanup_flag} \
            > {log} 2>&1
        """


# =============================================================================
# COLLECT MERGE INPUT (Step 5)
# =============================================================================

rule collect_merge_input:
    """Step 5: Concatenate sub-bin reps, build expansion maps, shuffle+split for merge."""
    input:
        split_json=f"{OUTDIR}/{{sample}}_split_bins.json",
        cluster_done=f"{OUTDIR}/{{sample}}_bin_cluster_done.flag",
    output:
        manifest=f"{OUTDIR}/{{sample}}_merge_manifest.json",
        merge_dir=temp(directory(f"{OUTDIR}/{{sample}}_merge_input")),
        split_json=f"{OUTDIR}/{{sample}}_merge_iter0_split.json",
    params:
        cpp_bin=CPP_BIN_DIR,
        reps_dir=f"{OUTDIR}/{{sample}}_bin_reps",
        clusters_dir=f"{OUTDIR}/{{sample}}_bin_clusters",
        max_bin_size=SEQ_MAX_BIN_SIZE,
        overlap_factor=OVERLAP_FACTOR,
        k_reps=K_REPS,
        valgrind=VALGRIND_CMD,
    benchmark:
        f"{BENCHDIR}/{{sample}}_collect_merge_input.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_collect_merge_input_snakemake.log"
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_collect_merge_input \
            --split-json {input.split_json} \
            --reps-dir {params.reps_dir} \
            --clusters-dir {params.clusters_dir} \
            --out-manifest {output.manifest} \
            --out-dir {output.merge_dir} \
            --out-split-json {output.split_json} \
            --max-bin-size {params.max_bin_size} \
            --overlap {params.overlap_factor} \
            --k-reps {params.k_reps} \
            > {log} 2>&1
        """


# =============================================================================
# MERGE ITERATION LOOP (Step 6)
# =============================================================================

rule merge_loop:
    """Step 6: Iterative merge clustering until convergence.

    Runs the full merge iteration loop via shell script: per-iteration parallel
    similarity clustering + rep selection, then convergence check, repeated
    until converged. Handles the no-split-parents case internally (exits early).
    """
    input:
        manifest=f"{OUTDIR}/{{sample}}_merge_manifest.json",
        iter0_split=f"{OUTDIR}/{{sample}}_merge_iter0_split.json",
        merge_dir=f"{OUTDIR}/{{sample}}_merge_input",
    output:
        status=f"{OUTDIR}/{{sample}}_merge_done.txt",
    params:
        outdir=OUTDIR,
        cpp_bin=CPP_BIN_DIR,
        max_jobs=seq_jobs,
        threads_per_job=THREADS_PER_JOB,
        max_iterations=MAX_MERGE_ITERATIONS,
        convergence_tolerance=CONVERGENCE_TOLERANCE,
        max_bin_size=SEQ_MAX_BIN_SIZE,
        overlap_factor=OVERLAP_FACTOR,
        k_reps=K_REPS,
        jaccard_threshold=JACCARD_THRESHOLD,
        edit_frac=SEQ_EDIT_FRAC,
        kmer_sizes=KMER_SIZE,
        target_kmers=TARGET_KMERS,
        partition_flag=SEQ_PARTITION_FLAG,
        log_dir=f"{LOGDIR}/{{sample}}_merge_logs",
    conda:
        "../envs/duplo.yaml"
    threads: CLUSTER_THREADS
    benchmark:
        f"{BENCHDIR}/{{sample}}_merge_loop.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_merge_loop_snakemake.log"
    shell:
        """
        bash workflow/scripts/merge_loop.sh \
            --manifest {input.manifest} \
            --iter0-split {input.iter0_split} \
            --merge-input-dir {input.merge_dir} \
            --outdir {params.outdir} \
            --sample {wildcards.sample} \
            --cpp-bin {params.cpp_bin} \
            --max-jobs {params.max_jobs} \
            --threads-per-job {params.threads_per_job} \
            --max-iterations {params.max_iterations} \
            --convergence-tolerance {params.convergence_tolerance} \
            --max-bin-size {params.max_bin_size} \
            --overlap {params.overlap_factor} \
            --k-reps {params.k_reps} \
            --jaccard-threshold {params.jaccard_threshold} \
            --edit-frac {params.edit_frac} \
            --kmer-sizes {params.kmer_sizes} \
            --target-kmers {params.target_kmers} \
            {params.partition_flag} \
            --status-out {output.status} \
            --log-dir {params.log_dir} \
            > {log} 2>&1
        """


# =============================================================================
# ASSEMBLE FINAL CLUSTERS (Step 7)
# =============================================================================

# The endpoint filter always runs, so this writes the PRE-split clusters and apply_anchor_split
# (anchor_split.smk) writes the final clusters.json -- exactly one rule claims that output.
rule assemble_final_clusters:
    """Step 7: Expand representative clusters back to original read IDs.

    Expansion only -- no endpoint filtering. That is its own rule chain (anchor_split.smk),
    mirroring similarity clustering, so it inherits the same size cap and iterative merge.
    """
    input:
        manifest=f"{OUTDIR}/{{sample}}_merge_manifest.json",
        merge_done=f"{OUTDIR}/{{sample}}_merge_done.txt",
    output:
        clusters=f"{OUTDIR}/{{sample}}_presplit_clusters.json",
    params:
        cpp_bin=CPP_BIN_DIR,
        valgrind=VALGRIND_CMD,
    benchmark:
        f"{BENCHDIR}/{{sample}}_assemble_final_clusters.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_assemble_final_clusters_snakemake.log"
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_assemble_final_clusters \
            --manifest {input.manifest} \
            --out-clusters {output.clusters} \
            > {log} 2>&1
        """


# =============================================================================
# CONSENSUS GENERATION (Step 8)
# =============================================================================

rule extract_consensus_inputs:
    """Step 8a: Extract per-cluster FASTAs and quality data for consensus generation."""
    input:
        reads=f"{OUTDIR}/{{sample}}_trimmed.fastq.gz",
        clusters=f"{OUTDIR}/{{sample}}_clusters.json",
    output:
        fastas=temp(directory(f"{OUTDIR}/{{sample}}_consensus_fastas")),
        quals=temp(f"{OUTDIR}/{{sample}}_consensus_quals.json"),
        singletons=temp(f"{OUTDIR}/{{sample}}_singletons.fastq.gz"),
        done=touch(f"{OUTDIR}/{{sample}}_consensus_extract.done"),
    params:
        cpp_bin=CPP_BIN_DIR,
        valgrind=VALGRIND_CMD,
    benchmark:
        f"{BENCHDIR}/{{sample}}_extract_consensus_inputs.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_extract_consensus_inputs_snakemake.log"
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_extract_consensus_inputs \
            --clusters {input.clusters} \
            --reads {input.reads} \
            --fastas-dir {output.fastas} \
            --quals-json {output.quals} \
            --out-singletons {output.singletons} \
            > {log} 2>&1
        """


rule run_consensus_msa:
    """Step 8b: Run spoa on each cluster in parallel.
    Mode 0 (no vis): consensus only. Mode 2 (vis): consensus + MSA."""
    input:
        fastas=f"{OUTDIR}/{{sample}}_consensus_fastas",
        done=f"{OUTDIR}/{{sample}}_consensus_extract.done",
    output:
        alns=temp(directory(f"{OUTDIR}/{{sample}}_consensus_alns")),
        done=touch(f"{OUTDIR}/{{sample}}_consensus_msa.done"),
    params:
        max_jobs=lambda wildcards, threads: threads,
        spoa_mode=2 if RUN_VISUALIZATION else 0,
    threads: CLUSTER_THREADS
    conda:
        "../envs/duplo.yaml"
    benchmark:
        f"{BENCHDIR}/{{sample}}_run_consensus_msa.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_run_consensus_msa_snakemake.log"
    shell:
        """
        bash workflow/scripts/parallel_consensus.sh \
            --fastas-dir {input.fastas} \
            --alns-dir {output.alns} \
            --max-jobs {params.max_jobs} \
            --spoa-mode {params.spoa_mode} \
            > {log} 2>&1
        """


rule build_consensus_fastq:
    """Step 8c: Build consensus sequences and assemble final FASTQ outputs."""
    input:
        clusters=f"{OUTDIR}/{{sample}}_clusters.json",
        reads=f"{OUTDIR}/{{sample}}_trimmed.fastq.gz",
        quals=f"{OUTDIR}/{{sample}}_consensus_quals.json",
        singletons=f"{OUTDIR}/{{sample}}_singletons.fastq.gz",
        alns=f"{OUTDIR}/{{sample}}_consensus_alns",
        msa_done=f"{OUTDIR}/{{sample}}_consensus_msa.done",
    output:
        reads=f"{OUTDIR}/{{sample}}_dedup.fastq.gz",
        dupes=f"{OUTDIR}/{{sample}}_dup_reads.fastq.gz",
    params:
        cpp_bin=CPP_BIN_DIR,
        valgrind=VALGRIND_CMD,
    benchmark:
        f"{BENCHDIR}/{{sample}}_build_consensus_fastq.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_build_consensus_fastq_snakemake.log"
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_build_consensus \
            --clusters {input.clusters} \
            --reads {input.reads} \
            --alns-dir {input.alns} \
            --quals-json {input.quals} \
            --singletons {input.singletons} \
            --out-reads {output.reads} \
            --out-dupes {output.dupes} \
            > {log} 2>&1
        """
