# =============================================================================
# ENDPOINT (END-ANCHOR) FILTER
#
# Its own pipeline stage, structured exactly like similarity clustering and running the SAME
# code: split_bins caps every unit, parallel_bin_cluster.sh clusters each bin, select_reps +
# collect_merge_input + merge_loop reconnect across bins, assemble expands back to read ids.
# The only difference between the two passes is what scores an edge --
#   similarity clustering: edlib identity over full reads, on dashing2 Jaccard candidates,
#                          single-linkage connected components
#   endpoint filter:       edlib identity over all pairs of anchor records, Leiden-CPM
#
#   emit_anchors            -> one anchor record per clustered read, PRE-GROUPED INTO ONE BIN
#                              PER CLUSTER (the length_cluster analogue)
#     -> anchor_split_bins                                   (cap oversized clusters only)
#     -> anchor_similarity_cluster_all                       (cluster + select reps)
#     -> anchor_collect_merge_input -> anchor_merge_loop     (overlap + union-find + converge)
#     -> anchor_assemble_communities                         (expand reps -> read ids)
#   apply_anchor_split: intersect the communities with the pre-split clusters
#
# This replaced an in-binary split that compared every pair inside a cluster (O(m^2), two edlib
# calls per pair) on the FINAL merged clusters -- unbounded by construction, since merge_loop
# deliberately fuses the capped bins back together. It was OOM-killed (exit 137) on real samples.
#
# The intersection only ever subdivides an existing cluster; it can never merge across clusters.
#
# Everything about HOW it runs is fixed, and deliberately so:
#   edges      edlib identity on the anchor record, thresholded at endpoint_ani_threshold, not
#              dashing2 Jaccard: a k-mer bag over both ends cannot express the both-ends rule.
#              The sketch prefilter is skipped entirely: its threshold would have to be 0 to
#              avoid dropping true pairs, at which point it rejects nothing and costs a
#              subprocess per bin.
#   partition  Leiden-CPM. single_linkage CHAINS on high-similarity data -- A~B~C merges a whole
#              bin into one community, which then intersects each cluster whole, i.e. no split.
#   record     one concatenated first+last anchor per read. Clustering the two ends separately
#              and intersecting over-fragments: each 30bp end carries only ~22 k-mers, so each
#              end's partition is noisy.
# =============================================================================

ANCHOR_DIR = f"{OUTDIR}/{{sample}}_anchor_work"

# Ablation only (2026-11-17): orient each clustered read by whole-read edit distance to its
# cluster's reference read before its anchors are cut, instead of by the anchors themselves.
ANCHOR_ORIENT_FLAG = (
    "--orient-whole-read"
    if str(config.get("anchor_orient_whole_read", "false")).lower() in ("1", "true", "yes") else ""
)

rule emit_anchors:
    """Endpoint filter, step 1 -- the analogue of length_cluster.

    Pre-groups the anchor records by the grouping anchors already have: cluster membership.
    Writes one FASTQ per cluster plus a bins JSON, exactly the contract length_cluster hands
    to split_bins. split_bins then caps only the clusters that are too big, so all-pairs work
    stays inside a cluster -- where the only usable comparisons are, since the split can only
    subdivide an existing cluster.
    """
    input:
        clusters=f"{OUTDIR}/{{sample}}_presplit_clusters.json",
        reads=f"{OUTDIR}/{{sample}}_trimmed.fastq.gz",
    output:
        bins_json=f"{ANCHOR_DIR}/anchor_bins.json",
        bins_dir=temp(directory(f"{ANCHOR_DIR}/anchor_bins_dir")),
        exempt=f"{ANCHOR_DIR}/anchor_exempt.txt",
    params:
        cpp_bin=CPP_BIN_DIR,
        valgrind=VALGRIND_CMD,
        anchor_len=ANCHOR_LEN,
        anchor_threshold=ENDPOINT_ANI_THRESHOLD,
        orient_flag=ANCHOR_ORIENT_FLAG,
    benchmark:
        f"{BENCHDIR}/{{sample}}_emit_anchors.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_emit_anchors.log",
    shell:
        """
        {params.valgrind} {params.cpp_bin}/duplo_assemble_final_clusters \
            --presplit {input.clusters} \
            --reads {input.reads} \
            --anchor-len {params.anchor_len} \
            --anchor-threshold {params.anchor_threshold} \
            --emit-bins-dir {output.bins_dir} \
            --emit-bins-json {output.bins_json} \
            --emit-exempt {output.exempt} {params.orient_flag} \
            > {log} 2>&1
        """


rule anchor_split_bins:
    """Cap oversized cluster bins at max_bin_size -- identical to the read chain.

    Bins at or under the cap are copied through untouched, so a cluster that fits is never
    scattered and never needs the merge loop to reassemble it. Only the few oversized
    clusters are split, and those are exactly what the merge loop reconnects.
    """
    input:
        bins_json=f"{ANCHOR_DIR}/anchor_bins.json",
        bins_dir=f"{ANCHOR_DIR}/anchor_bins_dir",
    output:
        split_json=f"{ANCHOR_DIR}/split_bins.json",
        split_dir=temp(directory(f"{ANCHOR_DIR}/split_bins_dir")),
    params:
        cpp_bin=CPP_BIN_DIR,
        max_bin_size=ENDPOINT_MAX_BIN_SIZE,
    benchmark:
        f"{BENCHDIR}/{{sample}}_anchor_split_bins.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_anchor_split_bins.log",
    shell:
        """
        {params.cpp_bin}/duplo_split_bins \
            --bins-json {input.bins_json} \
            --bins-dir {input.bins_dir} \
            --out-json {output.split_json} \
            --out-dir {output.split_dir} \
            --max-bin-size {params.max_bin_size}
        """


rule anchor_similarity_cluster_all:
    """Cluster anchors per capped sub-bin: all-pairs edlib identity, then Leiden-CPM.

    --no-sketch-prefilter, so dashing2 never runs here and edlib identity is the edge score,
    floored at endpoint_ani_threshold. The prefilter only pays for itself when it rejects
    candidates, and on 60bp anchor records it cannot: it would accept everything while still
    costing a subprocess and a dense matrix per bin.
    """
    input:
        split_json=f"{ANCHOR_DIR}/split_bins.json",
        split_dir=f"{ANCHOR_DIR}/split_bins_dir",
    output:
        flag=touch(f"{ANCHOR_DIR}/bin_cluster_done.flag"),
    params:
        clusters_dir=f"{ANCHOR_DIR}/bin_clusters",
        reps_dir=f"{ANCHOR_DIR}/bin_reps",
        intermediate_dir=f"{ANCHOR_DIR}/bin_intermediate",
        log_dir=f"{LOGDIR}/{{sample}}_anchor_bin_logs",
        cpp_bin=CPP_BIN_DIR,
        max_jobs=anchor_jobs,
        threads_per_job=THREADS_PER_JOB,
        ani_threshold=ENDPOINT_ANI_THRESHOLD,   # edlib edge floor
        leiden_resolution=ANCHOR_RESOLUTION,
        k_reps=K_REPS,
        partition_flag=ANCHOR_PARTITION_FLAG,
        cleanup_flag="--cleanup-intermediates",
    conda:
        "../envs/duplo.yaml"
    threads: CLUSTER_THREADS
    benchmark:
        f"{BENCHDIR}/{{sample}}_anchor_similarity_cluster_all.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_anchor_similarity_cluster_all.log",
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
            --ani-threshold {params.ani_threshold} \
            --leiden-resolution {params.leiden_resolution} \
            --k-reps {params.k_reps} \
            --no-sketch-prefilter \
            {params.partition_flag} \
            {params.cleanup_flag} \
            > {log} 2>&1
        """


rule anchor_collect_merge_input:
    """Pool per-sub-bin representatives and build the expansion map + overlapping merge bins."""
    input:
        split_json=f"{ANCHOR_DIR}/split_bins.json",
        flag=f"{ANCHOR_DIR}/bin_cluster_done.flag",
    output:
        manifest=f"{ANCHOR_DIR}/merge_manifest.json",
        merge_dir=directory(f"{ANCHOR_DIR}/merge_input"),
        split_json=f"{ANCHOR_DIR}/merge_iter0_split.json",
    params:
        cpp_bin=CPP_BIN_DIR,
        reps_dir=f"{ANCHOR_DIR}/bin_reps",
        clusters_dir=f"{ANCHOR_DIR}/bin_clusters",
        max_bin_size=ENDPOINT_MAX_BIN_SIZE,
        overlap_factor=OVERLAP_FACTOR,
        k_reps=K_REPS,
    benchmark:
        f"{BENCHDIR}/{{sample}}_anchor_collect_merge_input.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_anchor_collect_merge_input.log",
    shell:
        """
        {params.cpp_bin}/duplo_collect_merge_input \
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


rule anchor_merge_loop:
    """Iterate cluster -> select-reps -> reconcile-overlap -> converge, same as for reads."""
    input:
        manifest=f"{ANCHOR_DIR}/merge_manifest.json",
        iter0_split=f"{ANCHOR_DIR}/merge_iter0_split.json",
        merge_dir=f"{ANCHOR_DIR}/merge_input",
    output:
        status=f"{ANCHOR_DIR}/merge_done.txt",
    params:
        outdir=ANCHOR_DIR,
        cpp_bin=CPP_BIN_DIR,
        max_jobs=anchor_jobs,
        threads_per_job=THREADS_PER_JOB,
        max_iterations=ENDPOINT_MAX_ITERATIONS,
        convergence_tolerance=CONVERGENCE_TOLERANCE,
        max_bin_size=ENDPOINT_MAX_BIN_SIZE,
        overlap_factor=OVERLAP_FACTOR,
        k_reps=K_REPS,
        ani_threshold=ENDPOINT_ANI_THRESHOLD,
        leiden_resolution=ANCHOR_RESOLUTION,
        partition_flag=ANCHOR_PARTITION_FLAG,
        log_dir=f"{LOGDIR}/{{sample}}_anchor_merge_logs",
    conda:
        "../envs/duplo.yaml"
    threads: CLUSTER_THREADS
    benchmark:
        f"{BENCHDIR}/{{sample}}_anchor_merge_loop.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_anchor_merge_loop.log",
    shell:
        """
        bash workflow/scripts/merge_loop.sh \
            --manifest {input.manifest} \
            --iter0-split {input.iter0_split} \
            --merge-input-dir {input.merge_dir} \
            --outdir {params.outdir} \
            --sample anchor_cat \
            --cpp-bin {params.cpp_bin} \
            --max-jobs {params.max_jobs} \
            --threads-per-job {params.threads_per_job} \
            --max-iterations {params.max_iterations} \
            --convergence-tolerance {params.convergence_tolerance} \
            --max-bin-size {params.max_bin_size} \
            --overlap {params.overlap_factor} \
            --k-reps {params.k_reps} \
            --ani-threshold {params.ani_threshold} \
            --leiden-resolution {params.leiden_resolution} \
            --no-sketch-prefilter \
            {params.partition_flag} \
            --status-out {output.status} \
            --log-dir {params.log_dir} \
            > {log} 2>&1
        """


rule anchor_assemble_communities:
    """Expand merged anchor representatives back to read ids -> the anchor communities."""
    input:
        manifest=f"{ANCHOR_DIR}/merge_manifest.json",
        merge_done=f"{ANCHOR_DIR}/merge_done.txt",
    output:
        communities=f"{OUTDIR}/{{sample}}_anchor_communities.json",
    params:
        cpp_bin=CPP_BIN_DIR,
    benchmark:
        f"{BENCHDIR}/{{sample}}_anchor_assemble.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_anchor_assemble.log",
    shell:
        """
        {params.cpp_bin}/duplo_assemble_final_clusters \
            --manifest {input.manifest} \
            --out-clusters {output.communities} \
            > {log} 2>&1
        """


rule apply_anchor_split:
    """Intersect the anchor communities with the pre-split clusters -> final clusters."""
    input:
        presplit=f"{OUTDIR}/{{sample}}_presplit_clusters.json",
        communities=f"{OUTDIR}/{{sample}}_anchor_communities.json",
        exempt=f"{OUTDIR}/{{sample}}_anchor_work/anchor_exempt.txt",
    output:
        clusters=f"{OUTDIR}/{{sample}}_clusters.json",
    params:
        cpp_bin=CPP_BIN_DIR,
    conda:
        "../envs/duplo.yaml"
    benchmark:
        f"{BENCHDIR}/{{sample}}_apply_anchor_split.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_apply_anchor_split.log",
    shell:
        """
        {params.cpp_bin}/duplo_assemble_final_clusters \
            --apply-communities {input.communities} \
            --presplit {input.presplit} \
            --exempt {input.exempt} \
            --out-clusters {output.clusters} \
            > {log} 2>&1
        """
