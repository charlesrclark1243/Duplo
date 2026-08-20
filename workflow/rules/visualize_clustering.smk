# visualize_clustering.smk - Visualization rules for clustering metrics
#
# Only included when run_visualization is true (see Snakefile), which is also what keeps the
# per-bin intermediate CSVs these rules read (similarity_cluster_all drops --cleanup-intermediates).
#
# Only the Jaccard histogram survives from the original three: the ANI histogram needs an `ani`
# column that similarity clustering no longer writes (Jaccard is the edge score), and the
# alignment-coverage histogram needs a `coverage` column that no code path ever wrote.


rule visualize_jaccard:
    """Generate Jaccard similarity histogram from per-bin pairwise.csv files."""
    input:
        cluster_done=f"{OUTDIR}/{{sample}}_bin_cluster_done.flag",
    output:
        plot=f"{OUTDIR}/{{sample}}_jaccard_histogram.png",
        log=f"{OUTDIR}/{{sample}}_jaccard_stats.log",
    params:
        intermediate_dir=f"{OUTDIR}/{{sample}}_bin_intermediate",
    conda:
        "../envs/duplo.yaml"
    benchmark:
        f"{BENCHDIR}/{{sample}}_visualize_jaccard.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_visualize_jaccard_snakemake.log"
    shell:
        """
        python workflow/scripts/visualize_jaccard.py \
            --indir {params.intermediate_dir} \
            --outfile {output.plot} \
            --logfile {output.log} \
            > {log} 2>&1
        """


MAX_MSAS = config.get("max_msas", 10)


rule extract_msa_clusters:
    """Extract the N smallest non-singleton clusters as individual FASTA files."""
    input:
        clusters=f"{OUTDIR}/{{sample}}_clusters.json",
        reads=f"{OUTDIR}/{{sample}}_trimmed.fastq.gz",
    output:
        done=touch(f"{OUTDIR}/{{sample}}_msa_clusters.done"),
    params:
        outdir=f"{OUTDIR}/{{sample}}_msa_clusters",
        max_msas=MAX_MSAS,
    conda:
        "../envs/duplo.yaml"
    benchmark:
        f"{BENCHDIR}/{{sample}}_extract_msa_clusters.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_extract_msa_clusters_snakemake.log"
    shell:
        """
        python workflow/scripts/extract_cluster_fastas.py \
            --clusters {input.clusters} \
            --reads {input.reads} \
            --outdir {params.outdir} \
            --max-msas {params.max_msas} \
            > {log} 2>&1
        """


rule visualize_msa:
    """Generate MSA visualizations using Stage 8 MAFFT alignments + C++ consensus outputs."""
    input:
        msa_cluster_done=f"{OUTDIR}/{{sample}}_msa_clusters.done",
        consensus_msa_done=f"{OUTDIR}/{{sample}}_consensus_msa.done",
        alns=f"{OUTDIR}/{{sample}}_consensus_alns",
        clusters=f"{OUTDIR}/{{sample}}_clusters.json",
        cons_reads=f"{OUTDIR}/{{sample}}_dedup.fastq.gz",
        jaccard_plot=f"{OUTDIR}/{{sample}}_jaccard_histogram.png",
    output:
        done=touch(f"{OUTDIR}/{{sample}}_msa_visualization.done"),
        log=f"{OUTDIR}/{{sample}}_msa_visualization_stats.log",
    params:
        selected_fastas_dir=f"{OUTDIR}/{{sample}}_msa_clusters",
        outdir=f"{OUTDIR}/{{sample}}_msa_visualizations",
    threads: 4
    conda:
        "../envs/duplo.yaml"
    benchmark:
        f"{BENCHDIR}/{{sample}}_visualize_msa.benchmark"
    log:
        f"{LOGDIR}/{{sample}}_visualize_msa_snakemake.log"
    shell:
        """
        python workflow/scripts/visualize_msa.py \
            --indir {input.alns} \
            --selected-fastas {params.selected_fastas_dir} \
            --clusters {input.clusters} \
            --cons-fastq {input.cons_reads} \
            --aln-format fasta \
            --outdir {params.outdir} \
            --logfile {output.log} \
            --threads {threads} \
            > {log} 2>&1
        """


rule clustering_cleanup:
    """Sentinel rule: all visualization outputs are ready."""
    input:
        jaccard_plot=f"{OUTDIR}/{{sample}}_jaccard_histogram.png",
        jaccard_log=f"{OUTDIR}/{{sample}}_jaccard_stats.log",
        msa_done=f"{OUTDIR}/{{sample}}_msa_visualization.done",
    output:
        done=touch(f"{OUTDIR}/{{sample}}_clustering_cleanup.done"),
