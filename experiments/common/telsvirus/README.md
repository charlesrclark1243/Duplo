# Verbatim copies from TELSVirus

`sftclipper.py` and `find_viral_targets.py` are byte-identical copies of
`TELSVirus/workflow/scripts/`. Do not edit them here. If TELSVirus changes them,
re-copy rather than patch, so the two pipelines keep selecting the same targets.

They are driven by `experiments/haplotypes/select_targets.sh`, which reproduces the
TELSVirus Snakefile chain (viral_bed -> align_to_viruses_with_secondary ->
viruses_sam_to_bam -> mpileup -> find_viral_targets) outside Snakemake.

`add_viral_segments.py` is deliberately NOT copied: it only annotates the
human-readable log via Entrez and plays no part in choosing targets.
