# TELSVirus analysis by serum replicate

`titrations_replicate.sh apr03|apr07|apr15` derives its scoring commands from
`titrations.sh`, its read evidence from `read_metrics.sh`, and its quality
sensitivity from `quality_filter.sh`. It runs TELSVirus only. Each job validates
all 8/9 inputs before starting. Submit from the repository root.

Each replicate writes independent summaries under
`results/experiments/titrations/tls_bcfix_replicates/<apr>/`. Existing per-replicate
host/viral and target caches are shared through symlinks; each replicate must
have only one active scoring job. Uncapped outputs use disjoint replicate folders
under `uncapped_telsvirus_bcfix/`.

The existing combined TELSVirus scoring job runs after all three replicate jobs,
reusing caches and rebuilding the canonical plots and summaries. Then
`merge_replicate_analyses.sh` merges read metrics and quality-filter results and
builds the combined uncapped table. The merger backs up canonical tables,
replaces TELSVirus rows, and preserves other arms. Repeated merges do not duplicate
rows. No RVHaplo job or stratified subsample job is changed.
