# Ablation jobs (this branch only)

These jobs need this branch's modified Duplo: `--partition` to force a partitioner, `--both-orientations`
to compare reads in both orientations, and the `k_reps` option. At the defaults, the modified Duplo gives
output identical to the main branch's. Submit them from this branch's checkout, after building its
binaries (`make -C cpp`). Everything in `slurm/README.md` applies (settings, logs, requirements).

| Order | Script | Produces |
|---|---|---|
| 1 | `partition.sh <seed>` (2026, 2027, 2028) | partitioning ablations (Supplementary Note S7, Table S10); the baseline reproduces the main benchmark |
| 2 | `sensitivity.sh <delta\|delta_low\|endpoint\|bins_reps>` | one parameter at a time on library 1 (Note S8, Table S26) |
| 2 | `orientation.sh` | comparing reads in both orientations; needs the main branch's `slurm/synthetic/mixed_strands.sh` results (`MAIN_REPO`, default `../Duplo`) |

`sensitivity.sh` (except `bins_reps`, which runs its own baseline) and `orientation.sh` link the default
clusters of `partition.sh 2026` instead of rerunning them.
