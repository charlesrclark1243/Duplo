# Ablation jobs (this branch only)

These jobs need this branch's modified Duplo: `--partition` to force a partitioner, `--both-orientations`
to compare reads in both orientations, and the `k_reps` option. At the defaults, the modified Duplo gives
output identical to the main branch's. Submit them from this branch's checkout, after building its
binaries (`make -C cpp`). Everything in `slurm/README.md` applies (settings, logs, requirements).

| Order | Script | Produces |
|---|---|---|
| 1 | `partition.sh <seed>` (2026, 2027, 2028) | partitioning ablations (Supplementary Note S7); the baseline reproduces the main benchmark |
| 2 | `sensitivity.sh <delta\|delta_low\|endpoint\|bins_reps>` | one parameter at a time on enrich-viral-1 (Note S8; `bins_reps`, the bin size and the number of representatives, is not reported) |
| 2 | `orientation.sh` | comparing reads in both orientations (Note S4); needs the main branch's `slurm/synthetic/mixed_strands.sh` results (`MAIN_REPO`, default `../Duplo`) |
| 3 | `orientation_whole_read.sh` | as `orientation.sh`, with each read also oriented by whole-read edit distance before the endpoint filter (not reported in the paper) |

`sensitivity.sh` (except `bins_reps`, which runs its own baseline) and `orientation.sh` link the default
clusters of `partition.sh 2026` instead of rerunning them.

Every ablation result in the paper uses `crop_len=0`, like the rest of the simulated results. Run the jobs
with these variables (each script's header gives the same):

```bash
CROP_LEN=0 ABL_OUT_ROOT=results/ablations_crop0 sbatch slurm/ablations/partition.sh 2026   # also 2027, 2028
CROP_LEN=0 SENS_OUT_ROOT=results/sensitivity_crop0 ABL_BASELINE=results/ablations_crop0/s2026/duplo/baseline \
    sbatch slurm/ablations/sensitivity.sh delta                                             # also delta_low, endpoint
CROP_LEN=0 ORIENT_OUT_ROOT=results/sensitivity_crop0 MIX_SUB=crop0/ FWD_BASELINE=results/ablations_crop0/s2026/duplo/baseline \
    sbatch slurm/ablations/orientation.sh 2026
```

`orientation.sh` with `MIX_SUB=crop0/` needs the main branch's `slurm/synthetic/crop0_mixed_strands.sh` results.

The ablations are then scored for duplicate and pairwise classification on the main branch, with
`slurm/synthetic/rescore_ablations_dupclass.sh`, which reads this checkout's `results/` (`ABL_RESULTS`, default
`../Duplo-ablations/results`).
