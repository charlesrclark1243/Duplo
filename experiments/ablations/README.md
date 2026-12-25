# Partitioner ablations

Additional file 1: Note S7. Duplo partitions two graphs, and uses a different method for each:

| stage | graph | pipeline partitioner |
|---|---|---|
| similarity clustering | reads, edges = pairwise identity >= 1 - `seq_edit_frac` | single-linkage connected components |
| endpoint filter | 60 bp anchor records, edges = anchor identity >= `endpoint_ani_threshold` | Leiden-CPM, resolution 0.05 |

The ablations swap one partitioner at a time and change nothing else: same edges, same edge
floor, same size caps, same merge loop.

| variant | reads | anchors |
|---|---|---|
| `baseline` | connected components | Leiden-CPM |
| `seq_leiden` | Leiden-CPM, resolution 0.05 | Leiden-CPM |
| `anchor_cc` | connected components | connected components |

`seq_leiden` uses the endpoint filter's own resolution, fixed before any run. It is not tuned.

## Run

```bash
conda activate duplo-bench
make -C cpp                                  # the binary needs the --partition switch
bash experiments/ablations/run_ablations.sh --dataset /path/to/dataset --profile hpc
```

`--dataset` is a dataset with `acc0{90,95,99}/{dedup.fq.gz,truth.tsv}`, i.e. one produced by
`experiments/synthetic/datagen/run_pipeline.sh`. Other flags: `--outdir` (default
`results/ablations`), `--variants`, `--accs`, `--setting` (default `moderate`, from
`experiments/synthetic/settings.tsv`), `--force`. That is 3 variants x 3 accuracies = 9 Duplo
runs to `clusters.json`; consensus is skipped because it does not affect scoring.

The baseline is run here as well, so every variant comes from the same commit and dataset. It
should reproduce the moderate Duplo row of `run_full_1m.sh` on the same dataset exactly. The jobs
are in `slurm/ablations/`.

## Outputs

In `--outdir`:

- `ABLATIONS.tsv`: pair- and read-level P/R/F1 per accuracy x scope x variant, computed with the
  scoring functions of `experiments/synthetic/score_full_1m.py`, plus cluster count and max/mean
  cluster size. The duplicate classification and pairwise classification scores in the paper come
  from `slurm/synthetic/rescore_ablations_dupclass.sh` on the main branch, which rescores these
  clusters.
- `ABLATIONS.txt`: the same, printed with each ablation as a change from the baseline.
- `PROVENANCE.txt`: commit, binary checksum, dataset, setting.

## How the switch works

The overrides are ablation-only config keys, deliberately absent from `config/config.yaml`:

| key | default | effect |
|---|---|---|
| `seq_partition` | `cc` | `leiden` partitions the read graph with Leiden-CPM |
| `seq_leiden_resolution` | `0.05` | CPM resolution when `seq_partition: leiden` |
| `anchor_partition` | `leiden` | `cc` partitions the anchor graph with connected components |

They reach `duplo_similarity_cluster --partition`, in both the first per-bin pass and every merge
iteration. At the defaults no flag is passed, and output is byte-identical to the pipeline's
(verified against the frozen commit `750481e`, with and without forced bin splitting). Each
per-bin log names the partitioner it used (`Partition: ...`), so a run can be audited.

## Parameter sensitivity

`run_sensitivity.sh` reruns Duplo with one parameter changed at a time (Additional file 1: Note S8),
each run a set of Snakemake `--config` overrides:

```bash
bash experiments/ablations/run_sensitivity.sh --dataset /path/to/dataset --outdir DIR \
    --cores 10 --run d025 "seq_edit_frac=0.25" --run d035 "seq_edit_frac=0.35"
```

The runs of the paper are named in `slurm/ablations/sensitivity.sh`.

## Reference degradation

Moved to the main branch: `experiments/degraded_reference/` and `slurm/synthetic/degraded_reference.sh`.
It needs no change to Duplo, so it is not an ablation of this branch.
