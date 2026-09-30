# Partitioner ablations

Duplo partitions two graphs, and uses a different method for each:

| stage | graph | pipeline partitioner |
|---|---|---|
| similarity clustering | reads, edges = indel-aware ANI >= 1 - `seq_edit_frac` | single-linkage connected components |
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
bash experiments/ablations/run_ablations.sh --dataset /path/to/library --profile hpc
```

`--dataset` is a library with `acc0{90,95,99}/{dedup.fq.gz,truth.tsv}`, i.e. one produced by
`experiments/synthetic/datagen/run_pipeline.sh`. Other flags: `--outdir` (default
`results/ablations`), `--variants`, `--accs`, `--setting` (default `moderate`, from
`experiments/synthetic/settings.tsv`), `--force`. That is 3 variants x 3 accuracies = 9 Duplo
runs to `clusters.json`; consensus is skipped because it does not affect scoring.

The baseline is run here as well, so every variant comes from the same commit and library. It
should reproduce the moderate Duplo row of `run_full_1m.sh` on the same library exactly.

## Outputs

In `--outdir`:

- `ABLATIONS.tsv`: pair- and read-level P/R/F1 per accuracy x scope x variant, computed with the
  scoring functions of `experiments/synthetic/score_full_1m.py`, plus cluster count and max/mean
  cluster size.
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
(verified against the frozen commit `e460b3b`, with and without forced bin splitting). Each
per-bin log names the partitioner it used (`Partition: ...`), so a run can be audited.

# Reference-degradation ablation

The synthetic benchmark aligns reads to the exact sequences they were simulated from, the best
case for coordinate-based deduplicators. This ablation reruns Picard, samtools markdup and
FastDup with the reads' source genomes, and then their close relatives, removed from the viral
panel, so reads must align to a related strain as they would in a real sample. Duplo is not
rerun: it uses no reference, so its main-benchmark results apply at every tier.

| tier | removed from the viral panel |
|---|---|
| `full` | nothing (reproduces the main viral+host condition) |
| `exact` | every source genome and exact copies of it (identity >= 0.9999) |
| `id99` / `id97` / `id95` | every accession >= 99% / 97% / 95% identical to a source |

Identity is matching bases over the longer sequence, from a minimap2 genome-to-genome alignment
(`-x asm20`). Sources are all viral-panel accessions named in the library's truth table. The host
genome is complete in every tier, since a host reference is normally available.

```bash
bash experiments/ablations/run_degraded_reference.sh --dataset /path/to/library --threads 32
```

Needs `minimap2`, `samtools`, `picard`, `fastdup` and `pysam` (the `duplo-bench` env). Each tier
builds a viral+host minimap2 index (~12-16 GB RAM, ~8 GB on disk), aligns and marks all three
accuracies, scores, then deletes its reference, index and BAMs (`--keep` to retain them).

Outputs, in `results/degraded_reference/<library>/`:

- `DEGRADED.tsv`: per tier x accuracy x scope x marker, pair- and read-level P/R/F1 (the same
  scoring as `score_full_1m.py`), plus the fraction of the scope's reads whose primary alignment
  is on the viral panel, on the host, or absent.
- `PANELS.tsv`: per tier, accessions removed and kept, and how close the best REMAINING reference
  is to each source genome (5th percentile, median, 95th percentile; and how many sources have no
  relative left at all). Report this alongside the scores: it says what each tier means.
- `DEGRADED.txt`: the combined table, one row per block (Picard shown; the three markers share
  the pair-level partition).
