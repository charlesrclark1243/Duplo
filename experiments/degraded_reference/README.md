# Reference degradation

The simulated benchmark aligns reads to the exact sequences they were simulated from, the best
case for the reference-based methods. This reruns Picard MarkDuplicates, SAMtools markdup and
FastDup with the reads' source genomes, and then their close relatives, removed from the viral
database, so reads must align to a related strain as they would in a real sample. Duplo is not
rerun: it uses no reference, so its main-benchmark results apply at every tier.

| tier | removed from the viral database |
|---|---|
| `full` | nothing (the complete viral database) |
| `exact` | every source genome and exact copies of it (identity >= 0.9999): the paper's reduced viral database |
| `id99` / `id97` / `id95` | every accession >= 99% / 97% / 95% identical to a source |

Identity is matching bases over the longer sequence, from a minimap2 genome-to-genome alignment
(`-x asm20`). Sources are all viral-database accessions named in the dataset's truth table. The host
genome is complete in every tier, since a host reference is normally available.

```bash
bash experiments/degraded_reference/run_degraded_reference.sh --dataset /path/to/dataset --threads 32
```

Needs `minimap2`, `samtools`, `picard`, `fastdup` and `pysam` (the `duplo-bench` env). Each tier
builds a viral+host minimap2 index (~12-16 GB RAM, ~8 GB on disk), aligns and marks all three
accuracies, scores, then deletes its reference, index and BAMs (`--keep` to retain them).

Outputs, in `results/degraded_reference/<dataset>/`:

- `DEGRADED.tsv`: per tier x accuracy x scope x marker, pair- and read-level P/R/F1 (the same
  scoring as `score_full_1m.py`), plus the fraction of the scope's reads whose primary alignment
  is on the viral database, on the host, or absent.
- `PANELS.tsv`: per tier, accessions removed and kept, and how close the best REMAINING reference
  is to each source genome (5th percentile, median, 95th percentile; and how many sources have no
  relative left at all). Report this alongside the scores: it says what each tier means.
- `DEGRADED.txt`: the combined table, one row per block (Picard shown; the three markers share
  the pair-level partition).

Additional file 1: Supplementary Methods (Reference degradation), main-text Figure 2 and Supplementary Tables S1-S3. The SLURM job is `slurm/synthetic/degraded_reference.sh`.
