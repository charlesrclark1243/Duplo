# Simulated dataset experiments

Two benchmarks comparing **Duplo** with the other deduplication methods of the paper on simulated
reads (RAmpSim DNA fragments, PBSIM3 reads), where the DNA fragment of every read is known.

| | entry point | what it answers | paper |
|---|---|---|---|
| **Full benchmark** | `run_full_1m.sh` | how the methods compare on a full simulated dataset (1M reads) at 90, 95 and 99% sequencing accuracy | main-text Figure 2; Additional file 2: Tables S1-S3 |
| **Similarity subsets** | `run_gradient.sh` | how each method behaves as the DNA fragments become more similar to each other | Additional file 1: Note S2, Figure S2 |

The methods: Picard MarkDuplicates, SAMtools markdup and FastDup (reference-based; reads aligned with
minimap2), and TELSVirus, pbmarkdup, FASTX Collapser, CD-HIT-DUP, seqkit rmdup, Clumpify, TrieDedup and
Fastq-dupaway (reference-free). Dedupe is run separately (`slurm/synthetic/dedupe_bench.sh`).

The scorers report precision, recall and F1 at the levels the paper uses:

- **pairwise classification** (`pair_level`): every pair of reads placed in one group is a predicted
  duplicate pair, correct if both reads came from the same DNA fragment.
- **duplicate classification** (`dup_class_level`): every read placed in a group of two or more is a
  predicted duplicate, correct if its DNA fragment produced two or more reads.

`score_full_1m.py` and `score_gradient.py` also write an older read-level metric (`read_level`:
reads marked as duplicates, with a true family of size *k* contributing at most *k−1*), which the paper
does not report.

Ground truth is `truth.tsv`'s `dup_family`: reads from the same DNA fragment are true PCR duplicates.

The paper's datasets are enrich-viral-1, -2 and -3, the held-out datasets of seeds 2026, 2027 and 2028;
`slurm/synthetic/` runs both benchmarks on them, and every Duplo and TELSVirus result in the paper
was rerun with `crop_len=0` (the `crop0_*` jobs). `slurm/README.md` gives the order. The datasets are
archived at Zenodo (DOI 10.5281/zenodo.25400109).

## Setup

```bash
conda env create -f experiments/synthetic/environment.yaml
conda activate duplo-bench
make -C cpp                       # Duplo's binaries
```

`duplo-bench` is a superset of `workflow/envs/duplo.yaml`: it adds the baselines (`picard`,
`samtools`, `minimap2`, `blat`) and the scoring/plotting stack (`pysam`, `pandas`,
`matplotlib`, pip `edlib`).

Both scripts clone TELSVirus into the workspace root on first run — that is where the TELSVirus
baseline (TLS-BLAT) lives (its `main` branch), and it also supplies the viral database that Picard and
samtools align against. Override with `TELSVIRUS_REPO`; the paper's runs used commit `e7a93dd` with
`blat_clusters_json.patch` and `telsvirus_crop0.patch` applied (see `slurm/README.md`). If the clone is unavailable each
script degrades gracefully: the affected tools are skipped and the rest still score.

> The viral database is a git-lfs object. If Picard/samtools get skipped with a "missing viral
> reference" warning, run `git lfs pull` inside the TELSVirus clone.

## Full benchmark

```bash
bash experiments/synthetic/run_full_1m.sh --profile hpc
DATASET=/path/to/Synth_heldout_s2026 bash experiments/synthetic/run_full_1m.sh --setting all
```

Runs every method over the 1,000,000-read dataset at each of `acc090` / `acc095` / `acc099`, one
method at a time so they never contend for memory. `--setting loose|moderate|strict|all` picks the
method parameters from `settings.tsv` (default `moderate`, the setting the paper reports). Scores are
broken out by **scope**: `viral` (reads from the viral database; the paper's results), `background`
(host reads), and `overall`.

Outputs, in `results/full_1m/<setting>/`:
- `SCORES.tsv` — machine-readable, one row per (accuracy, scope, method)
- `SCORES.txt` — the same table as printed to the console

Runtime is hours: Duplo ≈90 min per accuracy, and TELSVirus can run overnight on 1M reads.

Inputs, all overridable: `DATASET` (default `<workspace>/data/Synth_rampsim_v2`, the development
dataset; the paper's runs set it to each held-out dataset), `CORES`, `OUTDIR`, `CONDA_ENV`.

## Similarity subsets (`run_gradient.sh`)

```bash
bash experiments/synthetic/run_gradient.sh
```

Subsets of 100 DNA fragments are drawn from one base dataset by a **banded chain walk**
(Additional file 1: Note S2): starting from a random fragment, each step adds the *least-similar*
fragment whose pairwise identity to the last `NBACK` (=3) members falls in a band `[y, y+BAND]`.
Sweeping the band floor `y` from mean − 4σ to mean + 4σ of the fragment identity distribution in
half-σ steps × 10 seeds gives the `ch_y{y}_s{seed}` grid (no chain completes below mean − 2.5σ);
`slurm/synthetic/gradient_ext.sh` appends the six floors up to mean + 7σ, giving the paper's 196
subsets over 20 floors. Each subset's mean pairwise fragment identity is the x-axis. ("Parent" in the
code and outputs means a DNA fragment, and "ANI" this pairwise identity.)

Constraining to the last 3 members rather than only the immediate predecessor is what keeps the
chain in a tight similarity neighborhood. `NBACK=1` is a pure Markov chain that diverges much
further and collapses the metrics — it is **not** what the reported figures used.

Outputs, in `results/gradient/`:
- `gradient_scores<TAG>.tsv` — `label x y seed achieved sim_mean accuracy tool level P R F1`
- `gradient_figure_<setting><TAG>.{pdf,png}` — one-page overview: pair- and read-level 3×3 grids
  (rows = accuracy, columns = precision/recall/F1, one line per tool and reference condition,
  band = ±1 sd over seeds)
- `gradient_grid_<setting>_{read,pair}.{pdf,png}` — per-level grids, written by
  `run_markdup_hostref.sh` once the viral+host rows exist (`plot_gradient_grids.py --paper`).
  Figure S2 itself is drawn by `plot_compound_gradient_consensus.py` from the duplicate
  classification rescoring (`slurm/synthetic/dupclass_gradient.sh`)

Useful knobs:

| var | default | meaning |
|---|---|---|
| `TAG` | `""` | suffixes every output, so a new configuration never lands on a previous run's results |
| `FORCE` | `0` | `1` allows overwriting existing outputs (otherwise the script refuses) |
| `TOOLS` | `markdup,Duplo,BLAT` | Picard/samtools/BLAT don't depend on any Duplo parameter, so `TOOLS=Duplo` reuses their outputs from disk instead of recomputing for hours |
| `REUSE_CELLS` | `1` | cells are seed-deterministic; regenerate configs only |
| `FRESH_DUPLO` | `1` | delete Duplo outputs first — Snakemake tracks neither the config nor the C++ binaries as rule inputs, so a stale `clusters.json` otherwise looks up to date |
| `SEEDS` `BAND` `NBACK` `K` | `0-9` `0.1` `3` `100` | chain-walk parameters |

## Prerequisites (one-time, large — not run by either script)

Both benchmarks consume data that lives outside the repo, under `<workspace>/data/` (the paper's
datasets can be downloaded from Zenodo instead):

- **Base dataset** → `$BASE` (default `Synth_rampsim_v2`, the development dataset;
  `slurm/synthetic/gradient.sh` sets enrich-viral-1): `datagen/run_pipeline.sh`
- **Pairwise fragment identity matrix** → `$U8`: `datagen/parent_ani -M` (C++, `make -C datagen`)
  then `datagen/build_u8_matrix.py` (the dense matrix is ~10 GB)

See `datagen/README.md`. Everything generation needs is in `datagen/` or fetched by
`datagen/fetch_inputs.sh` (the two large reference files, md5-verified); `pbsim3` is in
`environment.yaml` and RAmpSim is cloned at a pinned commit. If you already have the datasets,
just point `DATASET` / `BASE` / `U8` at them; `slurm/synthetic/ani.sh` builds the matrix for a held-out dataset.

## Files

| file | role |
|---|---|
| `run_full_1m.sh`, `run_gradient.sh` | the two entry points |
| `markdup.sh` | Picard + samtools for one sample (align → mark → extract flagged read IDs) |
| `sample_chain.py` | chain-walk parent selection → cells + per-cell configs + `RUNLIST.tsv` |
| `sweep_grid.py` | read/truth extraction and config/RUNLIST generation |
| `parent_select.py` | parent-selection library (indel-aware ANI, extraction) |
| `run_batches.py` | executes `RUNLIST.tsv`, with concurrency and resume |
| `score_full_1m.py`, `score_gradient.py` | the two scorers |
| `plot_gradient_grids.py` | renders the pair- and read-level 3×3 grids |
| `score_dup_class.py` | duplicate and pairwise classification of the full benchmark, complete and reduced viral database |
| `build_main_benchmark_table.py`, `plot_main_benchmark.py` | main-text Figure 2 (`plot_main_benchmark.py --dot`) |
| `plot_compound_gradient_consensus.py`, `plot_gradient_simple.py` | Additional file 1: Figure S2 and main-text Figure 4 (the consensus row; data from `experiments/consensus_accuracy/`) |
| `merge_gradient_ext.py`, `gradient_nn_identity.py` | the six added floors merged in; nearest-relative identity in each subset (Note S2) |
| `settings.tsv`, `settings.sh`, `settings.py` | the loose, moderate and strict parameters of every method |
| `baselines/adapters.py` | turns each reference-free method's output into groups (`clusters.json`) |
| `run_markdup_hostref.sh` | the reference-based methods on the complete reference (viral database + host) |
| `mix_strands.py` | enrich-viral-4 to 6: half of the reads reverse-complemented (Table S10) |
| `oracle_coord.py`, `picard_flow_ends.py`, `both_ends_coord.py` | grouping by true positions, MarkDuplicates in flow mode, both read ends (Note S4) |
| `sequence_ceiling.py`, `diagnose_false_pairs.py` | sequence-only separability and the origin of false pairs (Note S6) |
| `rare_parent_survival.py`, `seq_level_survival.py`, `split_families.py`, `tied_majority.py` | fragment survival and split families (Note S6, Supplementary Methods) |
| `identical_reads.py` | reads with an identical twin (Note S10) |
| `duplicate_pair_distance.py` | edit-distance fraction between copies of one DNA fragment (Notes S8, S9) |
| `score_ablations_dupclass.py` | scores the ablation and sensitivity runs of the `ablations` branch |
| `blat_clusters_json.patch`, `telsvirus_crop0.patch` | the two patches applied to TELSVirus |

## Scoring notes

- Picard/samtools **pair-level** groups are position groups reconstructed from the
  sorted BAM (soft-clip-adjusted 5′ position + strand); their **read-level** marked set is the
  flagged (`0x400`) read IDs.
- Duplo and TELSVirus (BLAT) groups come from each pipeline's `{sample}_clusters.json`.
- **BLAT's output is not a partition** — a read appears in many per-read duplicate lists — so
  its clusters are collapsed to connected components before scoring. Without that, pair-level
  double-counts pairs and recall exceeds 1.
