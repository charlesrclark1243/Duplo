# Synthetic dataset experiments

Two benchmarks comparing **Duplo** against **Picard MarkDuplicates**, **samtools markdup**, and
**TELSVirus-BLAT**, on RAmpSim synthetic reads where the ground-truth duplicate families are
known exactly.

| | entry point | what it answers |
|---|---|---|
| **Full 1M** | `run_full_1m.sh` | how the four tools compare on a realistic full sample, at 3 read-accuracy levels |
| **Gradient** | `run_gradient.sh` | how each tool degrades as the source molecules become more similar to each other |

Both score **precision / recall / F1 at two levels**:

- **pair-level** — Rand-style over co-clustered read pairs. Asks "of the read pairs you called
  duplicates, how many really share a parent?"
- **read-level** — family-capped: a true family of size *k* can contribute at most *k−1*
  duplicates, so a tool cannot win by over-marking within a family.

Ground truth is `truth.tsv`'s `dup_family`: reads descended from the same parent molecule are
true PCR duplicates.

## Setup

```bash
conda env create -f experiments/synthetic/environment.yaml
conda activate duplo-bench
make -C cpp                       # Duplo's binaries
```

`duplo-bench` is a superset of `workflow/envs/duplo.yaml`: it adds the baselines (`picard`,
`samtools`, `minimap2`, `blat`) and the scoring/plotting stack (`pysam`, `pandas`,
`matplotlib`, pip `edlib`).

Both scripts clone TELSVirus into the workspace root on first run — that is where the TLS-BLAT
baseline lives (its `main` branch), and it also supplies the viral panel that Picard and
samtools align against. Override with `TELSVIRUS_REPO`. If the clone is unavailable each
script degrades gracefully: the affected tools are skipped and the rest still score.

> The viral panel is a git-lfs object. If Picard/samtools get skipped with a "missing viral
> reference" warning, run `git lfs pull` inside the TELSVirus clone.

## Full 1M

```bash
bash experiments/synthetic/run_full_1m.sh
```

Runs all four tools over the 1,000,000-read dataset at each of `acc090` / `acc095` / `acc099`,
sequentially so they never contend for memory. Scores are broken out by **scope**: `viral`
(reads from the viral database), `background` (host reads), and `overall`.

Outputs, in `results/full_1m/`:
- `SCORES.tsv` — machine-readable, one row per (accuracy, scope, method)
- `SCORES.txt` — the same table as printed to the console

Runtime is hours: Duplo ≈90 min per accuracy, and TLS-BLAT can run overnight on 1M reads.

Inputs, all overridable: `DATASET` (default `<workspace>/data/Synth_rampsim_v2`), `CORES`,
`OUTDIR`, `CONDA_ENV`.

## Gradient

```bash
bash experiments/synthetic/run_gradient.sh
```

Subsamples are carved from one base parent library by a **banded parent-chain walk**: starting
from a random parent, each step adds the *least-similar* parent whose ANI to the last `NBACK`
(=3) members falls in a band `[y, y+BAND]`, growing a 100-parent chain. Sweeping the band floor
`y` across mean ± 4σ of the parent-ANI distribution × 10 seeds gives the `ch_y{y}_s{seed}` grid;
each cell's mean pairwise ANI is the gradient's x-axis.

Constraining to the last 3 members rather than only the immediate predecessor is what keeps the
chain in a tight similarity neighbourhood. `NBACK=1` is a pure Markov chain that diverges much
further and collapses the metrics — it is **not** what the reported figures used.

Outputs, in `results/gradient/`:
- `gradient_scores<TAG>.tsv` — `label x y seed achieved sim_mean accuracy tool level P R F1`
- `gradient_figure_<setting><TAG>.{pdf,png}` — one-page overview: pair- and read-level 3×3 grids
  (rows = accuracy, columns = precision/recall/F1, one line per tool and reference condition,
  band = ±1 sd over seeds)
- `gradient_grid_<setting>_{read,pair}.{pdf,png}` — the manuscript figures, written by
  `run_markdup_hostref.sh` once the viral+host rows exist (`plot_gradient_grids.py --paper`):
  one grid per level, publication tool names, every method once, coordinate tools viral+host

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

Both benchmarks consume data that lives outside the repo, under `<workspace>/data/`:

- **Base parent library** → `$BASE` (default `Synth_rampsim_v2`): `datagen/run_pipeline.sh`
- **Pairwise parent-ANI matrix** → `$U8`: `datagen/parent_ani -M` (C++, `make -C datagen`)
  then `datagen/build_u8_matrix.py` (the dense matrix is ~10 GB)

See `datagen/README.md`. Everything generation needs is in `datagen/` or fetched by
`datagen/fetch_inputs.sh` (the two large reference files, md5-verified); `pbsim3` is in
`environment.yaml` and RAmpSim is cloned at a pinned commit. If you already have the datasets,
just point `DATASET` / `BASE` / `U8` at them.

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

## Scoring notes

- Picard/samtools **pair-level** clusters are coordinate position-groups reconstructed from the
  sorted BAM (soft-clip-adjusted 5′ position + strand); their **read-level** marked set is the
  flagged (`0x400`) read IDs.
- Duplo and BLAT clusters come from each pipeline's `{sample}_clusters.json`.
- **BLAT's output is not a partition** — a read appears in many per-read duplicate lists — so
  its clusters are collapsed to connected components before scoring. Without that, pair-level
  double-counts pairs and recall exceeds 1.
