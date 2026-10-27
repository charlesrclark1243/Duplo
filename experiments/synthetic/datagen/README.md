# Synthetic dataset generation

Builds the RAmpSim base parent library that both benchmarks consume, with provenance ground
truth. A one-time, heavy step -- if you already have the datasets, point `DATASET` / `BASE` /
`U8` at them and skip this directory entirely.

    conda activate duplo-bench              # environment.yaml: minimap2, samtools, pbsim3, biopython, numpy
    cp /secure/path/SHIC30_probes.fasta datagen/inputs/   # proprietary, never in git
    bash datagen/fetch_inputs.sh            # once: the two large inputs -> datagen/inputs/, md5-verified
    bash datagen/run_pipeline.sh            # -> $BASE (Synth_rampsim_v2)  [CHECK_ONLY=1 to just verify]
    make -C datagen                         # builds datagen/parent_ani (C++/OpenMP, vendored edlib)
    datagen/parent_ani -f $BASE/founders.fa -t $BASE/founders.tsv -p 20 \
        -o founder_ani -M $DATA_DIR/founder_ani_matrix.tsv   # all-pairs parent ANI (+ .ids)
    python3 datagen/build_u8_matrix.py      # -> $U8 (dense uint8 matrix, ~10 GB)

`parent_ani` scores each pair as `1 - editDistance / max(len)` from edlib's NW distance mode
(no CIGAR traceback), which counts indels and length differences. It reproduces the archived
`founder_ani_matrix.tsv` byte for byte.

## Inputs (`inputs/`, all checked against `inputs/MANIFEST.md5`)

| file | size | in git | source |
|---|---|---|---|
| `SHIC30_probes.fasta` | 2.6 MB | **no, proprietary** | SHIC30 capture baits, 19,136 x 120 bp; not distributed, supply your own copy (gitignored) |
| `strain_db.tsv` | 1.9 MB | yes | accession -> virus/strain table (TELSVirus `resources/test/`) |
| `allvirusgenomes_poly-a_removed_hand_edit.fasta` | 160 MB | no (fetched) | TELSVirus hand-edited viral panel (git-lfs there) |
| `GCF_000003025.6_Sscrofa11.1_genomic.fna.gz` | 781 MB | no (fetched) | *Sus scrofa* Sscrofa11.1, NCBI RefSeq GCF_000003025.6, byte-identical to NCBI's download |

`run_pipeline.sh` refuses to run on an input whose md5 differs from the manifest (override with
`SKIP_INPUT_CHECK=1` when generating a *different* dataset on purpose). Every run writes
`$OUT_BASE/PROVENANCE.txt`: tool versions, the RAmpSim commit, input checksums and all
simulation parameters. The development library (`Synth_rampsim_v2`) predates that file; the
archive carries a `PROVENANCE_RECONSTRUCTED.txt` for it instead.

**Reproducibility caveat.** Every Python stage and pbsim take `--seed 42`, but RAmpSim seeds
its RNG from the OS (`rand::rng()`, no seed option), so fragment sampling differs on every run
even at the pinned commit. The archived libraries are therefore *the* datasets
([10.5281/zenodo.23447513](https://doi.org/10.5281/zenodo.23447513): the development library
and the three held-out libraries, with the probe columns of the truth tables blanked because
the probe panel is proprietary); a re-run yields a statistically equivalent library, not the
same bytes. Regenerating also invalidates
the parent-ANI matrix and every gradient cell derived from it.

Not in this directory: RAmpSim itself (Rust; `run_pipeline.sh` clones
https://github.com/az002/RAmpSim at the pinned commit and builds it -- needs `cargo`), and the
pbsim3 error model, which ships with the `pbsim3` conda package.

---

A provenance-preserving implementation of `dedup_benchmark_pipeline.md`.

The original v1 pipeline (in TELSVirus-D2C, now removed) deliberately produced **no ground truth** —
it defined duplicates operationally (downstream coordinate + similarity). This
version implements the markdown's design instead: it stamps a **stable founder id**
onto every RAmpSim fragment and carries it unchanged through every stage, so each
read is traceable to the exact original molecule it came from. That lets you score a
dedup tool against *provenance* truth and *measure* the coincidental-collision floor,
not just acknowledge it.

Nothing in the existing pipeline is modified. The Galton-Watson PCR simulator
(`pcr_simulator.py`) and the abundance generator
(`make_abundances.py`) are reused **unchanged**, by path.

## Pipeline

```
viral refs + 120bp probes
   │  minimap2 -> RAmpSim (../rampsim assets, reused)
   ▼
fragments.fa
   │  assign_founders.py            (NEW, stage 2)  -> stamp >F{i}
   ▼
founders.fa + founders.tsv
   │  pcr_simulator.py              (EXISTING, unchanged) fed founders.fa
   ▼
pcr_reads.fa   headers: >F{i}_read{k}      (founder id is the prefix)
   │  pbsim3 --strategy templ --method errhmm   (one read per template; MAF keeps template name)
   ▼
acc{090,095,099}/dedup.fq.gz + dedup.maf.gz
   │  check_accuracy.py            (NEW) realized-accuracy gate; warns if reads miss target
   │  build_truth.py               (NEW, stage 5)  parse MAF + join founders.tsv
   ▼
truth.tsv (+ pcr.tsv)
   │  make_obs_family.py           (NEW, optional) observational label + floor
   ▼
truth.with_obs.tsv
```

### Why this preserves the CORE INVARIANT without touching the PCR sim

The existing `pcr_simulator.py` names every output read `>{first_token}_read{k}`.
Feeding it founders whose headers are bare `>F{i}` makes every read `>F{i}_read{k}`,
so the founder id is the header **prefix**. pbsim3 (`--strategy templ`) records the
template's name in the MAF, so `build_truth.py` recovers `read -> template -> founder`
by stripping `_read{k}`. The founder id therefore survives every tool boundary,
which is exactly what the markdown requires.

## Stated deviation from the spec

The markdown specifies copy ids `F{i}.C{k}` and a `pcr.tsv` *emitted by* the PCR
simulator. Because the PCR simulator must not be changed, the copy id is its native
`F{i}_read{k}` and `pcr.tsv` is **derived** in `build_truth.py`. Provenance is
identical; only the copy-id spelling and who-writes-pcr.tsv differ. The PCR model
itself (Galton-Watson with heritable, genealogically-correlated mutations) is richer
than the markdown's "draw n copies" sketch — that is intentional and left as-is.

## Run

```bash
conda activate duplo-bench
bash fetch_inputs.sh        # once
bash run_pipeline.sh
```

Outputs land in `$OUT_BASE` (default: `<workspace>/data/Synth_rampsim_v2`, where
`<workspace>` is the directory containing the Duplo repo)
(separate from the original pipeline's `Synth_rampsim`). Edit the `OUT_BASE`, `SEED`,
`FLEN`, `NFRAG`, and `NREADS` variables at the top of `run_pipeline.sh` to taste.

> §6 reminder: `FLEN` is set to 700, well below viral genome sizes, to keep the
> unresolvable coordinate-collision floor low. Treat `flen / genome_size` as a knob.

## Ground-truth files (per accuracy dir)

| file                 | key       | columns                                                                                  |
|----------------------|-----------|------------------------------------------------------------------------------------------|
| `founders.tsv`       | founder_id| founder_id, ftype, probe, seq_id, probe_start, frag_start, frag_end                       |
| `truth.tsv`          | read_id   | read_id, founder_id, copy_id, dup_family, ftype, seq_id, probe, probe_start, frag_start, frag_end |
| `pcr.tsv`            | copy_id   | founder_id, copy_id, reads_for_founder                                                    |
| `truth.with_obs.tsv` | read_id   | (truth.tsv columns) + obs_family                                                         |

- **`dup_family == founder_id`** is the provenance label: reads sharing it are true
  molecular duplicates the tool should collapse to one.
- **`obs_family`** is the observational label. An `obs_family` spanning multiple
  `founder_id`s is a coincidental co-location — the irreducible false-merge floor for
  a UMI-free tool. `make_obs_family.py` prints that floor as a fraction of reads.

## Scoring the tool

```bash
minimap2 -ax map-ont refs_combined.fa acc095/dedup.fq.gz | samtools sort -o acc095/reads.bam
# then compare the tool's duplicate calls (from reads.bam) against acc095/truth.tsv
```

Decide and document which truth you score against (provenance vs observational) and
report the collision floor either way — see `dedup_benchmark_pipeline.md` §2 and §6.

## Files

- `assign_founders.py` — stamp `>F{i}`, emit `founders.tsv` (stage 2).
- `build_truth.py` — parse pbsim MAF, join founders, emit `truth.tsv` + `pcr.tsv` (stage 5).
- `make_obs_family.py` — optional observational label + collision-floor metric.
- `check_accuracy.py` — post-pbsim gate; measures realized read accuracy from the MAF and
  warns (red, non-fatal) if the median is more than `ACC_TOL` below the requested target.
- `make_abundances.py` — virus-level log-skewed abundances + host background (reused unchanged).
- `pcr_simulator.py` — Galton-Watson PCR amplifier with heritable errors (reused unchanged).
- `run_pipeline.sh` — orchestrator: RAmpSim → founders → PCR → pbsim3 → truth, per accuracy.
- `fetch_inputs.sh` — fetches the two large inputs into `inputs/` and verifies the manifest.
- `parent_ani.cpp` + `Makefile` — all-pairs parent ANI matrix for the gradient (`parent_ani -M`).
- `build_u8_matrix.py` — packs that matrix into the uint8 `.npy` `sample_chain.py` loads.

## Read-accuracy caveat (why pbsim uses errhmm)

pbsim's `--method qshmm` ignored `--accuracy-mean` at the high end (it caps near the
quality model's intrinsic accuracy), so a "0.99" request silently produced ~0.95 reads.
This pipeline uses `--method errhmm` (ERRHMM-ONT-HQ), which honors the target across the
achievable range — but that model still tops out at **~0.96 mean / ~0.977 median**, so a
target of **0.99 is physically unreachable**. `check_accuracy.py` records the realized
accuracy to `acc*/realized_accuracy.tsv` and prints a red warning when reads miss target;
the run still completes (warn, don't abort). If you need a clean high tier, set the top of
the sweep to ~0.97 rather than 0.99, or report results against the *measured* accuracy.
