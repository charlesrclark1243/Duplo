# Per-accuracy tuning of the tunable tools (development data only)

Written 2026-11-17, before any tuning run. Everything below is fixed in advance; nothing is chosen by
looking at the held-out datasets (seeds 2026-2028).

## Why

The paper's simulated comparison runs every tool at its default setting, and the same value at every
sequencing accuracy. A reviewer can fairly ask whether a tool's default suits reads of a given accuracy.
Tuning every tool that has a threshold, by the same procedure, on data that is not used for evaluation,
answers that. Results are reported alongside the defaults, not instead of them.

## Development data

- **Tuning set:** `Synth_rampsim_v2`, the seed-42 development library on which Duplo was developed, generated
  with the same generator, parameters, and PBSIM3 model as the held-out datasets (RAmpSim commit 34545e1;
  flen 700, lognorm_sd 0.4, nfrag 100,000, split 0.7; 10 PCR cycles at p = 0.9; nominal accuracies 90, 95,
  99%), master seed 42, which no held-out dataset uses. Its provenance was reconstructed
  (`paper/zenodo/Synth_rampsim_v2/PROVENANCE_RECONSTRUCTED.txt`). Copied from the author's workstation to
  `$DATA_DIR/Synth_rampsim_v2` before the first run; results go to `results/tuning/s42/`.
- **Validation:** no separate development set. The selected settings are checked only on the held-out
  datasets 1-3, which are never used to choose.
- RAmpSim's fragment sampling is not seedable, so the tuning set is defined by its copy (verified to be the
  original draw by its exact-duplicate counts: acc095 2,380 reads removed in 1,968 clusters, acc099 83,178 in
  47,199; the seed-42 regeneration on HiPerGator gives 2,267/1,879 and 83,441/47,255).

## Objective

- **B-cubed F1 on the viral (on-target) reads**, computed exactly as `score_full_1m.b3_level`, separately
  for each accuracy tier (90, 95, 99% nominal). The setting with the highest B-cubed F1 is selected per
  tool per tier.
- **Ties** (within 0.002 of the best): the value closest to the tool's default.
- **BBTools Clumpify** reports no groups, so it has no B-cubed score; it is tuned on readwise F1 on the viral
  reads, with the same tie rule.
- Readwise and pairwise metrics are recorded for every run but play no part in the choice.

## Tools and grids

All runs of Duplo and TELSVirus use `crop_len = 0` (the simulated reads carry no adapters), as in main-text
Figures 2-3. Grids bracket each tool's loose-strict range of `settings.tsv` and extend past it where the
range is narrow.

| Tool | Tuned | Grid | Fixed |
|---|---|---|---|
| Duplo | `seq_edit_frac` (delta) x `endpoint_ani_threshold` (phi_end), joint | delta {0.15, 0.175, 0.20, 0.25, 0.30}; phi_end {0.65, 0.70, 0.75, 0.80, 0.85} (25 runs per tier) | `length_tol` 0.05, `seq_jaccard_threshold` 0.10 (defaults) |
| TELSVirus (TLS-BLAT) | `similarity_threshold` | {0.80, 0.85, 0.90, 0.95} | everything else at its defaults |
| CD-HIT-DUP | `-e` (mismatches) | {0, 1, 2, 3, 4} | |
| Fastq-dupaway | `--compare-seq` | {tight, loose} (the only two modes) | |
| BBTools Clumpify | substitutions | {0, 1, 2, 3, 4, 6} | objective: readwise F1 |

Not tuned (no threshold to set; they run at their defaults as before): Picard MarkDuplicates, SAMtools
markdup, FastDup (grouping by alignment position), `pbmarkdup` (run at defaults throughout), FASTX
Collapser, `seqkit rmdup`, TrieDedup (exact matching).

## After selection

1. The selected value per tool per tier is written to `results/tuning/s42/SELECTED.tsv` with the full grid
   scores, and this file's commit hash is recorded in it. Nothing is reselected after that.
2. The selected settings are run once on the held-out datasets 1-3 and the source-read similarity gradient, with the same evaluation as the defaults (readwise,
   pairwise, B-cubed).
3. The paper reports the default results and the tuned results side by side; the tuning procedure and
   the selected values go in the Supplementary Methods.

## Scope

Simulated data only. The real-data analyses keep delta = 0.175 from the read-based tuning procedure.
