# SLURM jobs for the paper's experiments

Each script here runs one step of an experiment in the paper, with the resources it was run with.
Submit every job from the repository root; each one reads `slurm/env.sh` for paths and environments.

```bash
cd /path/to/Duplo
sbatch -A <account> -p <partition> slurm/serum/duplo.sh apr03
```

Job logs go to `logs/<job name>_<job id>.{out,err}`.

## Settings

The job scripts set no account, partition, QOS or e-mail. Pass them to `sbatch`, or export
`SBATCH_ACCOUNT`, `SBATCH_PARTITION`, `SBATCH_QOS`, `SBATCH_MAIL_USER` and `SBATCH_MAIL_TYPE` once,
which `sbatch` reads as defaults.

Paths and environments come from `slurm/env.sh`. Export any of these before `sbatch` to override them.

| Variable | Default | Meaning |
|---|---|---|
| `DUPLO_REPO` | the directory `sbatch` was run from | this repository |
| `DATA_DIR` | `<repo>/../data` | synthetic libraries and derived datasets |
| `TELSVIRUS_REPO` | `<repo>/../TELSVirus` | TELSVirus checkout (see below) |
| `DUPLO_ENV` | `duplo` | conda environment from `workflow/envs/duplo.yaml` |
| `BENCH_ENV` | `duplo-bench` | conda environment from `experiments/synthetic/environment.yaml` |
| `NCBI_EMAIL` | (none) | required by TELSVirus jobs, which query NCBI |
| `MODULES` | `conda gcc/14` | environment modules loaded where a module system exists |

## External requirements

- **TELSVirus** at commit `e7a93dd`, with `experiments/synthetic/blat_clusters_json.patch` and `experiments/synthetic/telsvirus_crop0.patch` (crop 0 otherwise writes empty reads) applied
  (`git apply` in the TELSVirus checkout). The patch only writes out the duplicate lists TELSVirus
  already builds, for pair-level scoring. TELSVirus stores its FASTA and FASTQ files in git LFS:
  install `git-lfs` and run `git lfs pull` in the checkout. Without it, its barcode file is a pointer
  that TELSVirus reads as an empty FASTA without error, and no read is trimmed by barcode. The
  TELSVirus jobs here refuse to run in that case. Configs for its serum and oral runs are in
  `config/telsvirus/`.
- **Serum and oral reads** (BioProject PRJNA1087754), one subdirectory per sample, in `resources/apr03`,
  `resources/apr07`, `resources/apr15` and `resources/oral_samples` of both this repository and the
  TELSVirus checkout.
- **References** in `resources/`: `MN073106.1.fna`, `all_prrsv.genomes.fna`, `strain_db.tsv`,
  `allvirusgenomes_poly-a_removed_hand_edit.fasta`, and `hosts/Sus_Scrofa_ref_genome.fna.gz`
  (GCF_000003025.6, Sscrofa11.1).

## Serum dilution series (`serum/`)

Paper Sections 2.3 and 5.5, Supplementary Note S9. Replicates 1-3 are `apr03`, `apr07` and `apr15`.

| Order | Script | Produces |
|---|---|---|
| 1 | `duplo.sh <rep>` | Duplo, delta = 0.175: `results/titrations/<rep>/` |
| 1 | `telsvirus.sh <rep>` | TELSVirus through deduplication: `results/titrations/tls/rep<n>/` |
| 2 | `titrations.sh` | Picard MarkDuplicates, SAMtools markdup, `pbmarkdup`; target scoring of every arm (Figure 5, Table S19) |
| 3 | `titrations_uncapped.sh` | MN073106.1 depth without the 8,000-read cap (Table S11) |
| 3 | `titrations_sftclp05.sh` | target scoring at the soft-clip cutoff 0.5 (Note S9) |
| 3 | `quality_filter.sh` | target scoring with the base-quality filter off (Table S30) |
| 3 | `coverage_gain_check.sh` | where Duplo's genome fraction exceeds the input's (Note S9) |
| 3 | `picard_singleref.sh`, then `picard_start_saturation.sh` | Picard on MN073106.1 alone (Table S13) |
| 3 | `jackpot_ends.sh` | the replicate 2 bc09 PCR jackpot (Note S9) |
| 3 | `consensus_vs_members.sh` | each consensus against its own reads (Table S17) |
| 4 | `read_metrics.sh`, then `read_metrics_w20.sh` | per-read identity and distinct fragment ends (Tables S16, S18; Note S9). Needs the subsamples from `haplotypes/` |
| 4 | `evidence_delta_snv.sh` | edit fraction between copies of one molecule; reads at RVHaplo SNV sites |
| 3 | `jackpot_bin_cap.sh <M>` | the replicate 2 bc09 jackpot at bin caps 40,000, 80,000 and 160,000 (Discussion, Note S9) |
| 3 | `compare_preprocessing.sh` | Duplo's and TELSVirus's preprocessing on the same serum reads (Methods) |

Scripts with the same order number are independent of each other.

## Haplotype reconstruction (`haplotypes/`)

Paper Sections 2.5 and 5.8, Table 3. Run after the serum jobs.

| Order | Script | Produces |
|---|---|---|
| 1 | `make_subsamples.sh` | random subsamples of the input, Duplo's size (also used by `serum/read_metrics.sh`) |
| 2 | `make_tool_subsamples.sh` | each tool's output subsampled to Duplo's on-target and other read counts; needs `serum/read_metrics.sh` |
| 2 | `rvhaplo.sh <tool> <rep>` | RVHaplo on each tool's reads, four days per job (Table 3) |
| 3 | `rvhaplo_sizematched.sh <arm> all` | RVHaplo on the size-matched arms, two days per job |
| 4 | `rvhaplo_fixedref.sh <arm>` | RVHaplo on MN073106.1 alone, from each arm's host-removed reads; resubmit to resume |
| 4 | `rvhaplo_fixedref_full.sh <arm> <rep> [bcNN]` | RVHaplo on MN073106.1 from each tool's full output and from the reads before deduplication (`pre_dedup`, `picard`, `samtools`; Table S31, Figure S11); resubmit to resume |
| 5 | `haplotype_support.sh` | haplotype stability per arm and point, span/baseline/linkage support, summary (Table S31, Note S12) |

## Oral fluid samples (`oral/`)

Paper Sections 2.3 and 5.4, Table 2, Supplementary Table S27.

| Order | Script | Produces |
|---|---|---|
| 1 | `duplo.sh` | Duplo, delta = 0.175: `results/oral_samples/` |
| 1 | `telsvirus.sh` | TELSVirus through deduplication; resubmit to resume |
| 2 | `rel_abundances.sh` | every arm's alignments, per-target statistics and abundance profiles by TELSVirus database name (input of `species.sh`) |
| 3 | `detection_support.sh` | detections under stricter criteria, viruses as TELSVirus database names |
| 3 | `species.sh` | viruses counted as NCBI species, as the paper reports them: the accession-to-species map (`ncbi_species_map.py`), abundance profiles and Table 2 rows (`results/experiments/oral/species/oral_detection_vs_removal_table.tsv`), and Table S27 (`species/detection_support/`) |

## Reads only Duplo deduplicates (`common/`, Table 3)

On the oral samples: the Duplo clusters none of whose reads aligns to the viral panel, so the
coordinate-based tools cannot group them, searched by consensus against the panel and against NCBI
core_nt. `BLASTDB` (default `/data/reference/blast/202604`, HiPerGator's April 2026 core_nt with its
taxdump) and `BLAST_MODULE` (default `ncbi_blast/2.17.0`; empty when `blastn` is on `PATH`) can be set.

| Order | Script | Produces |
|---|---|---|
| 1 | `duplo_only_prepare.sh` | Duplo-only reads per sample; consensus query chunks of the panel-unaligned clusters |
| 2 | `duplo_only_panel_blast.sh` | dc-megablast against the panel; `panel_blast/panel_hits.tsv`, `summary.txt` |
| 2 | `duplo_only_nt_blast.sh` (array over the chunks, 0-55 here) | megablast against core_nt: `nt_blast/chunk<NNN>.tsv` |
| 3 | `duplo_only_nt_allhits.sh` | viral whole-genome hits outside the panel and their genome fractions (Table 3) |

## Runtime and memory (`runtime/`)

Paper Sections 2.6 and 5.7, Supplementary Figure S9: `prep.sh`, then `bench.sh <tool>` for each of
duplo, telsvirus, picard, samtools and pbmarkdup, then `plot.sh`.

## Threshold tuning (`tuning/`)

Paper Section 5.2.5, Supplementary Figures S7 and S8: `check.sh`, then `figures.sh`. Run after the
serum and oral Duplo jobs.

Figures are written under `results/`; copy the ones used in the paper into its figures directory.

## Synthetic benchmark (`synthetic/`)

Paper Sections 2.2 and 5.3-5.4, Supplementary Notes S2-S8, S10-S11. The held-out libraries use seeds
2026, 2027 and 2028 (libraries 1-3). Shared helpers are in `synthetic/common.sh`. The inputs of
`experiments/synthetic/datagen/fetch_inputs.sh` (the viral panel, the host genome, the strain table
and the TELSVirus probe set, which is not public) must be in place first.

| Order | Script | Produces |
|---|---|---|
| 1 | `datagen.sh <seed>` | the held-out library: `$DATA_DIR/Synth_heldout_s<seed>/` |
| 2 | `ani.sh <seed>` | pairwise parent identity: `$DATA_DIR/Synth_heldout_s<seed>_ani/` |
| 2 | `full1m.sh <seed>` | every method at every setting (Figure 2, Tables S1-S7) |
| 2 | `hostref_full.sh <seed>` | coordinate-based tools on the complete reference (Figure 2) |
| 2 | `degraded_reference.sh` | coordinate-based tools without the source sequences (Tables S8-S9) |
| 3 | `trim_matched.sh` (array 2026-2028) | coordinate-based tools on Duplo's trimmed reads (Note S3) |
| 3 | `gradient.sh`, then `hostref_gradient.sh`, `gradient_srcremoved.sh`, `gradient_ext.sh` | the parent-similarity gradient (Figure 3, Note S2); `experiments/synthetic/merge_gradient_ext.py` merges the extension |
| 3 | `chain_fullrange.sh`, `gradient_nn_identity.sh` | limits of the chain walk; nearest-relative identity (Note S2) |
| 3 | `sequence_ceiling.sh`, `diagnosis.sh` | sequence-only bound and origin of false pairs (Note S6, Table S12) |
| 3 | `rare_parent_survival.sh`, then `seq_level_survival.sh` | parent survival (Tables S20, S23) |
| 3 | `split_families.sh`, `oracle_coord.sh`, `both_ends.sh` | Tables S24, S22, S25 |
| 3 | `consensus_accuracy.sh v2`, `consensus_accuracy.sh v3` | consensus accuracy (Figure 4, Note S5, Tables S14-S15) |
| 3 | `mixed_strands.sh`, then `mixed_strands_tels_pbmd.sh` | reads from both strands (Note S4, Table S29) |
| 1 | `minor_haplotypes.sh` (array 0-6) | minor-haplotype libraries and their scores (Note S11, Table S27) |
| 2 | `minor_mixed_strands.sh`, then `minor_mixed_duplo.sh` (arrays 0-27) | the same on reads from both strands |
| 2 | `minor_strict_endpoint.sh` (array 0-6) | Duplo with endpoint threshold 0.75 |
| 3 | `minor_rvhaplo.sh` (array 0-251) | RVHaplo on each arm's full output of the two-haplotype libraries (Section 2.2.6) |
| 3 | `crop0_ablation.sh` (array 0-83) | Duplo with `crop_len=0` on the same libraries, then RVHaplo (Table S33) |
| 1 | `devider_hiv_prepare.sh` (array 0-2), then `devider_hiv_rvhaplo.sh` (array 0-26) | the seven-strain HIV validation (Tables S32-S33); run `experiments/synthetic/devider_hiv/benchmark.py init` first (see its README) |
| 4 | `depth_control.sh` (array 0-185) | depth-matched subsamples of both known-answer tests, then RVHaplo (Tables S32-S33) |
| 5 | `ground_truth_score.sh` | scores of both known-answer tests (Tables S32-S33; figure from `plot_ground_truth_haplotypes.py`) |
| 3 | `picard_flow_ends.sh` (array 0-2) | Picard MarkDuplicates in flow mode, both read ends (Tables S25, S29) |
| 4 | `tied_majority.sh` | parents represented only through a tied majority, held-out and seven-strain libraries (Results) |

## Development library (`dev/`)

The scripts run on the development library (`$DATA_DIR/Synth_rampsim_v2`, seed 42), on which Duplo's
length tolerance and endpoint threshold were chosen. No reported result comes from it; they are
kept as run, with paths made portable, for transparency. `synth_datagen.sh` refuses to overwrite an
existing library: RAmpSim cannot be seeded, so a regenerated library would differ from the original.

## Not in the current manuscript

Kept for the record; their results are not reported in the manuscript as of 2026-11-29. The haplotype
analyses (RVHaplo) were removed from it on 2026-11-13, so this also covers `haplotypes/rvhaplo*.sh`,
`haplotypes/haplotype_support.sh`, `synthetic/minor_rvhaplo.sh`, `crop0_ablation.sh`,
`depth_control.sh`, `devider_hiv_*.sh` and `ground_truth_score.sh` above.

| Script | What it ran |
|---|---|
| `haplotypes/oral_haplotypes.sh`, `oral_sizematched.sh`, `oral_lar_cluster.sh`, `oral_resample.sh` | RVHaplo on oral samples after Duplo and TELSVirus: size-matched control, minimum cluster size, reproducibility and resampling |
| `haplotypes/oral_degraded.sh`, `synthetic/degraded_haplotypes.sh` | coordinate-based tools on degraded panels or references, then RVHaplo |
| `synthetic/crop0_full1m.sh`, `crop0_gradient.sh`, `crop0_gradient_rerun.sh` | Duplo with `crop_len=0` on the main benchmark and the gradient |
| `synthetic/crop0_full1m_tls.sh <seed>`, `crop0_gradient_tls.sh chain chain_ext` | the same for TELSVirus (needs `telsvirus_crop0.patch`), rescored with both tools at crop 0; run after the Duplo jobs |
| `synthetic/crop0_consensus_accuracy.sh` | simulated consensus accuracy on Duplo's crop-0 clusters; after `crop0_full1m.sh` |
| `synthetic/crop0_mixed_strands.sh` | the strand test with `crop_len=0`; after `mixed_strands.sh` and `mixed_strands_tels_pbmd.sh` |
| `synthetic/rescore_tls.sh [seed ...]`, then `dupclass_gradient.sh chain chain_ext` (`SETTINGS="loose moderate strict"`) | TELSVirus rescored after the loader fix of 2026-12-13 (`clusters_json_telsvirus`: its kept read had been left out of each group); replaces only the TLS-BLAT rows, keeping `*.before_tlsfix` copies; nothing is rerun |
| `synthetic/rescore_ablations_dupclass.sh` | duplicate and pairwise classification of the crop-0 ablation and sensitivity runs of the ablations worktree (Notes S4, S7, S8); nothing is rerun; output in `results/ablations_dupclass/` |
| `synthetic/b3_rescore_full.sh <seed>`, `b3_rescore_gradient.sh chain chain_ext` | B-cubed rescoring of the main benchmark and the gradient (nothing rerun but one alignment); needs `ARCHIVE_DIR` |
| `synthetic/tune_duplo.sh` (array 0-74), `tune_telsvirus.sh` (array 0-11), `tune_baselines.sh` | per-accuracy threshold tuning on a development library (`experiments/synthetic/TUNING_PLAN.md`); `<seed>` names the library |
| `serum/clip_check.sh` | how much of each serum read and consensus is soft-clipped against MN073106.1, and what the clipped ends are |
| `serum/consensus_vs_members_ed.sh` (array 0-26) | the serum consensus check scored by one minus normalized edit distance instead of BLAST identity |
| `common/cluster_identity.sh`, `cluster_identity_tools.sh` | within-cluster identity of Duplo's clusters and of Picard's and SAMtools' duplicate groups (oral) |
