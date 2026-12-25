# SLURM jobs for the paper's experiments

Each script here runs one step of an experiment in the paper, with the resources it was run with.
Submit every job from the repository root; each one reads `slurm/env.sh` for paths and environments.

```bash
cd /path/to/Duplo
sbatch -A <account> -p <partition> slurm/serum/duplo.sh apr03
```

Job logs go to `logs/<job name>_<job id>.{out,err}`. Below, "Figure", "Table" and "Note" refer to the
current manuscript: Figures 1-6 and Tables 1-3 in the main text, Notes S1-S11 and Figures S1-S2 in
Additional file 1, Tables S1-S12 in Additional file 2 (built by
`experiments/common/make_supplement_tables.py`).

## Settings

The job scripts set no account, partition, QOS or e-mail. Pass them to `sbatch`, or export
`SBATCH_ACCOUNT`, `SBATCH_PARTITION`, `SBATCH_QOS`, `SBATCH_MAIL_USER` and `SBATCH_MAIL_TYPE` once,
which `sbatch` reads as defaults.

Paths and environments come from `slurm/env.sh`. Export any of these before `sbatch` to override them.

| Variable | Default | Meaning |
|---|---|---|
| `DUPLO_REPO` | the directory `sbatch` was run from | this repository |
| `DATA_DIR` | `<repo>/../data` | synthetic datasets and derived data |
| `TELSVIRUS_REPO` | `<repo>/../TELSVirus` | TELSVirus checkout (see below) |
| `DUPLO_ENV` | `duplo` | conda environment from `workflow/envs/duplo.yaml` |
| `BENCH_ENV` | `duplo-bench` | conda environment from `experiments/synthetic/environment.yaml` |
| `FASTDUP_BIN` | FastDup 1.0.1 build, else the fork, else `fastdup` on `PATH` | FastDup binary (see `env.sh`) |
| `NCBI_EMAIL` | (none) | required by TELSVirus jobs, which query NCBI |
| `ARCHIVE_DIR` | (none) | optional archive of `$DATA_DIR` folders |
| `MODULES` | `conda gcc/14` | environment modules loaded where a module system exists |

Several analysis jobs take `OUT=<dir>` to write somewhere other than the published result folder, which is
how their reproducibility is checked.

## External requirements

- **TELSVirus** at commit `e7a93dd`, with `experiments/synthetic/blat_clusters_json.patch` and
  `experiments/synthetic/telsvirus_crop0.patch` applied (`git apply` in the TELSVirus checkout). The
  first only writes out the duplicate lists TELSVirus already builds, for pairwise classification; the
  second makes crop length 0 work (without it every read is cut to nothing). TELSVirus stores its FASTA
  and FASTQ files in git LFS: install `git-lfs` and run `git lfs pull` in the checkout. Without it, its
  barcode file is a pointer that TELSVirus reads as an empty FASTA without error, and no read is
  trimmed by barcode; the TELSVirus jobs here refuse to run in that case. Configs for its serum and oral
  runs are in `config/telsvirus/`.
- **FastDup** 1.0.1 (see `env.sh`), **Gencore** 0.17.2 (conda environment `gencore`, Note S3 only).
- **Serum and oral reads** (BioProject PRJNA1087754), one subdirectory per sample, in `resources/apr03`,
  `resources/apr07`, `resources/apr15` and `resources/oral_samples` of both this repository and the
  TELSVirus checkout.
- **References** in `resources/`: `all_prrsv.genomes.fna` (included), `allvirusgenomes_poly-a_removed_hand_edit.fasta`
  and `strain_db.tsv` (from TELSVirus, via Git LFS), `MN073106.1.fna`, and `hosts/Sus_Scrofa_ref_genome.fna.gz`
  (GCF_000003025.6, Sscrofa11.1). `resources/README.md` describes each file and how to get it.

## Simulated datasets (`synthetic/`)

Figure 2, Figure 4, Figure S2, Tables S1-S3, S5, S10, Notes S2-S6 and S10. The datasets
enrich-viral-1, -2 and -3 are the held-out libraries of seeds 2026, 2027 and 2028
(`$DATA_DIR/Synth_heldout_s<seed>/`, at 90, 95 and 99% sequencing accuracy); enrich-viral-4 to 6 are the
same with half of their reads reverse-complemented. Every Duplo and TELSVirus result in the paper uses
`crop_len=0` (the `crop0_*` scripts). Shared helpers are in `synthetic/common.sh`. The inputs of
`experiments/synthetic/datagen/fetch_inputs.sh` (the viral panel, the host genome, the strain table and
the TELSVirus probe set, which is not public) must be in place first.

| Order | Script | Produces |
|---|---|---|
| 1 | `datagen.sh <seed>` | the held-out dataset: `$DATA_DIR/Synth_heldout_s<seed>/` |
| 2 | `ani.sh <seed>` | pairwise identity of the DNA fragments' sources |
| 2 | `full1m.sh <seed>` | every method at every setting (Tables S1-S3); one seed at a time (shared working directories) |
| 2 | `hostref_full.sh <seed>` | the reference-based methods with the complete viral database (Figure 2) |
| 2 | `degraded_reference.sh` | the reference-based methods with the reduced viral database (Figure 2) |
| 3 | `crop0_full1m.sh`, then `crop0_full1m_tls.sh <seed>` | Duplo and TELSVirus at crop length 0, the runs every simulated result uses |
| 3 | `score_dup_class.sh` | duplicate classification, complete and reduced viral database (Figure 2, Tables S1-S3) |
| 3 | `rescore_tls.sh [seed ...]` | TELSVirus rescored after the loader fix of 2026-12-13 (its kept read had been left out of each group); keeps `*.before_tlsfix` copies; nothing is rerun |
| 3 | `clumpify_groups.sh`, `dedupe_bench.sh` | Clumpify and Dedupe with their groups recovered (Tables S1-S3) |
| 3 | `fastdup_fork.sh` | FastDup on every alignment of the simulated results (Note S3) |
| 3 | `gradient.sh`, then `hostref_gradient.sh`, `gradient_srcremoved.sh`, `gradient_ext.sh` | the 196 DNA-fragment similarity subsets; `experiments/synthetic/merge_gradient_ext.py` merges the extension |
| 4 | `crop0_gradient.sh` (then `crop0_gradient_rerun.sh` for failed runs), `crop0_gradient_tls.sh chain chain_ext` | the subsets at crop length 0 |
| 4 | `clumpify_groups_gradient.sh`, `dedupe_gradient.sh` | Clumpify and Dedupe on the subsets |
| 5 | `dupclass_gradient.sh chain chain_ext` | duplicate classification on the subsets (Figure S2, Note S2) |
| 3 | `chain_fullrange.sh`, `gradient_nn_identity.sh` | limits of the chain walk; nearest-relative identity (Note S2) |
| 3 | `mixed_strands.sh`, `mixed_strands_tels_pbmd.sh`, `crop0_mixed_strands.sh` (seed 2026); `mixed_strands_seed.sh` (2027, 2028); `mixed_strands_exact.sh` | reads from both strands, enrich-viral-4 to 6 (Table S10) |
| 3 | `picard_flow_ends.sh` (array 0-2), `both_ends.sh` | MarkDuplicates in flow mode, both read ends (Note S4) |
| 3 | `oracle_coord.sh` | grouping by true positions (Note S4) |
| 4 | `crop0_consensus_accuracy.sh` | consensus sequence identity (Figure 4, Note S5, Table S5) |
| 4 | `sequence_ceiling.sh`, `diagnosis.sh` | sequence-only separability and the origin of false pairs (Note S6) |
| 4 | `rare_parent_survival.sh`, then `seq_level_survival.sh`; `split_families.sh` | fragment survival and split families (Note S6) |
| 4 | `tied_majority.sh` | fragments represented only through a tied majority (Supplementary Methods) |
| 4 | `identical_reads.sh` | reads with an identical twin; what exact-sequence collapsing can recover (Note S10) |
| 4 | `gencore_check.sh` | Gencore on single-end reads of two viral accessions (Note S3) |
| 4 | `seqkit_strand_check.sh` | seqkit rmdup with and without its forward-strand option: the same duplicates (Note S3) |
| 4 | `rescore_ablations_dupclass.sh` | duplicate and pairwise classification of the ablation and sensitivity runs of the ablations worktree (Notes S4, S7, S8); nothing is rerun; output in `results/ablations_dupclass/` |
| - | `binary_check.sh <seed>` | whether the binaries in `cpp/bin` reproduce the published groups and scores (Availability statement) |

The partitioning ablations (Note S7), the strand ablation (Note S4) and the parameter sweeps (Note S8)
run on the `ablations` branch (`slurm/ablations/` there); `rescore_ablations_dupclass.sh` scores them here.

## Serum dilution series (`serum/`)

Figure 3, Figure 5, Tables S4, S6-S8, Note S9 and the serum part of Methods. Replicates 1-3 are `apr03`,
`apr07` and `apr15`; dilutions-R-D is barcode D of replicate R.

| Order | Script | Produces |
|---|---|---|
| 1 | `duplo.sh <rep>` | Duplo, delta = 0.175: `results/titrations/<rep>/` |
| 1 | `telsvirus.sh <rep>` | TELSVirus through deduplication |
| 1 | `compare_preprocessing.sh` | Duplo's and TELSVirus's preprocessing on the same reads (Methods) |
| 2 | `titrations.sh`, `titrations_replicate.sh <rep>` | MarkDuplicates, markdup, pbmarkdup and target scoring of every arm (Figure 3; see `REPLICATE_ANALYSES.md`) |
| 2 | `../haplotypes/make_subsamples.sh` | uniform subsamples of the input, each the size of Duplo's output (an arm of `read_metrics.sh`; not reported in the paper) |
| 3 | `titrations_uncapped.sh` | depth without the 8,000-read cap (Table S4) |
| 3 | `read_metrics.sh`, `read_metrics_replicate.sh`; `OUT=results/read_metrics_fastdup ARMS=fastdup read_metrics.sh` | reads aligned to MN073106.1 before and after each method (Table S6, Figure 3) |
| 3 | `consensus_vs_members_ed.sh` (array 0-26) | each consensus against its own reads (Figure 5, Table S7) |
| 3 | `quality_filter.sh`, `quality_filter_replicate.sh` | the base-quality filter off (Table S8, Note S9) |
| 3 | `titrations_sftclp05.sh` | target scoring at the soft-clip cutoff 0.5 (Note S9) |
| 3 | `coverage_gain_check.sh` | where Duplo's genome coverage exceeds the input's (Note S9) |
| 3 | `picard_singleref.sh`, then `picard_start_saturation.sh` | MarkDuplicates on MN073106.1 alone (Note S9) |
| 3 | `jackpot_ends.sh`; `jackpot_bin_cap.sh 40000` | the dilutions-2-9 PCR jackpot: end positions, and the reads Duplo left of it (Note S9; only the default cap of 40,000 is reported) |
| 3 | `evidence_delta_snv.sh` | edit-distance fraction between copies of one DNA fragment (Notes S8, S9) |
| 3 | `strain_consensus_accuracy.sh` | sequencing accuracy of the reads against a consensus of each replicate's strain (Note S9) |
| 4 | `merge_replicate_analyses.sh` (after `read_metrics.sh` and `quality_filter.sh`) | the TELSVirus rows of every replicate merged into those tables; per-dataset depth and genome coverage of MN073106.1 (Figure 3; `telsvirus_uncapped_replicate.sh` runs inside `titrations_replicate.sh`) |

Scripts with the same order number are independent of each other.

## Oral fluid datasets (`oral/`, `common/`)

Table 2, Table 3, Tables S9, S11, Notes S4 and S11.

| Order | Script | Produces |
|---|---|---|
| 1 | `oral/duplo.sh` | Duplo, delta = 0.175: `results/oral_samples/` |
| 1 | `oral/telsvirus.sh` | TELSVirus through deduplication; resubmit to resume |
| 2 | `oral/rel_abundances.sh` | every arm's alignments and per-target statistics |
| 2 | `oral/fastdup_worker.sh` (array 0-35), then `oral/fastdup.sh` | FastDup on the 144 datasets, then the shared tables |
| 3 | `oral/species.sh` | viruses counted as NCBI species (`ncbi_species_map.py`) and the rows of Table 2 |
| 3 | `oral/detection_support.sh` | detections under stricter criteria (Table S11) |
| 3 | `common/cluster_identity_tools.sh` | MarkDuplicates' and markdup's duplicate groups reconstructed on every dataset; `totals.txt` holds Note S4's oral check |

Reads only Duplo deduplicates (Table 3, Note S11): the duplicate groups none of whose reads aligns to
the viral database, searched by consensus against it and against NCBI core_nt. `BLASTDB` (default
`/data/reference/blast/202604`, the April 2026 core_nt with its taxdump) and `BLAST_MODULE` (default
`ncbi_blast/2.17.0`; empty when `blastn` is on `PATH`) can be set.

| Order | Script | Produces |
|---|---|---|
| 1 | `common/duplo_only_prepare.sh` | the groups' reads per dataset; consensus query chunks |
| 2 | `common/duplo_only_panel_blast.sh` (after `oral/species.sh`) | dc-megablast against the viral database |
| 2 | `common/duplo_only_nt_blast.sh` (array over the chunks, 0-55 here) | megablast against core_nt |
| 3 | `common/duplo_only_nt_allhits.sh` (after `oral/species.sh`) | viral whole-genome hits outside the database and their genome coverage (Table 3) |
| 4 | `common/raw_member_nt_blast.sh` | the same search on the raw reads of 25 datasets' groups (Note S11) |
| 5 | `oral/raw_vs_consensus_compare.sh` | consensus sequences against their raw reads (Note S11) |

## Runtime and memory (`runtime/`)

Figure 6: `submit_nested.sh` submits everything: `prep_nested.sh` once per seed (2026-2028), then `bench.sh`
for every method and size, FastDup included; then `plot.sh` draws the figure (`plot_runtime_bench.py --nested
--max-reads 8388608`). Set `RUNTIME_PARTITION` to keep every job on one node type (the paper's runs used
nodes with 32 cores and 200 GB). These two scripts are all Figure 6 needs. The paper's FastDup runs were
submitted with `submit_fastdup.sh`, written after the other methods' runs had started; `submit_nested.sh` now
includes FastDup, so do not run `submit_fastdup.sh` after it.

## Figures

Run from the repository root in `$BENCH_ENV`, after the jobs above; `figures/` stands for the paper's
figure folder. Figure 1 is a diagram, not drawn from results.

| Figure | Command |
|---|---|
| 2 | `python3 experiments/synthetic/build_main_benchmark_table.py --dupclass`, then `python3 experiments/synthetic/plot_main_benchmark.py --dot --out figures/main_benchmark` |
| 3 | `python3 experiments/titrations/plot_serum_summary.py --metrics results/experiments/titrations/metrics_long.tsv --reads results/read_metrics_split/read_metrics.tsv results/read_metrics_fastdup/read_metrics.tsv --out figures/serum_summary` |
| 4 | `python3 experiments/synthetic/plot_compound_gradient_consensus.py --panel B --per-cluster results/consensus_accuracy_v2_crop0/per_cluster.tsv --out figures/consensus_accuracy` |
| 5 | `python3 experiments/titrations/plot_serum_consensus.py --per-cluster-dir results/consensus_vs_members_ed --out figures/serum_consensus_vs_members` |
| 6 | `sbatch slurm/runtime/plot.sh` |
| S1 | `sbatch slurm/tuning/figures.sh` |
| S2 | `plot_compound_gradient_consensus.py --panel A`, as in that script's docstring, on the score files of `dupclass_gradient.sh` |

For Figure S2, the files of the reference-based methods with sources removed must first be relabeled, so
that they are not averaged into the complete-database curves. With `D=results/heldout/s2026/dupclass`:

```bash
for g in gradient gradient_ext; do
  sed 's/ (viral+host)\t/ (sources removed)\t/' $D/$g/gradient_scores_srcremoved_dup.tsv \
    > $D/$g/gradient_scores_srcremoved_dup_relabeled.tsv
done
python3 experiments/synthetic/plot_compound_gradient_consensus.py --panel A \
  --scores $D/gradient/gradient_scores_moderate_crop0_dup.tsv $D/gradient_ext/gradient_scores_moderate_crop0_dup.tsv \
           $D/gradient/gradient_scores_srcremoved_dup_relabeled.tsv $D/gradient_ext/gradient_scores_srcremoved_dup_relabeled.tsv \
  --out figures/similarity_subsets_pairwise
```

The tables of Additional file 2 are built by `experiments/common/make_supplement_tables.py`.

## Threshold tuning (`tuning/`)

Figure S1 and Table S12. `check.sh`, then `figures.sh` (Figure S1); `edit_frac_table.sh` (Table S12, nine
real datasets). Run after the serum and oral Duplo jobs.

## Common checks (`common/`)

`fastdup_101_check.sh`: FastDup 1.0.1 against the fork used for the published results, on every
alignment (identical output; Note S3).

`paper_numbers.sh`: recomputes, from the results above, the numbers the paper quotes that no other
job prints (`experiments/common/paper_numbers.py`; each subcommand's docstring names the sentence it
backs). Run it after everything else.

## Development dataset (`dev/`)

The scripts run on the development dataset (`$DATA_DIR/Synth_rampsim_v2`, seed 42), on which Duplo's
length tolerance and endpoint threshold were chosen. No reported result comes from it; they are kept as
run, with paths made portable, for transparency. The `full_1m_*` jobs write to the same `results/full_1m_duplo/`
as `synthetic/full1m.sh`: run them one at a time. `synth_datagen.sh` refuses to overwrite an existing
dataset: RAmpSim cannot be seeded, so a regenerated dataset would differ from the original.
