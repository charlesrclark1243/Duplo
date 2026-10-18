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

- **TELSVirus** at commit `e7a93dd`, with `experiments/synthetic/blat_clusters_json.patch` applied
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

Scripts with the same order number are independent of each other.
