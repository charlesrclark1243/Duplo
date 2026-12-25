# Serum dilution series (titration experiment)

Measures how much of the target virus's signal each deduplicator preserves across a log-10 dilution
(titration) series, comparing **Duplo** against eleven others:

- **reference-based** — Picard MarkDuplicates, SAMtools markdup, FastDup
- **reference-free** — TELSVirus (BLAT), pbmarkdup
- **exact / substitution** — FASTX Collapser, CD-HIT-DUP, seqkit rmdup, Clumpify,
  TrieDedup, Fastq-dupaway

The paper (main-text Figures 3 and 5; Additional file 2: Tables S4, S6-S8; Additional file 1:
Note S9) reports Duplo, MarkDuplicates, markdup, FastDup, TELSVirus and pbmarkdup on the three
replicate series (sequencing runs `apr03`, `apr07`, `apr15`; BioProject PRJNA1087754); dataset
dilutions-R-D is barcode D of series R. The jobs that run it are in `slurm/serum/` (see `slurm/README.md`).

FastUniq is deliberately **not** included: it is documented as a short-read tool ("FastUniq: A
Fast De Novo Duplicates Removal Tool for Paired Short Reads", Xu et al. 2012, PLoS ONE
7(12):e52249, evaluated on 35–75 bp Illumina reads) and its released source fixes the maximum
sequence length at 2000 characters (`FASTQ_SEQUENCE_MAX_LENGTH` in `source/fastq.h`), so it
cannot process reads of this length.

Every tool goes through the **same** host-removal and viral-alignment chain, so the curves are
directly comparable; `--tools` selects a subset. The exact-match group deliberately decides on
an IUPAC→N normalized copy of the reads but emits the **original** reads for the IDs it keeps,
so each tool feeds minimap2 byte-identical sequences and only the surviving subset differs.

This analysis needs a host genome and a viral panel — exactly the references Duplo itself
deliberately does not use. Rather than reintroduce them into the workflow, the 13 TELSVirus
rules that did this work are consolidated into **one CLI**, `run_titrations.sh`, which takes
those references as arguments and reads the intermediates a previous Duplo run already left on
disk. Duplo's own Snakemake stays reference-free.

| replaces (TELSVirus rule) | inlined as |
|---|---|
| `align_to_host_pre_dedup`, `host_sam_to_bam_pre_dedup`, `remove_host_dna_pre_dedup`, `extract_non_host_reads_pre_dedup`, `align_to_viruses_for_stats_pre_dedup`, `viruses_alignment_stats_pre_dedup` | `host_viral_chain … _pre_dedup` |
| `align_to_host`, `host_sam_to_bam`, `remove_host_dna`, plus the post-dedup viral alignment | `host_viral_chain … ""` |
| `host_removal_stats_pre_dedup`, `merge_viral_alignment_stats_pre_dedup`, `host_removal_stats` | `samtools_idxstats.py` |
| `on_target_stats` | `merge_stats.py` |

The commands inside `host_viral_chain` are the rules' shell bodies verbatim, and
`sftclipper.py`, `samtools_idxstats.py`, `merge_stats.py` and `get_ref.py` are copied unchanged
from TELSVirus — including the intermediate filenames, because `samtools_idxstats.py` recovers
a sample's name by stripping exactly those suffixes.

## Setup

```bash
conda env create -f experiments/synthetic/environment.yaml
conda activate duplo-bench
```

The paper's jobs (`slurm/serum/`) run in `duplo-bench`, which has every tool used here.

## Run

```bash
bash experiments/titrations/run_titrations.sh \
    --duplo-dir results/titrations/apr15 \
    --duplo-dir results/titrations/apr07 \
    --host-genome resources/hosts/Sus_Scrofa_ref_genome.fna.gz \
    --viral-genomes resources/all_prrsv.genomes.fna \
    --blat-stats apr15=/path/apr15/on_target_stats.tsv \
    --outdir results/titrations \
    --threads 16
```

The paper's runs (`slurm/serum/titrations.sh`, `titrations_replicate.sh`) also pass
`--strain-db resources/strain_db.tsv --target-stats --targets-panel resources/MN073106.1.fna
--sftclp-cutoff 1.00`, which scores genome coverage and depth of MN073106.1 for every method
(`experiments/common/README.md`), and give TELSVirus's deduplicated reads with `--blat-reads`.

**Each `--duplo-dir` is one sample** (a sequencing run). The samples inside it are that
sample's titration points, ordered lexicographically by input read filename. The dir must
already hold `{titration}_trimmed.fastq.gz` and `{titration}_dedup.fastq.gz` from a completed
Duplo run.

`--host-organism "Sus Scrofa"` (with `--email`) downloads the host reference from RefSeq
instead of you supplying one. `run_titrations.sh --help` lists every option.

### What it does per titration point

1. **Pre-dedup** — the trimmed reads through host alignment → host removal → viral alignment →
   soft-clip filter → `idxstats`. This is the shared baseline every tool is compared against.
2. **Post-dedup, per tool** — the same chain on each tool's deduplicated reads:
   - **Duplo** — `{titration}_dedup.fastq.gz`, already present.
   - **Picard / samtools** — they mark duplicates on an alignment and emit no reads, so the CLI
     aligns the trimmed reads to the viral panel, marks, drops the flagged (`0x400`) records,
     and writes the survivors back to FASTQ. Unmapped reads stay in the BAM and therefore in
     that FASTQ, so only duplicates are lost.
   - **TELSVirus** — not re-run; you pass its precomputed `on_target_stats.tsv` (`--blat-stats`)
     or its deduplicated reads (`--blat-reads`).
3. **Merge** — `merge_stats.py` produces one `on_target_<tool>.tsv` per sample carrying total,
   host, on-target and unmapped counts both post- and pre-dedup, plus the two percentages.

Re-running is cheap: a titration point whose two `idxstats` files already exist is skipped, so
an interrupted run resumes.

## Outputs

```
<outdir>/
  <sample>/
    pre_dedup/                       per-titration idxstats (shared baseline)
    duplo/  picard/  samtools/       per-tool intermediates + idxstats
    pre_dedup_host_removal_stats.tsv
    pre_dedup_all_viruses_stats.tsv
    on_target_duplo.tsv              per-tool merged stats
    on_target_picard.tsv
    on_target_samtools.tsv
  titrations.tsv                     long form: SampleGroup, Tool, Titration, all counts
  titrations_on_target.png           the figure
```

SAM/BAM intermediates are deleted as soon as they are consumed; pass `--keep-intermediates` to
retain them (they are large).

## The figures

`titrations_on_target.png` is a **2×2 grid** of four tools — Duplo, TELSVirus, Picard,
samtools — with **one line per sample**. x = titration points, y = post-dedup
on-target read count on a **log₁₀** axis. All four panels share both axes.

Alongside it, **every tool also gets its own full-size figure**,
`titrations_on_target_<tool>.png`, including the four above. The y-axis bounds are computed once
across all tools and applied to every figure, so any two can be laid side by side and read on
the same scale.

### Ideal decay

Each panel draws a dashed **10× decay reference**: a log-10 dilution series should lose an
order of magnitude of template per step, which on a log₁₀ axis is a straight line of slope −1
decade per titration step. Departures are then readable directly — flattening at the bottom
means counts have stopped following the dilution (background and false positives dominate),
while a steeper fall means signal is being lost faster than the dilution removes it.

By default the line is anchored at the highest first-point count in the whole dataset, so it is
the *same* line in all four panels. `--decay-anchor panel` anchors it within each panel
instead; `--no-decay` omits it. The y-axis is bounded to the observed counts, since the
reference keeps falling past the last data point and would otherwise add empty decades.

### X-axis holes

**Missing titration points leave a hole rather than closing ranks.** When every titration name
ends in digits sharing a prefix (`bc01`, `bc02`, …) the trailing integer *is* the x position,
and the axis spans the full contiguous range from smallest to largest — so with `bc01`–`bc06`
plus `bc08`, `bc09`, `bc08` sits at position 8 and position 7 stays empty, even though no input
file mentions `bc07`. Names not matching that pattern fall back to the sorted union of
titration names across samples, which still gaps a sample missing one the others have.

Plot a different column with `--metric` on `plot_titrations.py` (e.g. `OnTargetPercent`, or any
`*_PreDedup` column); the merged `titrations.tsv` carries all of them. Note that zero counts
cannot be shown on a log axis and are dropped from the lines (they remain in the TSV).

These diagnostic figures are not in the paper. Main-text Figure 3 is drawn by
`plot_serum_summary.py` and Figure 5 by `plot_serum_consensus.py`, from the tables of
`slurm/serum/` (each script's docstring gives its command).

## Note on `--strain-db`

**Not consumed by any of the 13 rules above** — it drives the target selection of
`--target-stats` (`experiments/common/README.md`), which requires it. Without `--target-stats`,
passing it changes nothing.

## Other scripts

| Script | Purpose |
|---|---|
| `plot_serum_summary.py`, `plot_serum_consensus.py` | main-text Figures 3 and 5 |
| `merge_replicate_analyses.py` | merges the per-replicate TELSVirus results into the shared tables |
| `compare_preprocessing.py` | Duplo's and TELSVirus's preprocessing on the same reads (main-text Methods) |
| `check_coverage_gain.sh`, `check_coverage_gain.py` | where Duplo's genome coverage exceeds the input's (Note S9) |
| `picard_start_saturation.sh`, `picard_start_keys.py` | MarkDuplicates on MN073106.1 alone and its duplicate keys (Note S9) |
| `jackpot_ends.py`, `jackpot_family_count.py` | the dilutions-2-9 PCR jackpot (Note S9) |
| `strain_consensus_accuracy.py` | sequencing accuracy against a consensus of each replicate's strain (Note S9) |
| `plot_coverage_profiles.py`, `plot_titrations.py` | the diagnostic figures above |
| `sftclipper.py`, `samtools_idxstats.py`, `merge_stats.py`, `get_ref.py` | copied unchanged from TELSVirus |
