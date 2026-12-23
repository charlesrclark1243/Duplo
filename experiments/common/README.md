# Shared experiment machinery

Pieces used by more than one experiment (titrations, oral samples).

## Viral target statistics

`viral_targets.sh` reproduces the target-selection step of the TELSVirus pipeline — the step
behind Table 2 of the TELSVirus paper (doi 10.1093/molbev/msaf261) — for an arbitrary set of
reads, so the same numbers can be computed for any deduplicator's output.

```
reads
  -> [optional] host removal            minimap2 --secondary=no
  -> viral panel alignment              minimap2 --secondary=no --q-occ-frac 0 -f 0
  -> primary alignments, sorted         samtools view -h -F 2048 | samtools sort
  -> soft-clip filter                   sftclipper.py --cutoff 0.5
  -> pileup                             samtools mpileup --output-QNAME | awk '{print $1"\t"$4}'
  -> per-accession scoring              find_viral_targets.py
  -> >80% horizontal coverage filter    awk -F'\t' '{ if($3 > 80.0) print}'
```

Every command mirrors the corresponding TELSVirus rule (`viral_alignment.smk`,
`find_viral_targets.smk`), including the samtools and minimap2 defaults — `samtools mpileup`'s
default `--min-BQ 13`, secondary/duplicate exclusion and depth cap are all load-bearing for the
published numbers, so none of them are overridden. The depth cap is samtools' 8000 by default
(`viral_targets.sh --pileup-max-depth`, set back to 8000 on 2026-10-07 after running uncapped
since 2026-08-31); pass `--pileup-max-depth 0` only for an explicitly uncapped analysis.

Output per sample:

| file | contents |
|---|---|
| `{prefix}_viral_targets.log` | every panel accession with any coverage: `Accession · Strain · HorizontalCov · MeanDepth` |
| `{prefix}_selected_viral_targets.log` | the subset above 80% horizontal coverage |
| `{prefix}_viral_targets.bed` | the single best-covered accession *per virus* |
| `{prefix}_depth.tsv` | per-position depth (`accession · position · depth`) for the selected accessions, for coverage profiles |
| `{prefix}.provenance` | inputs, versions, and whether host removal ran |

The depth track comes out of the same pileup pass as the scoring input, so it costs no extra
alignment. It is filtered down to the accessions that cleared 80% — the full-panel track is
mostly references holding a handful of stray reads.

`HorizontalCov` is covered positions / genome length × 100 and `MeanDepth` is summed depth /
genome length — both divided by the *full* genome length, not the covered length.

### Provenance of the scripts

`find_viral_targets.py` and `add_viral_segments.py` were copied from
`TELSVirus/workflow/scripts/`. `add_viral_segments.py` is byte-for-byte unchanged.
`find_viral_targets.py` carries **one** change, described below; its scoring, selection and
output format are untouched.

### The `--default-strain` change

Upstream, `parse_row` does `strains[row[0]]` with no fallback, so any panel sequence missing from
the strain database raises `KeyError` on the first pileup row. That is not hypothetical: the 404
MVDL-PRRSv genomes of the serum analysis's PRRSV reference set (`resources/all_prrsv.genomes.fna`,
see `resources/README.md`) are not in `strain_db.tsv`. The copy here adds the conditional the authors
suggested, plus a `--default-strain` flag to control the fallback.

The fallback is a real choice rather than a formality, because the strain name is
`get_viral_targets`' grouping key:

- **`--default-strain NAME` given** — every unmatched sequence joins one group, so the panel is
  treated as one virus and the >80% survivors collapse to a single selected target. Use it for a
  single-virus reference, e.g. `NAME = "Porcine reproductive and respiratory syndrome virus"` for a
  PRRSV-only set: the selected target is then the best-covered PRRSV genome, which matters because
  near-identical references split the reads. The paper's serum statistics do not depend on it: depth
  and genome coverage are computed on MN073106.1 directly (`--target-stats --targets-panel`).
- **omitted** — each unmatched sequence is its own group and every survivor is reported
  separately. Correct for a panel of unrelated genomes with no strain database.

Accessions that *are* in the strain database are unaffected either way.

### Usage

Titration point, PRRSV-only reference:

```bash
experiments/common/viral_targets.sh \
  --reads      results/titrations/apr03/bc01_dedup.fastq.gz \
  --viral-genomes resources/all_prrsv.genomes.fna \
  --strain-db     /path/to/strain_db.tsv \
  --default-strain "Porcine reproductive and respiratory syndrome virus" \
  --outdir results/titrations/targets --prefix duplo_apr03_bc01 --threads 12
```

Multi-virus panel (oral samples), where the strain db keys on the panel and no default is needed:

```bash
experiments/common/viral_targets.sh \
  --reads sample_dedup.fastq.gz \
  --viral-genomes /path/to/allvirusgenomes_poly-a_removed_hand_edit.fasta \
  --strain-db     /path/to/strain_db.tsv \
  --outdir results/oral/targets --prefix duplo_S001 --threads 12
```

`--host-genome` adds the pipeline's host-removal step. Omitting it does not change coverage —
host reads that fail to align to the panel contribute nothing to the pileup — but the deviation
is recorded in `{prefix}.provenance` either way.

`--email ADDR` additionally runs `add_viral_segments.py`, which annotates serotype/strain/segment
from NCBI. It is off by default: it needs network access and does not touch the four columns
above.

### Tabulating

`tabulate_targets.py` gathers the per-sample logs into one long table and a side-by-side pivot,
taking a parts file of `arm<TAB>sample<TAB>path` rows:

```bash
experiments/common/tabulate_targets.py \
  --parts results/titrations/targets/parts.tsv \
  --out-tsv results/titrations/targets/viral_targets_long.tsv \
  --out-table results/titrations/targets/viral_targets_table.txt
```

Where several references clear 80%, the pivot reports the best-covered one using
`get_viral_targets`' own ordering — `(HorizontalCov, MeanDepth, Accession)` descending — so the
table does not depend on dict ordering. The `n>80%` column shows how many cleared it.

A sample with no target above threshold is a result, not a failure: it means the dilution fell
below detection, and it appears as an empty cell. Missing *input files* are reported separately.

## In the titrations experiment

`run_titrations.sh --target-stats` runs all of the above for every tool at every titration point,
plus the pre-dedup reads, and then builds two outputs:

- `viral_targets_table.txt` / `viral_targets.tsv` — the **Table 2 analogue**: genome fraction and
  mean depth on the selected target, per tool per dilution.
- `titrations_coverage_profiles.png` — the **Figure 4 analogue**, via
  `titrations/plot_coverage_profiles.py`: genome position against depth, one line per dilution,
  one panel per tool.

```bash
experiments/titrations/run_titrations.sh \
  --duplo-dir results/titrations/apr03 --duplo-dir results/titrations/apr07 \
  --host-genome host.fna.gz \
  --viral-genomes resources/all_prrsv.genomes.fna \
  --strain-db    /path/to/strain_db.tsv \
  --target-stats \
  --targets-default-strain "Porcine reproductive and respiratory syndrome virus" \
  --blat-reads apr03=/path/to/telsvirus/rep1 \
  --threads 12
```

`--targets-panel` defaults to `--viral-genomes`; pass it when the panel used for target selection
should differ from the one used for counting target reads. That distinction is not hypothetical —
the paper aligned its dilution series to the full 58,221-accession NCBI panel used for probe
design, and its Table 2 target (`MN073106`) exists only in that panel, not in the PRRSV-only
reference.

### The TELSVirus arm

`--blat-stats` supplies TELSVirus read counts computed elsewhere, but genome fraction and depth
are deliberately **recomputed here from its reads** (`--blat-reads`) rather than accepting a
precomputed `_selected_viral_targets.log` from a TELSVirus run. Both arms must go through
identical code against an identical panel for the comparison to mean anything, and a native
TELSVirus log would have been produced against whatever panel that run happened to configure.

### What is not reproduced

The TELSVirus study's rRT-PCR Ct figure (Ct against sequencing output) cannot be reproduced from
sequencing data alone: it needs the wet-lab Ct values and estimated copy numbers for each dilution,
which are not in this repository. `plot_titrations.py` (dilution against the target-read count after
deduplication) is the closest sequencing-only analogue; the Duplo paper uses neither.
