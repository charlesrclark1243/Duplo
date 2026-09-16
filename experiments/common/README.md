# Shared experiment machinery

Pieces used by more than one experiment (titrations, oral samples).

## Viral target statistics

`viral_targets.sh` reproduces the target-selection step of the TELSVirus pipeline — the step
behind Table 2 of the TELSVirus paper (doi 10.1093/molbev/msaf261) — for an arbitrary set of
reads, so the same numbers can be computed for any deduplicator's output.

```
reads
  -> [optional] host removal            minimap2 --secondary=no
  -> viral panel alignment              minimap2 --q-occ-frac 0 -f 0
  -> sorted                             samtools view -Sb | samtools sort
  -> soft-clip filter                   sftclipper.py --cutoff 0.5
  -> coverage                           coverage_stats.py --include all
  -> per-accession scoring              find_viral_targets.py
  -> >80% horizontal coverage filter    awk -F'\t' '{ if($3 > 80.0) print}'
```

The alignment mirrors TELSVirus's `viral_alignment.smk`. **Coverage deliberately does not
mirror `find_viral_targets.smk`'s mpileup rule.**

`samtools mpileup` builds its pileup from `SEQ`, and minimap2 writes secondary alignments with
`SEQ="*"` — so mpileup cannot count them at all, and passing `--ff 0` to un-filter them changes
nothing, because the records carry no bases. On a panel of near-identical accessions a read
matching several of them lands its primary alignment on one and contributes nothing to the
rest, so each accession's coverage is computed from whichever reads happened to win it, and
which reads those are varies along the genome. Measured on apr07/bc01 against `MN073108.1`:
**84.84% genome fraction primary-only against 98.23% counting every record.**

The paper specifies secondary alignments be included for exactly this calculation ("…enforced
secondary alignment inclusion in the output SAM file"), and the pipeline's author has confirmed
they should be — the published values are under-reported. `coverage_stats.py` counts `POS`+`CIGAR`
spans, which every record carries. Two mpileup defaults go away with it, both of which moved the
numbers: `--min-BQ 13` (drops low-quality ONT bases; ~3.2 points of genome fraction here) and
`-d 8000` (a depth cap that discards reads rather than clamping the reported value, biasing
against arms that had not deduplicated).

`--coverage-include primary` scores against mpileup's record set. Note that this reproduces its
record *set*, not its numbers — the two filters above are gone regardless.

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
the strain database raises `KeyError` on the first pileup row. That is not hypothetical: the
PRRSV-only reference used for the serum titrations (`only_prrsv.uniq.fna`, supplied by the
TELSVirus authors as the reference for that analysis) names its 415 sequences `MVDL-PRRSv-N`,
none of which appear in `strain_db.tsv`. The copy here adds the conditional the authors
suggested, plus a `--default-strain` flag to control the fallback.

The fallback is a real choice rather than a formality, because the strain name is
`get_viral_targets`' grouping key:

- **`--default-strain NAME` given** — every unmatched sequence joins one group, so the panel is
  treated as one virus and the >80% survivors collapse to a single selected target. This is what
  the titrations use, with `NAME = "Porcine reproductive and respiratory syndrome virus"`: all
  415 references are PRRSV, so the selected target is the best-covered PRRSV genome. Necessary
  because near-identical references split the reads — a single titration point puts 14 of the
  415 over 80%.
- **omitted** — each unmatched sequence is its own group and every survivor is reported
  separately. Correct for a panel of unrelated genomes with no strain database.

Accessions that *are* in the strain database are unaffected either way.

### Usage

Titration point, PRRSV-only reference:

```bash
experiments/common/viral_targets.sh \
  --reads      results/titrations/apr03/bc01_dedup.fastq.gz \
  --viral-genomes /path/to/only_prrsv.uniq.fna \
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
  --viral-genomes /path/to/only_prrsv.uniq.fna \
  --strain-db    /path/to/strain_db.tsv \
  --target-stats \
  --targets-default-strain "Porcine reproductive and respiratory syndrome virus" \
  --blat-reads apr03=/path/to/telsvirus/rep1 \
  --threads 12
```

`--targets-panel` defaults to `--viral-genomes`; pass it when the panel used for target selection
should differ from the one used for on-target counting. That distinction is not hypothetical —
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

**Figure 3** (rRT-PCR Ct against sequencing output) cannot be reproduced from sequencing data
alone — it needs the wet-lab Ct values and estimated copy numbers for each dilution, which are
not in this repo. The existing `plot_titrations.py` figure (dilution against post-dedup on-target
count) is the closest sequencing-only analogue, but it is not Figure 3 and should not be labelled
as such.
