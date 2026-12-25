# Threshold tuning aids

The paper set Duplo's edit-distance fraction for the real data, δ = `seq_edit_frac` = 0.175, with
`similarity_distribution.py` on dilutions-1-1 (Additional file 1: Figure S1) and checked it on nine
other real datasets (Additional file 2: Table S12). The jobs are `slurm/tuning/check.sh`,
`figures.sh` and `edit_frac_table.sh` (see `slurm/README.md`). `replot_similarity_paper.py`
redraws Figure S1 from its `pairs.tsv` with the paper's axis labels, and `plot_edit_frac_panels.py`
draws the nine datasets' edit-distance fraction histograms (not in the paper).

## `similarity_distribution.py`

Estimates, from the reads alone, where Duplo's two similarity thresholds should sit:

- `seq_jaccard_threshold`: the dashing2 Jaccard floor that selects candidate pairs
- `seq_edit_frac`: the maximum edit distance for an edge, as a fraction of the longer read

It draws `--rounds` independent seeded subsamples of `--size` reads, scores every read pair
in each one exactly as Duplo does, and plots the pooled distributions. The scoring uses the
same dashing2 call (`--full`, `k=15`, `S=1024`, seed 42; the `cpp/bin/dashing2` that
`make -C cpp` builds) and the same edlib global distance divided by the longer read.

```bash
conda activate duplo-bench          # has edlib and matplotlib
python3 tuning/similarity_distribution.py reads.fq.gz \
    --rounds 5 --size 1000 --seed 0 --threads 16 \
    --jaccard 0.10 --edit-frac 0.30 \
    --outdir results/tuning/<sample>
```

The paper's settings (`slurm/tuning/check.sh`) were `--rounds 5 --size 5000 --seed 0 --jaccard 0.10
--edit-frac 0.175 --length-tol 0.05 --edit-cap 0.50`, on Duplo's trimmed reads.

```
```

Outputs, in `--outdir`:

| file | contents |
|---|---|
| `pairs.tsv` | one row per pair: round, read ids, lengths, `jaccard`, `edit_frac` (`NA` above `--edit-cap`) |
| `summary.txt` | per-round and pooled percentiles for each metric |
| `similarity_distribution.{pdf,png}` | Jaccard and edit-fraction histograms (shading: per-round min–max), and their joint density |

### Reading the plot

No ground truth is used, so each distribution is a **mixture** of two kinds of pair:

- **reads of the same molecule:** high Jaccard, low edit fraction. On the joint plot this is
  the diagonal band running to the lower right.
- **unrelated reads:** Jaccard near 0 and edit fraction near or above the cap. This is the
  large spike at Jaccard 0 and the pile-up at the right edge of the edit-fraction histogram.

The unrelated mode outnumbers the other by roughly a thousand to one, so the two do **not**
separate into a visible valley: the histogram simply rises monotonically into the bulk. Looking
for a dip in the counts either finds nothing or finds noise. Two ways to read the boundary:

1. **The edge of the duplicate mode.** A tighter `seq_edit_frac` is the value that still
   contains nearly all of the low mode: read it off the histogram, or take a high percentile
   of `edit_frac` among pairs with high Jaccard from `pairs.tsv`.
2. **The error rate.** Two reads of one molecule, each with error rate *e*, differ by up to
   about 2*e*. The center of the low edit-fraction mode is therefore roughly 2*e*, which
   gives a check against the read accuracy you expect.

The red dashed lines show the values passed as `--jaccard` and `--edit-frac`, so you can see
where the current setting falls.

### Choosing `--size`, `--rounds`, `--length-tol`

- **`--size`** must be large enough that same-molecule pairs actually occur in a subsample.
  The expected number grows with the square of `--size` and with the duplication rate. If
  the low mode is missing or tiny, raise `--size`. The cost is roughly quadratic: 1,000
  reads is about 500k pairs before the length filter.
- **`--rounds`** controls how stable the estimate is. The shaded per-round band shows the
  spread; if it is wide, add rounds. Round *r* uses seed `seed + r`, so adding rounds never
  changes the earlier ones.
- **`--length-tol`** (default 0.05) keeps only pairs whose lengths differ by at most that
  fraction of the longer read. That matches Duplo, which compares reads only within a length
  bin, and it removes most unrelated pairs. Use `0` to keep every pair.

### Caveats

- dashing2 compares canonical (strand-independent) k-mers, while edlib compares the two reads
  as given. Duplo does the same, so the distributions match what the pipeline sees.
- These are educated guesses, not optima. Nothing here scores a deduplication result, which is
  also why it is legitimate to use on real data: the threshold comes from a property of the
  reads, not from the outcome being reported. State the rule you used in the methods.
- The low edit-fraction mode is not purely PCR duplicates. On a small genome at high coverage,
  two reads from *different* molecules that overlap the same locus are also near-identical, and
  edit distance cannot tell them apart from copies of one fragment. Separating those needs
  end/breakpoint evidence, not sequence identity. Describe the mode as near-identical pairs,
  not as the duplicates.
- Run it on more than one barcode. A threshold read off a high-titer sample has not been shown
  to hold at low input, where the mixture is different.
