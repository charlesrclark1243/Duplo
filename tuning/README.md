# Threshold tuning aids

## `similarity_distribution.py`

Estimates, from the reads alone, where Duplo's two similarity thresholds should sit:

- `seq_jaccard_threshold`: the dashing2 Jaccard floor that selects candidate pairs
- `seq_edit_frac`: the maximum edit distance for an edge, as a fraction of the longer read

It draws `--rounds` independent seeded subsamples of `--size` reads, scores every read pair
in each one exactly as Duplo does, and plots the pooled distributions. The scoring uses the
same dashing2 call (`--full`, `k=15`, `S=1024`, seed 42) and the same edlib global
distance divided by the longer read.

```bash
conda activate duplo-bench          # has dashing2, edlib and matplotlib
python3 experiments/tuning/similarity_distribution.py reads.fq.gz \
    --rounds 5 --size 1000 --seed 0 --threads 16 \
    --jaccard 0.10 --edit-frac 0.30 \
    --outdir results/tuning/<sample>
```

Outputs, in `--outdir`:

| file | contents |
|---|---|
| `pairs.tsv` | one row per pair: round, read ids, lengths, `jaccard`, `edit_frac` (`NA` above `--edit-cap`) |
| `summary.txt` | per-round and pooled percentiles, and a valley estimate for each metric |
| `similarity_distribution.{pdf,png}` | Jaccard and edit-fraction histograms (shading: per-round min–max), and their joint density |

### Reading the plot

No ground truth is used, so each distribution is a **mixture** of two kinds of pair:

- **reads of the same molecule:** high Jaccard, low edit fraction. On the joint plot this is
  the diagonal band running to the lower right.
- **unrelated reads:** Jaccard near 0 and edit fraction near or above the cap. This is the
  large spike at Jaccard 0 and the pile-up at the right edge of the edit-fraction histogram.

A good threshold sits in the gap between the two. Three ways to read it:

1. **The valley.** When the mixture is bimodal, `summary.txt` and the plot (green dotted
   line) mark the lowest point between the two modes. For edit fraction, the valley is a
   *loose* upper bound, because it sits wherever the gap is emptiest, which can be well above
   the edge of the duplicate mode.
2. **The edge of the duplicate mode.** A tighter `seq_edit_frac` is the value that still
   contains nearly all of the low mode: read it off the histogram, or take a high percentile
   of `edit_frac` among pairs with high Jaccard from `pairs.tsv`.
3. **The error rate.** Two reads of one molecule, each with error rate *e*, differ by up to
   about 2*e*. The centre of the low edit-fraction mode is therefore roughly 2*e*, which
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
- A check on synthetic data (RAmpSim, 95% accuracy, 3 × 400 reads) against ground truth:
  the Jaccard valley was 0.108, and Jaccard ≥ 0.10 kept 96% of same-molecule pairs and 0.18%
  of unrelated ones. Any `seq_edit_frac` from 0.25 to 0.35 kept 99.6–100% of same-molecule
  pairs and under 0.4% of unrelated ones.
