# Duplo: Deduplication for Long-Read Bait Capture-Enriched Metagenomics

![Duplo Logo](/assets/duplo.png)

## Table of Contents

1. [What is Duplo?](#what-is-duplo)
2. [How do I use Duplo?](#how-do-i-use-duplo)
3. [How does Duplo work?](#how-does-duplo-work)
4. [How well does Duplo work?](#how-well-does-duplo-work)
5. [Where can I read more about Duplo?](#where-can-i-read-more-about-duplo)
6. [Acknowledgements](#acknowledgements)
7. [References](#references)
8. [License](#license)

## What is Duplo?

Duplo removes PCR duplicates from sequencing reads. It works directly on the reads: it needs no reference genome and no unique molecular identifiers (UMIs), and nothing in the method is specific to a platform, library type or organism, so it can be run on any single-end FASTQ.

It was designed with one use case in mind, long-read sequencing of bait capture-enriched metagenomic libraries, and has been evaluated on Oxford Nanopore reads. Its default thresholds suit reads of roughly 90–99% accuracy; data with very different error profiles may need them adjusted (see [Configure](#configure)).

In that setting, bait capture enrichment makes rare targets, such as viruses or antimicrobial resistance genes, visible in a metagenomic sample, but the PCR amplification that follows creates many copies of each captured molecule. Those duplicates inflate abundance estimates and bias downstream analyses. Existing tools either align reads to a reference and group them by position, which fails for organisms that are missing from or divergent to the reference, or match reads by exact sequence, which fails at nanopore error rates, where no two copies of a molecule are identical.

Duplo instead groups reads by length and sequence similarity, confirms that grouped reads share the same fragment boundaries, and collapses each group of duplicates into a single consensus read. It is:

- **Reference-free**: it applies equally to reads from organisms that are absent from any database, and to every read in the sample, whatever its source.
- **Indel-aware**: reads are compared by edit distance, which tolerates the insertion and deletion errors typical of long reads.
- **Consensus-producing**: each duplicate family becomes one error-corrected read, rather than one arbitrarily chosen copy.

## How do I use Duplo?

### Install

Duplo is a Snakemake workflow that drives a set of C++ binaries. Clone the repository, create the conda environment, and build the binaries inside it:

```bash
git clone --recursive https://github.com/charlesrclark1243/Duplo.git
cd Duplo
conda env create -f workflow/envs/duplo.yaml
conda activate duplo
make -C cpp
```

The environment provides Snakemake, the external tools Duplo calls (SPOA, GNU parallel), the libraries the binaries link against (igraph, libleidenalg, zlib) and the compiler (GCC 14.2.0 or later), so no system compiler is needed. The binaries are written to `cpp/bin/`.

`make -C cpp` also builds dashing2, the sketch prefilter of the similarity step, from the `cpp/vendor/dashing2` submodule: [our fork](https://github.com/charlesrclark1243/dashing2) of dashing2 2.1.20 (tag `v2.1.20-duplo.2`) with two upstream fixes for matrix rows that 2.1.20 can silently drop when run multithreaded ([dnbaker/dashing2](https://github.com/dnbaker/dashing2) commits `0dd3a4e` and `6ef538c`, released in 2.1.21) and libBigWig at the commit 2.1.21 uses, which builds with GCC 14. Duplo runs this copy, `cpp/bin/dashing2`, and stops if it is missing or is not the fork; a dashing2 installed elsewhere is not used. If you cloned without `--recursive`, run `git submodule update --init --recursive` before `make -C cpp`. On clusters whose network times out on GitHub, rerun that command; it resumes the submodules it has not finished. They are built for any x86-64 CPU with SSE4.2, so binaries built on one node of a cluster also run on its other nodes; `make -C cpp ARCH=native` builds for the build machine's CPU instead.

`workflow/envs/duplo.yaml` accepts any version from the tested one up to the next major release. To reproduce the published results exactly, create the environment from the lock file instead (Linux x86-64), which pins every package to the version used for the paper:

```bash
conda create -n duplo --file workflow/envs/duplo.linux-64.pin.txt
```

The workflow's own rule environment is always built from this lock file on Linux x86-64.

### Prepare your reads

Put each sample's reads in its own subdirectory. Duplo concatenates every file in a subdirectory, so a sample may be split across many FASTQ files, as it usually is straight off a nanopore run:

```
reads/
├── sample_A/
│   ├── part_0.fastq.gz
│   └── part_1.fastq.gz
└── sample_B/
    └── part_0.fastq.gz
```

Duplo also needs a FASTA of the barcode or adapter sequences to detect and trim. The ONT Rapid Barcode set is included at `resources/test/RapidBarcode.fasta`, taken from TELSVirus [2].

### Configure

Edit `config/config.yaml`. The essentials are:

| key | meaning |
|---|---|
| `run_id` | name of this run; results go to `<output><run_id>/` |
| `output` | results root (default `results/`) |
| `reads` | directory with one subdirectory per sample, as above |
| `barcodes` | barcode FASTA used for trimming and chimera splitting |
| `crop_len` | bases cropped from each read end when no barcode is found (default 37) |

The defaults of the clustering parameters suit nanopore reads of roughly 90–99% accuracy:

| key | default | meaning |
|---|---|---|
| `length_tol` | 0.05 | maximum length difference between a read and its length bin's mean length, relative to that mean |
| `seq_jaccard_threshold` | 0.10 | minimum k-mer (Jaccard) similarity for two reads to be compared |
| `seq_edit_frac` | 0.30 | maximum edit distance, as a fraction of the longer read, for two reads to be linked; 0.30 means at least 70% identity |
| `endpoint_ani_threshold` | 0.70 | minimum identity of two reads' end anchors for them to stay in one cluster |
| `threads_per_job` | 4 | threads per clustering job; the number of concurrent jobs follows from the cores the profile grants |

Each key is documented in `config/config.yaml` itself.

### Run

Choose a Snakemake profile from `workflow/profiles/` and run from the repository root:

```bash
snakemake --profile workflow/profiles/local      # a workstation, 16 cores
snakemake --profile workflow/profiles/hpc        # a single large node, 64 cores
snakemake --profile workflow/profiles/slurm      # a Slurm cluster, one job per rule
```

The `slurm` profile needs Snakemake 8 or later with the cluster-generic executor plugin (`snakemake-executor-plugin-cluster-generic`). Set the account, partition and e-mail for its jobs through sbatch's environment variables before starting Snakemake, for example `export SBATCH_ACCOUNT=mylab SBATCH_PARTITION=default`. To use a different config file, pass `--configfile path/to/config.yaml`.

To try Duplo on the small test data bundled with the repository, run the local profile with the default config, which points at `resources/test/reads`.

### Outputs

For each sample, in `<output><run_id>/`:

| file | contents |
|---|---|
| `{sample}_dedup.fastq.gz` | the deduplicated reads: one consensus read per duplicate cluster, plus every read that had no duplicate |
| `{sample}_dup_reads.fastq.gz` | every read that a consensus replaced: all members of each duplicate cluster, including the read the consensus is named after (a cluster whose consensus failed keeps that read in the deduplicated file instead) |
| `{sample}_clusters.json` | the duplicate clusters, mapping each cluster ID to its member read IDs; the key `-1` holds reads with no duplicate |
| `{sample}_trimmed.fastq.gz` | the reads after barcode trimming and chimera splitting, before deduplication |
| `{sample}_trimmed.log` | trimming statistics, including the number of chimeric reads split |
| `{sample}_length_bins.json` | the length bins reads were grouped into before comparison, including `non_hq_discarded`, the size of the catch-all bin |
| `{sample}_length_bins.log` | the length-binning log; its `non_hq_discarded: N reads` line reports the same count |

Bins holding a single read are pooled into one catch-all bin so that no read is dropped. Duplo reports its size itself, so no extra script is needed to recover it: read the `non_hq_discarded` entry of `{sample}_length_bins.json`, or the `non_hq_discarded: N reads` line of `{sample}_length_bins.log`. A run that formed no catch-all bin writes no such line, which means zero. Take the minimum and maximum of those per-sample values to get the range across a set of datasets.

Consensus reads are named `{representative_id}_cons{cluster_size}`, so each one records how many reads it replaced. Their quality string is a single value, the mean base quality of the cluster's reads capped at Q40, repeated along the read. Per-rule logs are in `snakemake_logs/` and runtime benchmarks in `snakemake_benchmarks/`.

## How does Duplo work?

![Snakemake rulegraph depicting how Duplo works](/assets/rulegraph.png)

Duplo runs in four stages.

1. **Preprocessing.** Barcodes are found by exact match. A barcode more than 50 bp from both ends of a read marks a ligation junction between two fragments, so the read is split there and each piece is trimmed again. At a read end with a barcode, the read is cut 13 bp past it; at an end without one, `crop_len` bases are cropped. Pieces shorter than 50 bp are dropped.
2. **Similarity clustering.** Duplicates come from the same sheared fragment, so they have nearly the same length. Reads are first sorted and binned by length, each read joining the current bin if its length is within `length_tol` of the bin's mean. Within each bin, dashing2 sketches estimate k-mer similarity cheaply and nominate candidate pairs, and each candidate is aligned with edlib to compute an indel-aware identity (1 − edit distance / length of the longer read). Pairs at or above the identity threshold are linked, and linked reads form a cluster (single linkage). Bins larger than 40,000 reads are shuffled into capped sub-bins so that memory and runtime stay bounded. An iterative merge then reconnects clusters across sub-bins: up to 8 representatives per cluster (highest mean base quality, then longest) are placed in overlapping merge bins and re-clustered, and clusters that share a read are joined. This repeats until the number of clusters changes by at most 0.5% or 5, whichever is larger, for at most 10 rounds.
3. **Endpoint filtering.** Sequence similarity cannot tell apart two different fragments from the same place in a genome, but PCR copies of one fragment also share its exact start and end. For every read in a cluster, Duplo joins its first and last 30 bp into one 60-bp record, on the strand that best matches the cluster's first read. All pairs of records within a cluster are aligned, pairs with identity of at least `endpoint_ani_threshold` are linked, and Leiden community detection (CPM, resolution 0.05) partitions the records. Each cluster is then intersected with the partition, so this step can split clusters but never merge them. Clusters larger than 10,000 reads are split and reconnected by the same iterative merge, for at most 15 rounds. This is a reference-free version of the position check that alignment-based deduplicators rely on.
4. **Consensus.** Each final cluster is collapsed into one read by partial-order alignment with SPOA. Reads with no duplicate pass through unchanged.

The complete method, including every fixed constant, is described in the paper's Methods section.

## How well does Duplo work?

We benchmarked Duplo on simulated long-read bait-capture libraries with known duplicate relationships, against reference-based methods (Picard MarkDuplicates, SAMtools markdup, FastDup) and reference-free methods (TELSVirus, pbmarkdup, FASTX Collapser, CD-HIT-DUP, seqkit rmdup, Clumpify, Dedupe, TrieDedup, Fastq-dupaway), and on real data: three PRRSV serum dilution series and 144 swine oral fluid datasets. In summary (details and numbers in the paper):

- On simulated nanopore datasets, Duplo's duplicate classification F1-scores (0.94–0.98) were comparable to those of the reference-based methods given the complete viral database, and higher than every other method's when the database lacked the genomes the reads came from. Its pairwise classification F1-scores were the highest on nearly all datasets, and far above those of the other reference-free methods.
- On the real data, it preserved PRRSV genome coverage in the serum dilution series and kept 99.9% of virus detections in the oral fluid datasets, while deduplicating a median of 66.7% of their viral reads.
- In groups of three or more reads, its consensus sequences are closer to the original DNA fragment than the reads they replace. Without a reference, they can be searched directly: on the oral fluid datasets they matched viral species absent from the viral database, at about one-eighth of the cost of searching the reads.
- It deduplicated over two million reads in about six hours on a single node.

The benchmark code is in `experiments/`, most folders with their own README:

- `experiments/synthetic/`: simulated datasets with known duplicates, the full-dataset benchmark and the similarity subsets; `datagen/` builds the datasets
- `experiments/degraded_reference/`: the reference-based methods with reduced viral databases
- `experiments/consensus_accuracy/`: consensus sequence identity on the simulated datasets
- `experiments/titrations/`: the serum dilution series
- `experiments/haplotypes/`: per-read metrics, consensus-against-reads identity and size-matched subsampling for the serum dilution series (the folder's haplotype analyses were removed from the paper)
- `experiments/common/`: target selection, abundance profiles, the oral fluid analyses and the supplementary tables
- `tuning/`: the threshold tuning on real data

`slurm/README.md` lists the job that produces each figure, table and supplementary note of the paper, in the order to run them. The parameter sweeps and ablations run on the `ablations` branch. The simulated datasets, with their ground truth, are archived at Zenodo (DOI [10.5281/zenodo.25400109](https://doi.org/10.5281/zenodo.25400109)); the real reads are in BioProject PRJNA1087754, and the PRRSV reference set is in `resources/`.

## Where can I read more about Duplo?

Clark CR, Bravo JE, Noyes NR, Boucher C. *Duplo: Reference-Free Deduplication for Long Reads.* In preparation. Citation metadata are in [`CITATION.cff`](CITATION.cff); the journal reference and DOI will be added on publication.

Duplo is archived at Zenodo under [10.5281/zenodo.25642775](https://doi.org/10.5281/zenodo.25642775), which lists every release (the paper used v1.0.2-fix), and the dashing2 fork it builds under [10.5281/zenodo.25642713](https://doi.org/10.5281/zenodo.25642713).

Duplo builds on the deduplication approach of TELSeq [1] and TELSVirus [2].

## Acknowledgements

This work was supported by the National Institute of Allergy and Infectious Diseases of the National Institutes of Health under award number R01AI173928. The content is solely the responsibility of the authors and does not necessarily represent the official views of the National Institutes of Health. The authors acknowledge University of Florida Research Computing for providing computational resources (HiPerGator) that contributed to the results reported here.

## References

1. Slizovskiy IB, et al. Target-enriched long-read sequencing (TELSeq) contextualizes antimicrobial resistance genes in metagenomes. *Microbiome*. 2022.
2. Meneguzzi M, et al. Enriched long-read sequencing of co-circulating viruses in complex samples. *Molecular Biology and Evolution*. 2025. doi:10.1093/molbev/msaf261.
3. Baker DN, Langmead B. Genomic sketching with multiplicities and locality-sensitive hashing using Dashing 2. *Genome Research*. 2023.
4. Šošić M, Šikić M. Edlib: a C/C++ library for fast, exact sequence alignment using edit distance. *Bioinformatics*. 2017.
5. Vaser R, Sović I, Nagarajan N, Šikić M. Fast and accurate de novo genome assembly from long uncorrected reads. *Genome Research*. 2017. (SPOA)
6. Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*. 2019.
7. Mölder F, et al. Sustainable data analysis with Snakemake. *F1000Research*. 2021.
8. Tange O. GNU Parallel. 2011.

## License

Duplo is released under the GNU General Public License v3.0; see [LICENSE.md](LICENSE.md).
