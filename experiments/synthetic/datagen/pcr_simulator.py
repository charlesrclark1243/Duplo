"""
Galton-Watson PCR amplification simulator with lineage-faithful (heritable) mutations.
 
Every modeling choice below is traceable to the branching-process literature on PCR:
 
  [GW/efficiency] Per-cycle bifurcating amplification in which each molecule
      replicates with probability p (the reaction "efficiency") while the
      template persists:
          Weiss G. & von Haeseler A. (1995) "Modeling the polymerase chain
          reaction." J. Comput. Biol. 2(1):49-61.
 
  [incomplete-replication] Replication as a Bernoulli(p) event per molecule per
      cycle, i.e. the p < 1 ("incomplete replication") regime:
          Piau D. (2002) "Mutation-replication statistics of polymerase chain
          reactions." J. Comput. Biol. 9(6):831-847.
 
  [heritable-mutation / random-read] Mutations accumulate ALONG each lineage
      (inherited on copy), and a sequenced read is "a randomly chosen sequence
      after n PCR cycles":
          Sun F. (1995) "The polymerase chain reaction and branching processes."
          J. Comput. Biol. 2(1):63-86.
 
  [genealogical-correlation] Because mutations are inherited rather than
      regenerated independently per read, co-amplified molecules SHARE ancestral
      substitutions -- the genealogical structure of the amplified population:
          Weiss G. & von Haeseler A. (1997) "A coalescent approach to the
          polymerase chain reaction." Nucleic Acids Res. 25(15):3082-3087.
 
  [substitution-model] Each point substitution is drawn uniformly among the
      three other bases (the Jukes-Cantor one-parameter model):
          Jukes T.H. & Cantor C.R. (1969) "Evolution of protein molecules."
          In: Mammalian Protein Metabolism, pp. 21-132.
      (For transition/transversion bias, substitute Kimura's two-parameter
      model: Kimura M. (1980) J. Mol. Evol. 16:111-120.)
"""
 
from Bio.SeqIO.FastaIO import SimpleFastaParser
import argparse
import math
import random
from collections import Counter
 
BASES: str = "ACGT"
 
 
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Lineage-faithful Galton-Watson PCR simulator."
    )
    parser.add_argument(
        "-i", "--input", type=str, required=True,
        help="Input FASTA of founder sequences."
    )
    parser.add_argument(
        "-o", "--output", type=str, required=True,
        help="Output FASTA of simulated reads."
    )
    parser.add_argument(
        "-c", "--num-cycles", type=int, default=10,
        help="Number of PCR cycles (default: 10)."
    )
    parser.add_argument(
        "-p", "--probability", type=float, default=0.9,
        help="Per-molecule per-cycle replication probability / efficiency "
             "(default: 0.9). [Weiss & von Haeseler 1995; Piau 2002]"
    )
    parser.add_argument(
        "-e", "--pcr-error-rate", type=float, default=1e-4,
        help="Substitution probability per base per replication event "
             "(default: 1e-4). [Sun 1995]"
    )
    parser.add_argument(
        "-n", "--num-reads", type=int, default=1_000_000,
        help="Number of sequenced reads to draw (default: 1,000,000)."
    )
    parser.add_argument(
        "-s", "--seed", type=int, default=42,
        help="Master random seed (default: 42)."
    )
    return parser.parse_args()
 
 
# Two independent RNG streams per founder. Keeping replication decisions
# (rep) separate from sequence mutations (mut) lets the cheap abundance pass
# and the full sequence pass share an IDENTICAL amplification tree (same rep
# seed -> same topology and pool size), so read allocation stays consistent
# with the realized pool that reads are drawn from.
def rep_rng(seed: int, idx: int) -> random.Random:
    return random.Random(f"{seed}:rep:{idx}")
 
 
def mut_rng(seed: int, idx: int) -> random.Random:
    return random.Random(f"{seed}:mut:{idx}")
 
 
def sample_error_positions(length: int, rate: float, rng: random.Random) -> list[int]:
    """
    Positions hit by a substitution during ONE replication event.
 
    Each base is independently mutated with probability `rate` -- the per-base
    per-replication error process of Sun (1995). Implemented by sampling the
    gaps between successes from the geometric distribution (inverse-CDF), which
    is an exact, O(#mutations) equivalent of an O(length) per-base Bernoulli loop.
    """
    if rate <= 0.0:
        return []
    positions: list[int] = []
    log_q: float = math.log(1.0 - rate)
    i: int = -1
    while True:
        u: float = rng.random()
        if u <= 0.0:  # guard log(0); vanishingly rare
            break
        i += int(math.log(u) / log_q) + 1  # skip >= 0 failures, then a success
        if i >= length:
            break
        positions.append(i)
    return positions
 
 
def substitute(base: str, rng: random.Random) -> str:
    """Jukes-Cantor (1969): replace with one of the three other bases, uniformly."""
    if base not in BASES:  # leave N / ambiguity codes untouched
        return base
    return rng.choice([b for b in BASES if b != base])
 
 
def amplify_lineages(
    founder_seq: str,
    cycles: int,
    p: float,
    error_rate: float,
    replication_rng: random.Random,
    mutation_rng: random.Random | None = None,
    track_sequences: bool = True,
) -> list[tuple[dict[int, str] | None, int]]:
    """
    Realize one founder's amplified population as a Galton-Watson tree.
 
    Each cycle, every molecule present at the start of the cycle replicates with
    probability p [Weiss & von Haeseler 1995; Piau 2002]. The template persists
    unchanged (it is not re-synthesized); the new daughter strand INHERITS the
    parent's accumulated substitutions and adds the errors of this single copy
    event [Sun 1995]. Inheritance is what produces shared ancestral mutations
    among co-amplified molecules [Weiss & von Haeseler 1997].
 
    Returns a list of (mutations, depth) where `mutations` maps position -> base
    relative to the founder (None when track_sequences is False), and `depth` is
    the number of replication events in the molecule's ancestry.
    """
    length: int = len(founder_seq)
    # Pool element: (mutations-relative-to-founder, ancestral replication depth).
    pool: list[tuple[dict[int, str] | None, int]] = [({} if track_sequences else None, 0)]
 
    for _ in range(cycles):
        daughters: list[tuple[dict[int, str] | None, int]] = []
        for mutations, depth in pool:
            if replication_rng.random() < p:  # Bernoulli replication / efficiency
                if track_sequences:
                    child: dict[int, str] = dict(mutations)  # inherit ancestry [Sun 1995]
                    for pos in sample_error_positions(length, error_rate, mutation_rng):
                        current: str = child.get(pos, founder_seq[pos])
                        child[pos] = substitute(current, mutation_rng)  # JC69
                    daughters.append((child, depth + 1))
                else:
                    daughters.append((None, depth + 1))
            # else: molecule survives, unchanged, at the same depth
        pool.extend(daughters)  # templates kept + new daughters added
 
    return pool
 
 
def apply_mutations(founder_seq: str, mutations: dict[int, str]) -> str:
    if not mutations:
        return founder_seq
    seq: list[str] = list(founder_seq)
    for pos, base in mutations.items():
        seq[pos] = base
    return "".join(seq)
 
 
def wrap_fasta(seq: str, width: int = 60) -> str:
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))
 
 
def main() -> None:
    args = parse_args()
    master = random.Random(args.seed)  # drives only the sequencing draws
 
    # ---- read founders ----
    founders: list[tuple[str, str]] = []
    with open(args.input) as fin:
        for title, seq in SimpleFastaParser(fin):
            founders.append((title.split()[0], seq.upper()))
    n_founders: int = len(founders)
 
    # ---- Pass 1: realized amplified abundance per founder ----
    # Branching abundance only depends on replication decisions, so this pass
    # skips sequence work entirely (track_sequences=False) but uses the same
    # rep RNG as Pass 2, fixing each founder's tree size and shape.
    print("Pass 1/2: simulating amplification (abundances)...")
    abundances: list[int] = []
    for idx, (_, seq) in enumerate(founders):
        pool = amplify_lineages(
            seq, args.num_cycles, args.probability, args.pcr_error_rate,
            replication_rng=rep_rng(args.seed, idx),
            track_sequences=False,
        )
        abundances.append(len(pool))
 
    total: int = sum(abundances)
    print(f"  {n_founders:,} founders -> {total:,} amplified molecules")
 
    # ---- allocate reads proportional to abundance ----
    # Sequencing draws molecules from the final amplified pool; choosing each
    # read's founder with weight = abundance, then (below) a uniform molecule
    # within that founder, is exactly "a randomly chosen sequence after n
    # cycles" over the whole population [Sun 1995].
    read_founders = master.choices(range(n_founders), weights=abundances, k=args.num_reads)
    reads_per_founder = Counter(read_founders)
 
    # ---- Pass 2: rebuild each sampled founder's identical pool, draw its reads ----
    print(f"Pass 2/2: sampling {args.num_reads:,} reads...")
    read_id: int = 0
    with open(args.output, "w") as fout:
        for idx, n_reads in reads_per_founder.items():
            seq_id, seq = founders[idx]
            # Same rep seed as Pass 1 -> identical tree (so len(pool) == abundance);
            # mut RNG now realizes the inherited substitutions along each lineage.
            pool = amplify_lineages(
                seq, args.num_cycles, args.probability, args.pcr_error_rate,
                replication_rng=rep_rng(args.seed, idx),
                mutation_rng=mut_rng(args.seed, idx),
                track_sequences=True,
            )
            # Uniform draw of physical molecules (with replacement: one molecule
            # may yield several reads -> sequenced duplicates).
            for mutations, depth in master.choices(pool, k=n_reads):
                read_seq = apply_mutations(seq, mutations)
                fout.write(f">{seq_id}_read{read_id} depth={depth} nmut={len(mutations)}\n")
                fout.write(wrap_fasta(read_seq))
                fout.write("\n")
                read_id += 1
 
    print(f"Wrote {read_id:,} reads to {args.output}")
 
 
if __name__ == "__main__":
    main()