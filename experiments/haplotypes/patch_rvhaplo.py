#!/usr/bin/env python3
"""Make an RVHaplo checkout usable: fork -> threads.

Upstream RVHaplo calls mp.set_start_method("fork") at import and hands pysam objects to a
ProcessPoolExecutor. Under fork the child inherits an alignment-file handle it cannot use, and
the executor silently yields nothing: RVHaplo finishes in seconds, writes a header-only
rvhaplo_acgt.txt and an empty rvhaplo_snv.txt, and reports no haplotypes. It looks like "this
sample has no variation" rather than like a failure, which is the dangerous part -- exactly the
result you would misread as deduplication having removed haplotypes.

This replaces the .patch TELSVirus carried for the same purpose. That patch had malformed hunk
headers (declaring 7 old / 8 new lines for a 5/6-line hunk) so `git apply` rejected it as
"corrupt patch at line 20"; upstream invoked it with `|| true`, so the failure was swallowed and
RVHaplo ran unpatched. Editing by pattern instead of by line number is also version-robust: the
line numbers in a patch go stale the moment RVHaplo changes, and it fails the same silent way.

Idempotent: run it as often as you like. Exits non-zero if a file it needs is missing or if,
after editing, any ProcessPoolExecutor or active set_start_method call remains.

SCOPE: by default this applies ONLY the threading change, so RVHaplo is stock upstream apart
from concurrency. Two further guards are opt-in:

  --with-binom-guard   second_binomial calls scipy binomtest with n = the A/C/G/T total at a
                       position, and scipy rejects n = 0. Any column where every covering read
                       carries a DELETION relative to the reference therefore kills the entire
                       accession. This is an upstream bug, not version drift:
                         * RVHaplo pins scipy=1.8.0 in rvhaplo.yaml, and 1.8.0's _binomtest.py
                           has the same `_validate_int(n, 'n', minimum=1)`;
                         * the deprecated binom_test it replaced returns 1.0 for n = 0, exactly
                           what this guard returns;
                         * two_binomial.py ALREADY skips the identical condition during beta
                           estimation (`if sum(mat[site,3:]) == 0: continue`);
                         * first_binomial escapes only because it uses reads_all as n, not the
                           A/C/G/T sum.
                       Measured cost of leaving it off, apr03/bc01 per-reference: 880 of 978
                       attempted accessions crashed here, 848 of them genuine PRRSV references
                       at a median depth of 18,430 reads.

  --with-cmore-guard   when no MCL cluster reaches lar_cluster, hierarchical_cluster.py indexes
                       a 1-D array and raises IndexError where the correct answer is "one
                       haplotype".

--with-guards is shorthand for both.
"""
import argparse
import os
import re
import sys

FORK = re.compile(r'^(\s*)mp\.set_start_method\("fork"\)\s*$', re.M)
POOL = "concurrent.futures.ProcessPoolExecutor"
THREAD = "concurrent.futures.ThreadPoolExecutor"

# two_binomial.py's second test calls scipy's binomtest with n = the total A/C/G/T count at a
# position. scipy requires n >= 1, so any column with no A/C/G/T -- a deletion-only column, or a
# genuine coverage gap -- raises "ValueError: n must be an integer not less than 1" and kills the
# whole run. This is routine on a 15kb reference covered by a few hundred reads: MVDL-PRRSv-289
# (122 reads) has 187 such positions, and 83 of 88 accessions died this way.
#
# The first binomial test already guards the same condition (`if sum(mat[site,3:]) == 0: continue`
# in the beta-estimation loop), so this is upstream's own convention, just not applied here.
# Returning p = 1.0 is the semantically correct skip: p >= threshold means "not an SNV site",
# which is right -- a position with no bases observed cannot be a variant.
BINOM_OLD = """    x_value = obes[1]
    n_value = np.sum(obes)
    p_value = stats.binomtest(x_value,n=n_value,p=beta,alternative='greater').pvalue
    return p_value"""

BINOM_NEW = """    x_value = obes[1]
    n_value = np.sum(obes)
    if n_value < 1:   # patched: no A/C/G/T here (deletion-only column or coverage gap)
        return 1.0    # p >= threshold => not called as an SNV site
    p_value = stats.binomtest(x_value,n=n_value,p=beta,alternative='greater').pvalue
    return p_value"""

# The list comprehension that materialises query_list from bamfile.fetch(). Once it has run the
# handle is no longer needed, and closing it keeps worker threads off a shared pysam object.
FETCH = re.compile(r'^(query_list = \[\(r\.get_aligned_pairs.*\n)', re.M)

# hierarchical_cluster.py splits the MCL clusters into "small" (< lar_cluster) and "large", and
# seeds the hierarchy from the large ones only. When the read graph is sparse -- few SNVs per
# read, so few pairs clear ovlap_read -- MCL returns a handful of two- and three-read clusters
# and NOTHING reaches lar_cluster. c_more is then [], start_end([]) gives np.array([]) which is
# 1-D, and contig_weight's `nod[:, 0]` raises
#
#     IndexError: too many indices for array: array is 1-dimensional, but 2 were indexed
#
# The correct answer in that situation is "one haplotype", not a crash: a population with too
# little linkage to split is a population that has not been shown to be more than one strain.
# Promoting the largest cluster to seed the hierarchy gives exactly that -- the remaining small
# clusters stay in c_less and are assigned to it by the code immediately below, the same path
# every other run takes. On SRR28475757 this is MW051666.1, MT684462.1 and MW183242.1, whose
# graphs collapsed to as few as 4 nodes (3.8-11.0 SNV/kb against reads spanning ~500bp).
#
# `clusters` itself cannot be empty here: rvhaplo.sh exits at its "No enough reads with overlaps"
# check before MCL whenever the read graph has no edges, so this stage only runs on a graph that
# produced at least one cluster.
CMORE_OLD = """### hierarchical clustering
haplo_cluster = hierarchical_clustering(c_more,seq_mat,snv_base,major_base,weight_cluster,depth)"""

CMORE_NEW = """# patched: no cluster reached lar_cluster, so c_more is empty and hierarchical_clustering
# would crash on a 1-D array. Seed from the largest cluster instead -> one haplotype.
if len(c_more) == 0 and len(c_less) > 0:
    largest = max(range(len(c_less)), key=lambda i: len(c_less[i]))
    c_more.append(c_less.pop(largest))

### hierarchical clustering
haplo_cluster = hierarchical_clustering(c_more,seq_mat,snv_base,major_base,weight_cluster,depth)"""


def edit(path, close_bamfile=False, guard_binom=False, guard_cmore=False):
    if not os.path.exists(path):
        sys.exit(f"error: {path} not found -- is this an RVHaplo checkout?")
    with open(path) as fh:
        src = fh.read()
    before = src

    src = FORK.sub(r'\1# mp.set_start_method("fork")  # patched out: breaks pysam under fork', src)
    src = src.replace(POOL, THREAD)
    if close_bamfile and "bamfile.close()" not in src:
        src = FETCH.sub(r'\1bamfile.close()\n', src)
    if guard_binom and BINOM_OLD in src:
        src = src.replace(BINOM_OLD, BINOM_NEW)
    if guard_cmore and CMORE_OLD in src and CMORE_NEW not in src:
        src = src.replace(CMORE_OLD, CMORE_NEW)

    if src == before:
        print(f"  {os.path.basename(path)}: already patched")
        return 0
    with open(path, "w") as fh:
        fh.write(src)
    print(f"  {os.path.basename(path)}: patched")
    return 1


def verify(path, guard_binom=False, guard_cmore=False):
    with open(path) as fh:
        src = fh.read()
    bad = []
    if POOL in src:
        bad.append(f"{src.count(POOL)} ProcessPoolExecutor call(s) remain")
    for m in FORK.finditer(src):
        bad.append("an active set_start_method(\"fork\") remains")
    if guard_binom and BINOM_OLD in src:
        bad.append("second_binomial is still unguarded against n_value == 0")
    if guard_cmore and CMORE_NEW not in src:
        bad.append("hierarchical clustering is still unguarded against an empty c_more")
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rvhaplo-dir", required=True)
    ap.add_argument("--with-binom-guard", action="store_true",
                    help="guard second_binomial against n_value == 0. This is an upstream BUG, "
                         "not a behaviour change: scipy 1.8.0 (RVHaplo's own pin) rejects n=0, "
                         "the deprecated binom_test it replaced returned 1.0 for that case, and "
                         "two_binomial.py already skips the identical condition during beta "
                         "estimation. Without it, one column where every covering read carries a "
                         "deletion kills the whole accession -- 880 of 978 on apr03/bc01.")
    ap.add_argument("--with-cmore-guard", action="store_true",
                    help="guard hierarchical_cluster.py against an empty c_more (IndexError "
                         "where the correct answer is one haplotype).")
    ap.add_argument("--with-guards", action="store_true",
                    help="shorthand for --with-binom-guard --with-cmore-guard.")
    args = ap.parse_args()

    binom = args.with_binom_guard or args.with_guards
    cmore = args.with_cmore_guard or args.with_guards
    # (path, add bamfile.close(), guard second_binomial, guard empty c_more)
    # bamfile.close() is NOT one of the optional guards -- it is part of the threading change,
    # keeping worker threads off a pysam handle that is finished with.
    targets = [(os.path.join(args.rvhaplo_dir, "src", "mcp_read_graph.py"), True, False, False),
               (os.path.join(args.rvhaplo_dir, "src", "two_binomial.py"), False, binom, False),
               (os.path.join(args.rvhaplo_dir, "src", "hierarchical_cluster.py"),
                False, False, cmore)]

    print(f"patching {args.rvhaplo_dir}")
    changed = sum(edit(p, c, g, m) for p, c, g, m in targets)

    problems = []
    for p, _, g, m in targets:
        problems += [f"{os.path.basename(p)}: {b}" for b in verify(p, g, m)]
    if problems:
        sys.exit("error: patch incomplete --\n  " + "\n  ".join(problems))

    print(f"ok: {changed} file(s) modified, fork/ProcessPool use eliminated")


if __name__ == "__main__":
    main()
