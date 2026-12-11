#!/usr/bin/env python3
"""Convert each baseline deduplicator's native output into the two artifacts score_full_1m.py
already reads: {prefix}_clusters.json (partition) and {prefix}_dups.txt (removed read IDs).

Why this exists
---------------
The baselines disagree about what they emit. Four report their grouping natively; the rest
only hand back the surviving reads, which is enough for read-level scoring but not pair-level.
For those, the partition is RECONSTRUCTED by grouping input reads on exact sequence identity --
which is precisely the criterion those tools use -- and then VERIFIED: the reconstruction's
implied removal set must equal the set the tool actually removed, read for read. If it does not
match, no clusters.json is written and the tool scores read-level only rather than being given
a partition it did not produce.

  native partition   : cd-hit-dup (.clstr), seqkit (-D), triededup (uniq2dup),
                       pbmarkdup (DUPLICATE=<representative> in the read name)
  reconstruct+verify : fastx, fastq-dupaway
  native partition   : clumpify when run with printduplicates=t (--pairs); without it,
                       read-level only

Reconstruction is applied ONLY where grouping by identical sequence is the tool's DOCUMENTED
criterion: FASTX Collapser "collapses identical sequences ... maintaining reads counts"
(FASTX-Toolkit docs), and fastq-dupaway's `tight` mode "compare sequences directly, sequences of
different lengths are considered different" (its own --help).

It is NOT applied to clumpify, whose documented criterion is a substitution budget (subs=N)
rather than identity. Grouping by identical sequence would report a partition it never produced,
so it is scored read-level only with pair-level left n/a.

Sequences are compared by 128-bit blake2b digest, not by storing the sequence, so a 1M-read
722bp dataset costs ~16 MB of keys instead of ~1 GB.
"""
import argparse
import gzip
import hashlib
import json
import os
import sys
from collections import OrderedDict, defaultdict


def _open(p):
    """Open text, gzipped or not, decided by the MAGIC BYTES rather than the extension.

    pbmarkdup requires an output name ending .fq.gz but writes it uncompressed, so trusting the
    suffix raises "not in gzip format" on a file that is perfectly readable.
    """
    with open(p, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(p, "rt") if magic == b"\x1f\x8b" else open(p)


def digest(seq):
    return hashlib.blake2b(seq.encode(), digest_size=16).digest()


def read_fastq(path):
    """Yield (read_id, sequence). read_id is the name up to the first whitespace."""
    with _open(path) as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().rstrip("\n")
            f.readline()
            f.readline()
            yield h[1:].split()[0], s


def read_ids_any(path):
    """Read IDs from a FASTA or FASTQ file (survivor sets come back in either)."""
    ids = set()
    with _open(path) as f:
        for ln in f:
            if ln[0] == ">":
                ids.add(ln[1:].split()[0])
            elif ln[0] == "@":
                ids.add(ln[1:].split()[0])
                f.readline(); f.readline(); f.readline()
    return ids


# --------------------------------------------------------------------------------------
# native-partition parsers
# --------------------------------------------------------------------------------------
def parse_cdhit_clstr(path):
    """CD-HIT .clstr: '>Cluster N' headers, members '<i> <len>nt, >id... *' ('*' = rep)."""
    clusters, cur, rep = [], [], None
    with open(path) as f:
        for ln in f:
            if ln.startswith(">Cluster"):
                if cur:
                    clusters.append((rep, cur))
                cur, rep = [], None
                continue
            if ">" not in ln:
                continue
            rid = ln.split(">", 1)[1].split("...")[0].split()[0]
            cur.append(rid)
            if ln.rstrip().endswith("*"):
                rep = rid
    if cur:
        clusters.append((rep, cur))
    return clusters


def parse_seqkit_dupnum(path):
    """seqkit -D: '<count>\\t<id1>, <id2>, ...' one line per duplicated sequence."""
    clusters = []
    with open(path) as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            parts = ln.split("\t", 1)
            if len(parts) != 2:
                continue
            ids = [x.strip().split()[0] for x in parts[1].split(",") if x.strip()]
            if len(ids) >= 2:
                clusters.append((ids[0], ids))
    return clusters


def parse_pbmarkdup(path):
    """pbmarkdup's marked output, where each duplicate names its representative in the header:

        @<read id> du:Z:<representative read id> ds:i:<molecule count>

    du:Z: is the documented "representative read name" tag and ds:i: the molecule count; the
    released tool writes them into FASTQ headers as well as BAM. Some versions/formats spell the
    same thing as DUPLICATE=<rep> DS=<count>, so both are accepted.

    Only duplicates carry the tag and it never points at the read's own id, so the mapping is
    unambiguous: a tagged read was removed and belongs to the cluster of the read it names. That
    is a native partition -- no reconstruction, and nothing inferred about pbmarkdup's criterion.
    """
    reps, removed = OrderedDict(), set()
    with _open(path) as f:
        while True:
            h = f.readline()
            if not h:
                break
            f.readline(); f.readline(); f.readline()      # seq, +, qual
            fields = h[1:].rstrip("\n").split()
            if not fields:
                continue
            rid = fields[0]
            rep = None
            for t in fields[1:]:
                if t.startswith("du:Z:"):
                    rep = t[5:]; break
                if t.startswith("DUPLICATE="):
                    rep = t.split("=", 1)[1]; break
            if rep is None or rep == rid:
                continue
            removed.add(rid)
            reps.setdefault(rep, [rep]).append(rid)
    clusters = [(r, m) for r, m in reps.items() if len(m) >= 2]
    return clusters, removed


def parse_triededup_uniq2dup(path):
    """TrieDedup uniq2dup: 5-column TSV, one row per retained read.

        uniq_readID <TAB> uniq_seq <TAB> count <TAB> orig_readIDs(,) <TAB> orig_seqs(,)

    Column 4 lists every input read mapped to that representative, including the reads
    TrieDedup drops as exact matches before the trie runs -- verified on a 1,000-read sample
    where the column-4 IDs covered all 1,000 inputs with none missing. So this is a complete
    partition and needs no reconstruction. `count` is cross-checked against the ID list.
    """
    clusters = []
    with open(path) as f:
        for lineno, ln in enumerate(f, 1):
            ln = ln.rstrip("\n")
            if not ln or ln.startswith("#"):
                continue
            fields = ln.split("\t")
            if len(fields) < 4:
                sys.exit(f"ERROR: {path}:{lineno} has {len(fields)} columns, expected 5. "
                         f"TrieDedup's uniq2dup format may have changed.")
            rep = fields[0].split()[0]
            ids = [x.strip().split()[0] for x in fields[3].split(",") if x.strip()]
            try:
                declared = int(fields[2])
                if declared != len(ids):
                    sys.exit(f"ERROR: {path}:{lineno} declares count={declared} but lists "
                             f"{len(ids)} read IDs")
            except ValueError:
                pass
            ordered = [rep] + [x for x in ids if x != rep]
            clusters.append((rep, ordered))
    return clusters


# --------------------------------------------------------------------------------------
# reconstruct + verify
# --------------------------------------------------------------------------------------
def reconstruct_by_sequence(reads_path, survivors):
    """Group input reads by exact sequence. Returns (clusters, implied_removed).

    Within a group the surviving read is used as representative when exactly one survived,
    which is what every exact-match deduplicator here does (keep one copy, drop the rest).
    """
    groups = defaultdict(list)
    for rid, seq in read_fastq(reads_path):
        groups[digest(seq)].append(rid)
    clusters, implied = [], set()
    for members in groups.values():
        if len(members) < 2:
            continue
        kept = [m for m in members if m in survivors]
        dropped = [m for m in members if m not in survivors]
        if not dropped:
            continue                      # tool merged nothing here
        rep = kept[0] if kept else members[0]
        # Only the representative and the reads actually removed form a cluster. When a tool
        # leaves TWO survivors in a group of identical sequences it did not merge them, so
        # crediting it with the whole group would inflate its pair-level recall for a merge it
        # never made; the extra survivors stay singletons.
        clusters.append((rep, [rep] + [m for m in dropped if m != rep]))
        implied.update(dropped)
    return clusters, implied


def all_read_ids(reads_path):
    return [rid for rid, _ in read_fastq(reads_path)]


# --------------------------------------------------------------------------------------
def parse_clumpify_pairs(path, removed):
    """Clumpify's own groups, from the matches it prints with printduplicates=t (added 2026-12-07).

    For every match Clumpify accepts (Clump.java, removeDuplicates_inner) it prints both reads as FASTA,
    one after the other, then discards one of them. A discarded read is never compared again, so each
    discarded read appears in exactly one match, to a read still kept at that moment: the matches are the
    edges of trees, one per group, each holding exactly one read that Clumpify keeps. All three properties
    are checked against `removed` (the reads marked " duplicate"); any violation is an error.
    Clumpify must run with threads=1, or matches printed by different threads can interleave.
    """
    parent, pending, n = {}, None, 0

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    with _open(path) as f:
        for ln in f:
            if ln[0] != ">":
                continue
            rid = ln[1:].split()[0]
            parent.setdefault(rid, rid)
            if pending is None:
                pending = rid
                continue
            a, b, pending = find(pending), find(rid), None
            if a == b:
                sys.exit(f"ERROR: clumpify match {n} joins two reads already in one group ({rid})")
            parent[b] = a
            n += 1
    if pending is not None:
        sys.exit("ERROR: odd number of reads in the clumpify match list")
    if n != len(removed):
        sys.exit(f"ERROR: {n} clumpify matches but {len(removed)} reads marked duplicate")
    if not removed <= parent.keys():
        sys.exit("ERROR: some reads clumpify marked duplicate are in no match")
    groups = defaultdict(list)
    for r in parent:
        groups[find(r)].append(r)
    clusters = []
    for mem in groups.values():
        kept = [r for r in mem if r not in removed]
        if len(kept) != 1:
            sys.exit(f"ERROR: a clumpify group of {len(mem)} has {len(kept)} kept reads, expected 1")
        clusters.append((kept[0], kept + [r for r in mem if r in removed]))
    return clusters


def write_outputs(prefix, clusters, removed, note):
    """clusters: list of (rep, [members]) with members[0] == rep. removed: set of IDs."""
    with open(prefix + "_dups.txt", "w") as f:
        for r in sorted(removed):
            f.write(r + "\n")
    if clusters is not None:
        d = OrderedDict((str(i), m) for i, (_, m) in enumerate(clusters) if len(m) >= 2)
        with open(prefix + "_clusters.json", "w") as f:
            json.dump(d, f)
        ncl = len(d)
    else:
        # leave no clusters.json: the scorer then reports pair-level as n/a for this tool
        p = prefix + "_clusters.json"
        if os.path.exists(p):
            os.remove(p)
        ncl = None
    print(f"  removed={len(removed)}  clusters={ncl if ncl is not None else 'n/a'}  {note}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tool", required=True,
                    choices=["fastx", "cdhitdup", "seqkit", "clumpify", "dupaway",
                             "triededup", "pbmarkdup", "dedupe"])
    ap.add_argument("--reads", required=True, help="the input FASTQ the tool was run on")
    ap.add_argument("--survivors", default="", help="tool's deduplicated FASTQ/FASTA output")
    ap.add_argument("--native", default="", help="tool's native grouping file (.clstr / -D / uniq2dup)")
    ap.add_argument("--marked", default="", help="clumpify output with duplicates name-marked")
    ap.add_argument("--dupes", default="", help="dedupe.sh outd= file (with --marked = its out= file)")
    ap.add_argument("--pairs", default="", help="clumpify stdout with printduplicates=t threads=1 (its groups)")
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()

    print(f"[{args.tool}] adapting -> {args.out_prefix}_{{clusters.json,dups.txt}}")

    # ---- pbmarkdup: representative named in each duplicate's read name ------------------
    if args.tool == "pbmarkdup":
        if not os.path.exists(args.marked):
            sys.exit(f"ERROR: --marked {args.marked} not found")
        clusters, removed = parse_pbmarkdup(args.marked)
        write_outputs(args.out_prefix, clusters, removed, "native grouping")
        return

    # ---- tools that report their own grouping -----------------------------------------
    if args.tool in ("cdhitdup", "seqkit", "triededup"):
        parser = {"cdhitdup": parse_cdhit_clstr,
                  "seqkit": parse_seqkit_dupnum,
                  "triededup": parse_triededup_uniq2dup}[args.tool]
        if not os.path.exists(args.native):
            sys.exit(f"ERROR: --native {args.native} not found")
        clusters = [(rep, mem) for rep, mem in parser(args.native) if len(mem) >= 2]
        removed = {m for rep, mem in clusters for m in mem if m != rep}
        write_outputs(args.out_prefix, clusters, removed, "native grouping")
        return

    # ---- BBTools dedupe.sh with mergenames=t (added 2026-12-10) -------------------------
    # When a read absorbs another (exact match or containment), Dedupe.java addDupe appends the absorbed
    # read's name to the absorber's: primary.id += '>' + r.id. Kept reads are written to out= (--marked),
    # absorbed ones to outd= (--dupes) with the names they had absorbed by then. Each record is an edge set
    # first -> rest; their union over both files is the grouping. Every input read must head exactly one
    # record. Links can be lost when a read absorbs another after being absorbed itself (multithreaded run);
    # such a read still heads a record in outd=, so duplicate calls are unaffected; lost links are counted.
    if args.tool == "dedupe":
        parent, heads, n_rec, lost = {}, set(), 0, 0

        def find(x):
            parent.setdefault(x, x)
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        absorbed_any, kept, removed = set(), set(), set()
        for path, is_kept in ((args.marked, True), (args.dupes, False)):
            with _open(path) as f:
                for ln in f:
                    if ln[0] not in "@>":
                        continue
                    ids = [x.split()[0] for x in ln[1:].rstrip("\n").split(">") if x.strip()]
                    if ln[0] == "@":
                        f.readline(); f.readline(); f.readline()
                    h = ids[0]
                    if h in heads:
                        sys.exit(f"ERROR: dedupe read {h} heads two records")
                    heads.add(h); n_rec += 1
                    (kept if is_kept else removed).add(h)
                    for x in ids[1:]:
                        absorbed_any.add(h)
                        parent[find(x)] = find(h)
                    find(h)
        n_in = sum(1 for i, _ in enumerate(_open(args.reads)) if i % 4 == 0)
        if n_rec != n_in:
            sys.exit(f"ERROR: dedupe records {n_rec}, input reads {n_in}")
        groups = defaultdict(list)
        for x in heads:
            groups[find(x)].append(x)
        clusters = [(sorted(m, key=lambda r: r not in kept)[0], m) for m in groups.values() if len(m) >= 2]
        in_group = {x for _, m in clusters for x in m}
        lost = len(removed - in_group)
        # A removed read that lost its link is still a duplicate call; it is listed in <prefix>_unlinked.txt
        # for the scorer and contributes no pair.
        write_outputs(args.out_prefix, clusters, removed,
                      f"native grouping (mergenames); {lost} removed reads with no recorded absorber")
        if lost:
            with open(args.out_prefix + "_unlinked.txt", "w") as f:
                f.write("\n".join(sorted(removed - in_group)) + "\n")
        return

    # ---- clumpify marks duplicates in the read name -----------------------------------
    if args.tool == "clumpify":
        if not os.path.exists(args.marked):
            sys.exit(f"ERROR: --marked {args.marked} not found")
        removed = set()
        with _open(args.marked) as f:
            for ln in f:
                if ln[0] == "@":
                    if ln.rstrip("\n").endswith(" duplicate"):
                        removed.add(ln[1:].split()[0])
                    f.readline(); f.readline(); f.readline()
        if args.pairs:
            write_outputs(args.out_prefix, parse_clumpify_pairs(args.pairs, removed), removed, "native grouping")
            return
        # Read-level only, as the module docstring says: no exact-sequence reconstruction.
        # Running it anyway "verified" whenever removals happened to match identity (always at
        # subs=0, and trivially when nothing was removed), so pair rows came and went by setting.
        write_outputs(args.out_prefix, None, removed, "read-level only (pair-level n/a)")
        return
    else:
        # ---- survivor-set tools: fastx, dupaway ----------------------------------------
        if not os.path.exists(args.survivors):
            sys.exit(f"ERROR: --survivors {args.survivors} not found")
        if args.tool == "fastx":
            # fastx_collapser rewrites headers as '>N-count', discarding read IDs entirely,
            # so survivors cannot be read back by name -- they are recovered by sequence.
            kept_seqs = set()
            with _open(args.survivors) as f:
                seq = []
                for ln in f:
                    if ln[0] == ">":
                        if seq:
                            kept_seqs.add(digest("".join(seq))); seq = []
                    else:
                        seq.append(ln.strip())
                if seq:
                    kept_seqs.add(digest("".join(seq)))
            survivors, seen = set(), set()
            for rid, s in read_fastq(args.reads):
                h = digest(s)
                if h in kept_seqs and h not in seen:
                    seen.add(h); survivors.add(rid)
        else:
            survivors = read_ids_any(args.survivors)
        removed = set(all_read_ids(args.reads)) - survivors

    clusters, implied = reconstruct_by_sequence(args.reads, survivors)
    if implied == removed:
        write_outputs(args.out_prefix, clusters, removed,
                      f"reconstructed by exact sequence, VERIFIED ({len(removed)} removals match)")
    else:
        only_tool = len(removed - implied)
        only_recon = len(implied - removed)
        write_outputs(args.out_prefix, None, removed,
                      f"VERIFY FAILED (tool-only={only_tool}, recon-only={only_recon}) "
                      f"-> pair-level reported as n/a")


if __name__ == "__main__":
    main()
