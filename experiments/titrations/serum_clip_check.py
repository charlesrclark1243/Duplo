#!/usr/bin/env python3
"""Why do serum reads score ~0.74 under 1 - normalized edit distance but ~0.89 under BLAST identity?

BLAST identity skips soft-clipped read ends; 1 - NED (edlib infix alignment of the whole read to
MN073106.1) counts them. This script measures, for every read (or consensus) with a primary
alignment to the reference, how much of it minimap2 clipped, and writes the clipped end segments
(>= --min-seg bp) to a FASTA so they can be classified (barcode remnant, swine, other virus, other
part of PRRSV = chimera, or unmapped).

Per-read TSV columns: name, length, clip_left, clip_right, aligned_frac, has_supplementary,
blast_identity, ned_identity (1 - NED, edlib HW on the full primary SEQ).
Barcode check: each clipped segment is searched (edlib HW) for every barcode in --barcodes and
its reverse complement; a hit is an edit distance <= 20% of the barcode length.

  serum_clip_check.py --sam m.sam --ref MN073106.1.fna --barcodes RapidBarcode.fasta \
      --tsv reads.tsv --segments clipped.fa --threads 16
"""
import argparse
from multiprocessing import Pool

import edlib
import pysam

_REF = None
_BC = None
_RC = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(_RC)[::-1]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def _init(ref, bcs):
    global _REF, _BC
    _REF, _BC = ref, bcs


def _work(item):
    name, seq, cl, cr, cols, nm, sa, segs = item
    ed = edlib.align(seq, _REF, mode="HW", task="distance")["editDistance"]
    ned = max(0.0, 1.0 - ed / len(seq))
    blast = 1.0 - nm / cols if cols else float("nan")
    hits = []
    for side, s in segs:
        hit = 0
        for b in _BC:
            k = int(0.2 * len(b))
            # edlib returns -1 when the distance exceeds k
            if (edlib.align(b, s, mode="HW", task="distance", k=k)["editDistance"] != -1
                    or edlib.align(rc(b), s, mode="HW", task="distance", k=k)["editDistance"] != -1):
                hit = 1
                break
        hits.append((side, len(s), hit))
    return name, len(seq), cl, cr, (len(seq) - cl - cr) / len(seq), sa, blast, ned, hits


def records(path, min_seg, segout):
    with pysam.AlignmentFile(path, "r") as sam:
        for r in sam:
            if r.is_unmapped or r.is_secondary or r.is_supplementary or not r.query_sequence:
                continue
            ct = r.cigartuples
            cl = ct[0][1] if ct[0][0] == 4 else 0
            cr = ct[-1][1] if ct[-1][0] == 4 else 0
            cols = sum(n for op, n in ct if op in (0, 1, 2, 7, 8))
            seq = r.query_sequence.upper()
            segs = []
            if cl >= min_seg:
                segs.append(("L", seq[:cl]))
            if cr >= min_seg:
                segs.append(("R", seq[len(seq) - cr:]))
            for side, s in segs:
                segout.write(f">{r.query_name}_{side}\n{s}\n")
            yield (r.query_name, seq, cl, cr, cols, r.get_tag("NM") if r.has_tag("NM") else 0,
                   int(r.has_tag("SA")), segs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sam", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--barcodes", required=True)
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--segments", required=True)
    ap.add_argument("--min-seg", type=int, default=50)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    ref = "".join(read_fasta(a.ref).values())
    bcs = list(read_fasta(a.barcodes).values())
    with open(a.segments, "w") as segout, open(a.tsv, "w") as o, \
            Pool(a.threads, initializer=_init, initargs=(ref, bcs)) as pool:
        o.write("name\tlength\tclip_left\tclip_right\taligned_frac\thas_supplementary\tblast_identity\t"
                "ned_identity\tseg_left_len\tseg_left_barcode\tseg_right_len\tseg_right_barcode\n")
        for name, ln, cl, cr, af, sa, bl, ned, hits in pool.imap(_work, records(a.sam, a.min_seg, segout), chunksize=500):
            h = {side: (n, b) for side, n, b in hits}
            l = h.get("L", ("", "")); r = h.get("R", ("", ""))
            o.write(f"{name}\t{ln}\t{cl}\t{cr}\t{af:.4f}\t{sa}\t{bl:.5f}\t{ned:.5f}\t{l[0]}\t{l[1]}\t{r[0]}\t{r[1]}\n")


if __name__ == "__main__":
    main()
