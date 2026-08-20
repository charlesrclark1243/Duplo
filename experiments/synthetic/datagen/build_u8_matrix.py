#!/usr/bin/env python3
"""Convert the precomputed lower-triangular ANI TSV into a dense symmetric uint8 matrix
(ANI*255) held on disk as .npy -- the full 99,656-founder pool, no sampling."""
import os, sys, warnings, numpy as np
warnings.filterwarnings("ignore")
# Data dir, overridable so it matches run_gradient.sh's $U8 / $BASE.
BASE = os.environ.get("DATA_DIR", os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.dirname(os.path.abspath(__file__)))))), "data"))
IDS=f"{BASE}/founder_ani_matrix.tsv.ids"; TSV=f"{BASE}/founder_ani_matrix.tsv"; OUT=f"{BASE}/founder_ani_u8.npy"
n=sum(1 for _ in open(IDS)); print(f"n={n}", file=sys.stderr)
A=np.full((n,n),255,dtype=np.uint8)            # diagonal = 1.0
with open(TSV) as f:
    for i,line in enumerate(f, start=1):       # founder i has i values: ANI(i,0..i-1)
        v=np.fromstring(line, sep='\t', dtype=np.float32)
        u=np.clip(np.rint(v*255.0),0,255).astype(np.uint8)
        m=len(u); A[i,:m]=u; A[:m,i]=u
        if i%10000==0: print(f"  row {i}/{n}", file=sys.stderr)
np.save(OUT, A); print(f"saved {OUT} shape={A.shape} ({A.nbytes/1e9:.1f} GB)", file=sys.stderr)
