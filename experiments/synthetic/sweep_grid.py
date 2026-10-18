#!/usr/bin/env python3
"""
Driver for the founder-similarity sweep (GENERATE-ONLY).

Grid = x  x  y  x  seed. For each (x, y, seed) it selects x founders whose pairwise
similarity is all <= y (CEILING y) with parent_select.greedy_clique(seed) -- so no
founder-pair exceeds y (no near-duplicate founders) and different seeds give
different valid sets (variance replicates). Extracts each accuracy's progeny, and
generates D2C + BLAT configs and Picard/samtools commands. Runs NO pipelines; writes
RUNLIST.tsv for run_batches.py.  (--select-only stops after grid.tsv for a cheap
feasibility check, since low y x large x may not reach x mutually-<=y founders.)

Layout per combo `x{X}_y{Y}_s{S}` under --out-root:
  {label}/reads/{acc090,acc095,acc099}/reads.fq.gz   <- pipeline samples
  {label}/truth/{acc090,acc095,acc099}.truth.tsv      <- for scoring
  {label}/selected_founders.txt
Configs -> {out-root}/configs/sweep_{label}.yaml (D2C) and sweep_blat_{label}.yaml.

  python3 sweep_founder_grid.py --founders founders.fa --founder-tsv founders.tsv \
    --data-root .../Synth_rampsim_v2 --size-truth .../acc090/truth.tsv \
    --out-root .../Synth_sweep --seeds 10 --procs 16
"""
import argparse, os, sys, gzip, glob, time, random
from multiprocessing import Pool
import numpy as np
import parent_select as fs

# y = target MEAN pairwise ANI, placed at mean + k*sd of the TELSEQ pairwise ANI distribution;
# the mean and sd are computed from the beam matrix in main(), not hard-coded.
DEFAULT_XS = [5, 10, 25, 100]
DEFAULT_KS = [-1, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 0.75, 1]   # confined grid (mean +- {.25,.5,.75,1}sd)
N_SUB = 8000                      # founder subsample size for the beam ANI matrix
EXTRACT_CHUNK = 150               # combos per extraction pass (bounds open files)

# Duplo's whole config surface. Everything the old TELSVirus sweep also wrote --
# k_reps, overlap_factor, convergence_tolerance, anchor_len/resolution, clustering_method,
# min_length_cluster_size, target_kmers -- is now hard-coded in the workflow, so it no longer
# belongs in a generated config.
DUPLO_PARAMS = {
    "output": '"results/rampsim_synth/"',
    "barcodes": None,          # filled from BARCODES env / --barcodes (repo's resources/test)
    "crop_len": "37",
    "cpp_bin_dir": '"cpp/bin"',
    "length_tol": "0.09",
    "seq_jaccard_threshold": "0.15",
    "seq_kmer_size": "15",
    "seq_max_bin_size": "40000",
    "seq_max_iterations": "10",
    # 0.70: see sample_chain.py. 0.5 only ever "worked" because an older binary clamped the
    # edit budget to a flat 0.30, pinning the effective threshold at 0.70 regardless.
    "endpoint_ani_threshold": "0.7",
    "endpoint_max_bin_size": "10000",
    "endpoint_max_iterations": "15",
    "threads_per_job": "4",
    "run_visualization": "false",
    "max_msas": "25",
}

# The BLAT baseline runs the TELSVirus main-branch pipeline, which needs its own config surface.
# The similarity key is `similarity_threshold`; older main spelled it `silimarity_threshold`, and
# since TELSVirus loads its own config/config.yaml first, the old spelling would now be ignored in
# favour of the repo default. blat_fast_map pins the -fastMap BLAT has always used.
BLAT_PARAMS = {
    "email": '""',
    "output": '"results/rampsim_synth/"',
    "host_organism": '"Sus Scrofa"',
    "host_genome": '""',
    "viral_genomes": None,     # filled from VIRAL_REF
    "strain_db": None,         # filled from STRAIN_DB
    "barcodes": None,
    "crop_len": "37",
    "sftclp_cutoff": "0.5",
    "blat_fast_map": "true",
}
BLAT_SIMILARITY = "0.90"       # TELSVirus's default; apply_setting() overrides it

_HERE = os.path.dirname(os.path.abspath(__file__))
_DUPLO = os.path.dirname(os.path.dirname(_HERE))
MARKDUP_SH = os.path.join(_HERE, "markdup.sh")
BARCODES = os.environ.get("BARCODES", os.path.join(_DUPLO, "resources/test/RapidBarcode.fasta"))
# markdup aligns to a reference to get coordinates, and the BLAT baseline needs the viral panel
# + strain table. Both live in the TELSVirus clone (TELSVIRUS_REPO).
_TV = os.environ.get("TELSVIRUS_REPO", "")
VIRAL_REF = os.environ.get(
    "VIRAL_REF", os.path.join(_TV, "resources/test/allvirusgenomes_poly-a_removed_hand_edit.fasta")
    if _TV else "")
STRAIN_DB = os.environ.get("STRAIN_DB", os.path.join(_TV, "resources/test/strain_db.tsv") if _TV else "")

# Per-accuracy ANI floor, no longer used. Retained only so callers that still set it do not break; Duplo has no ANI knob on the
# similarity-clustering path (dashing2 Jaccard is the edge score).
ANI_BY_ACC = {}
# Optional per-accuracy overrides for length_tol / jaccard (empty = use the global DUPLO_PARAMS
# value for every accuracy). apply_setting() clears them: the benchmarks use one value for all.
LENGTH_TOL_BY_ACC = {}
JACCARD_BY_ACC = {}
# Generic per-accuracy overrides: {acc: {config_key: value}}. Applied last, so it can set any
# key (e.g. the anchor-split parameters, whose optimum moves with the error rate because a
# k-mer only survives when all k of its bases are correct).
EXTRA_BY_ACC = {}


def apply_setting(name):
    """Set every Duplo and TLS-BLAT parameter from a settings.tsv setting (loose/moderate/strict).

    The same values then apply at every accuracy: the per-accuracy override tables are cleared,
    so nothing can quietly re-introduce accuracy-specific values on top of the setting.
    """
    global BLAT_SIMILARITY, LENGTH_TOL_BY_ACC, JACCARD_BY_ACC, EXTRA_BY_ACC
    import settings
    st = settings.get_setting(name)
    DUPLO_PARAMS.update({
        "length_tol": st["length_tol"],
        "seq_jaccard_threshold": st["seq_jaccard_threshold"],
        "seq_edit_frac": st["seq_edit_frac"],
        "endpoint_ani_threshold": st["endpoint_ani_threshold"],
    })
    BLAT_SIMILARITY = st["blat_similarity"]
    LENGTH_TOL_BY_ACC, JACCARD_BY_ACC, EXTRA_BY_ACC = {}, {}, {}
    return st


def acc_dirs(data_root):
    return [os.path.basename(d) for d in sorted(glob.glob(os.path.join(data_root, "acc0*")))]


def extract_chunk(data_root, combos, out_root, accs):
    """One pass per accuracy over the reads/truth, routing to this chunk's combos."""
    f2c = {}
    for ci, c in enumerate(combos):
        for f in c["founders"]:
            f2c.setdefault(f, []).append(ci)
    for acc in accs:
        truth = os.path.join(data_root, acc, "truth.tsv")
        reads = os.path.join(data_root, acc, "dedup.fq.gz")
        for c in combos:
            os.makedirs(os.path.join(out_root, c["label"], "reads", acc), exist_ok=True)
            os.makedirs(os.path.join(out_root, c["label"], "truth"), exist_ok=True)
        keep = [set() for _ in combos]
        tw = [open(os.path.join(out_root, c["label"], "truth", f"{acc}.truth.tsv"), "w") for c in combos]
        with open(truth) as f:
            hdr = f.readline()
            for w in tw: w.write(hdr)
            cols = hdr.rstrip("\n").split("\t"); ri, di = cols.index("read_id"), cols.index("dup_family")
            for ln in f:
                cc = ln.rstrip("\n").split("\t")
                for ci in f2c.get(cc[di], ()):
                    tw[ci].write(ln); keep[ci].add(cc[ri])
        for w in tw: w.close()
        rid2c = {}
        for ci in range(len(combos)):
            for rid in keep[ci]:
                rid2c.setdefault(rid, []).append(ci)
        rw = [gzip.open(os.path.join(out_root, c["label"], "reads", acc, "reads.fq.gz"), "wt") for c in combos]
        with gzip.open(reads, "rt") as fh:
            while True:
                h = fh.readline()
                if not h: break
                s = fh.readline(); p = fh.readline(); q = fh.readline()
                for ci in rid2c.get(h[1:].split()[0], ()):
                    w = rw[ci]; w.write(h); w.write(s); w.write(p); w.write(q)
        for w in rw: w.close()


def extract_all(data_root, combos, out_root, accs):
    for i in range(0, len(combos), EXTRACT_CHUNK):
        chunk = combos[i:i + EXTRACT_CHUNK]
        extract_chunk(data_root, chunk, out_root, accs)
        print(f"  extracted combos {i}-{i+len(chunk)-1}", file=sys.stderr)


def write_config(path, extra):
    with open(path, "w") as f:
        for k, v in extra.items():
            f.write(f"{k}: {v}\n")


def write_configs_and_runlist(combos, args, accs, setting=None):
    """Emit one Duplo config per (cell, accuracy), one BLAT config per cell, and the RUNLIST.

    With a setting, every name carries it -- configs/<setting>/, RUNLIST_<setting>.tsv and the
    run ids sweep_<setting>_<label> / sweep_blat_<setting>_<label> -- so settings never share an
    output. Picard/samtools/FastDup have no setting-dependent parameter, so their rows are written
    for moderate only.
    """
    tag = f"{setting}_" if setting else ""
    cfgdir = os.path.abspath(os.path.join(args.out_root, "configs", setting or ""))
    os.makedirs(cfgdir, exist_ok=True)
    runlist = os.path.join(args.out_root, f"RUNLIST_{setting}.tsv" if setting else "RUNLIST.tsv")
    blat_repo = os.environ.get("TELSVIRUS_REPO", "")
    with open(runlist, "w") as rl:
        rl.write("label\tx\ty\tseed\tachieved\ttool\tcommand\n")
        for c in combos:
            lbl = c["label"]
            reads_abs = os.path.abspath(os.path.join(args.out_root, lbl, "reads"))
            row = lambda tool, cmd: rl.write(
                f"{lbl}\t{c['x']}\t{c['y']:.3f}\t{c['seed']}\t{c['achieved']}\t{tool}\t{cmd}\n")

            # Duplo: one config + one snakemake target per accuracy. reads/ holds all three
            # acc samples; targeting a single {acc}_clusters.json builds only that sample, so
            # its config's thresholds govern it alone.
            for a in accs:
                cfg = dict(DUPLO_PARAMS)
                cfg["run_id"] = f'"sweep_{tag}{lbl}"'
                cfg["reads"] = f'"{reads_abs}"'
                cfg["barcodes"] = f'"{BARCODES}"'
                if a in LENGTH_TOL_BY_ACC: cfg["length_tol"] = str(LENGTH_TOL_BY_ACC[a])
                if a in JACCARD_BY_ACC: cfg["seq_jaccard_threshold"] = str(JACCARD_BY_ACC[a])
                for k, v in EXTRA_BY_ACC.get(a, {}).items(): cfg[k] = str(v)
                path = os.path.join(cfgdir, f"sweep_{lbl}_{a}.yaml"); write_config(path, cfg)
                tgt = (f"results/rampsim_synth/sweep_{tag}{lbl}/{a}_clusters.json "
                       f"results/rampsim_synth/sweep_{tag}{lbl}/{a}_dup_reads.fastq.gz")
                row("Duplo", f"snakemake --configfile {path} --cores 8 --nolock {tgt}")

            # TLS-BLAT: the TELSVirus main-branch pipeline, run from its own clone.
            if blat_repo:
                blat = dict(BLAT_PARAMS)
                blat["run_id"] = f'"sweep_blat_{tag}{lbl}"'
                blat["reads"] = f'"{reads_abs}"'
                blat["barcodes"] = f'"{BARCODES}"'
                blat["viral_genomes"] = f'"{VIRAL_REF}"'
                blat["strain_db"] = f'"{STRAIN_DB}"'
                blat["similarity_threshold"] = BLAT_SIMILARITY
                bpath = os.path.join(cfgdir, f"sweep_blat_{lbl}.yaml"); write_config(bpath, blat)
                blat_t = " ".join(f"results/rampsim_synth/sweep_blat_{tag}{lbl}/{a}_duplicates.txt "
                                  f"results/rampsim_synth/sweep_blat_{tag}{lbl}/{a}_clusters.json"
                                  for a in accs)
                row("BLAT", f"(cd {blat_repo} && snakemake --configfile {bpath} "
                            f"--use-conda --cores 8 --nolock {blat_t})")

            for a in (accs if setting in (None, "moderate") else []):
                r = os.path.join(reads_abs, a, "reads.fq.gz")
                out = os.path.abspath(os.path.join(args.out_root, lbl))
                row("markdup", f"bash {MARKDUP_SH} {r} {out}/pos_{a} {VIRAL_REF}")
    print(f"wrote configs -> {cfgdir} and {runlist}", file=sys.stderr)


def regen_configs(args):
    """Regenerate configs/ + RUNLIST.tsv from an existing grid.tsv, without
    re-running founder selection or read extraction (reads are unchanged)."""
    accs = acc_dirs(args.data_root)
    combos = []
    with open(os.path.join(args.out_root, "grid.tsv")) as g:
        next(g)
        for ln in g:
            p = ln.rstrip("\n").split("\t")   # label x y k_sd seed achieved sim_min sim_mean sim_max
            combos.append(dict(label=p[0], x=int(p[1]), y=float(p[2]),
                               seed=int(p[4]), achieved=int(p[5])))
    write_configs_and_runlist(combos, args, accs)
    print(f"regenerated configs + RUNLIST for {len(combos)} combos x {len(accs)} accuracies",
          file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--founders")
    ap.add_argument("--founder-tsv")
    ap.add_argument("--data-root", required=True)
    ap.add_argument("--size-truth")
    ap.add_argument("--out-root", required=True)
    ap.add_argument("--seeds", type=int, default=10, help="number of replicate seeds per (x,y)")
    ap.add_argument("--seed-start", type=int, default=0)
    ap.add_argument("--procs", type=int, default=16)
    ap.add_argument("--max-seeds", type=int, default=32)
    ap.add_argument("--repo", default=os.getcwd())
    ap.add_argument("--xs", default=",".join(map(str, DEFAULT_XS)))
    ap.add_argument("--ks", default=",".join(map(str, DEFAULT_KS)))
    ap.add_argument("--regen-configs", action="store_true",
                    help="only regenerate configs/ + RUNLIST.tsv from grid.tsv (no selection/extraction)")
    ap.add_argument("--select-only", action="store_true",
                    help="run selection + write grid.tsv only (skip extraction/configs) for a feasibility check")
    args = ap.parse_args()

    if args.regen_configs:
        regen_configs(args)
        return
    if not (args.founders and args.founder_tsv and args.size_truth):
        ap.error("--founders, --founder-tsv and --size-truth are required unless --regen-configs")

    xs = [int(z) for z in args.xs.split(",")]
    ks = [float(z) for z in args.ks.split(",")]
    seeds = list(range(args.seed_start, args.seed_start + args.seeds))

    ftype = fs.load_founders(args.founders, args.founder_tsv)
    size = fs.family_sizes(args.size_truth)
    cand = [f for f in fs.SEQS if ftype.get(f) == "TELSEQ"]
    accs = acc_dirs(args.data_root)
    print(f"{len(cand)} TELSEQ candidates | x={xs} | seeds={seeds} | accuracies={accs}",
          file=sys.stderr)

    os.makedirs(args.out_root, exist_ok=True)
    # subsample + precompute the ANI matrix once (cached); beam runs on it as lookups
    sub = random.Random(0).sample(cand, min(N_SUB, len(cand)))
    mpath = os.path.join(args.out_root, f"submatrix_{len(sub)}.npy")
    spath = os.path.join(args.out_root, f"submatrix_{len(sub)}_ids.txt")
    combos = []
    with Pool(args.procs) as pool:
        if os.path.exists(mpath) and os.path.exists(spath):
            M = np.load(mpath); sub = [ln.strip() for ln in open(spath)]
            print(f"loaded cached {M.shape[0]}x{M.shape[0]} beam matrix", file=sys.stderr)
        else:
            print(f"building {len(sub)}x{len(sub)} beam ANI matrix (one-time)...", file=sys.stderr)
            M = fs.build_submatrix(pool, sub)
            np.save(mpath, M)
            open(spath, "w").write("\n".join(sub))
        # Centre the y grid on this library's TELSEQ pairwise ANI (upper triangle of the beam
        # matrix, which is a TELSEQ-only subsample). BAND = the per-pair band [y-2sd, y+2sd].
        pw = M[np.triu_indices(M.shape[0], 1)].astype(np.float64)
        MEAN, STD = float(pw.mean()), float(pw.std())
        BAND = 2 * STD
        ys = [round(MEAN + k * STD, 3) for k in ks]
        print(f"TELSEQ pairwise ANI over {M.shape[0]} founders: mean={MEAN:.4f} sd={STD:.4f}; "
              f"y={ys}", file=sys.stderr)
        t_all = time.time()
        for x in xs:
            for k, y in zip(ks, ys):
                for s in seeds:
                    idx, ach = fs.beam_band(M, x, y, BAND, s)
                    S = [sub[i] for i in idx]
                    n = len(idx)
                    mat = [[float(M[idx[i], idx[j]]) for j in range(n)] for i in range(n)]
                    pw = [mat[i][j] for i in range(n) for j in range(i + 1, n)]
                    stats = (min(pw), sum(pw) / len(pw), max(pw)) if pw else (0.0, 0.0, 0.0)
                    lbl = f"x{x}_y{y:.3f}_s{s}"
                    combos.append(dict(x=x, y=y, k=k, seed=s, label=lbl, founders=set(S),
                                       Slist=S, achieved=ach, stats=stats, mat=mat))
                    d = os.path.join(args.out_root, lbl); os.makedirs(d, exist_ok=True)
                    fs.write_summary(os.path.join(d, "selected_founders.txt"),
                                     S, ach, x, y, mat, stats, ftype, size)
                print(f"  x{x} y{y:.3f}: {args.seeds} seeds  [{time.time()-t_all:.0f}s]", file=sys.stderr)

    with open(os.path.join(args.out_root, "grid.tsv"), "w") as g:
        g.write("label\tx\ty\tk_sd\tseed\tachieved\tsim_min\tsim_mean\tsim_max\n")
        for c in combos:
            g.write(f"{c['label']}\t{c['x']}\t{c['y']:.3f}\t{c['k']}\t{c['seed']}\t{c['achieved']}\t"
                    f"{c['stats'][0]:.3f}\t{c['stats'][1]:.3f}\t{c['stats'][2]:.3f}\n")

    if args.select_only:
        print(f"\nSELECT-ONLY: wrote grid.tsv for {len(combos)} combos (no extraction/configs)",
              file=sys.stderr)
        return

    print(f"\nextracting {len(combos)} combos (chunks of {EXTRACT_CHUNK})...", file=sys.stderr)
    extract_all(args.data_root, combos, args.out_root, accs)
    write_configs_and_runlist(combos, args, accs)
    print(f"\nDONE. {len(combos)} combos -> {args.out_root}  (grid.tsv, RUNLIST.tsv, configs/)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
