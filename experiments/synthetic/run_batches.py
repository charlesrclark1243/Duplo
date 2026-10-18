#!/usr/bin/env python3
"""
Run RUNLIST.tsv (from sweep_founder_grid.py) in batches, with concurrency, per-command
logging, resume (--skip-done), tool/label filtering, and a final summary.

RUNLIST columns: label  x  y  achieved  tool  command
Each `command` is self-contained (BLAT cd's into the worktree) and is run from --repo.

  # markdup is independent -> parallelize freely
  python3 run_batches.py --runlist data/Synth_sweep/RUNLIST.tsv --tools markdup --jobs 4 --skip-done
  # snakemake tools share .snakemake/ -> keep jobs low (1-2)
  python3 run_batches.py --runlist data/Synth_sweep/RUNLIST.tsv --tools Duplo  --jobs 2 --skip-done
  python3 run_batches.py --runlist data/Synth_sweep/RUNLIST.tsv --tools BLAT --jobs 2 --skip-done
"""
import argparse, os, re, sys, subprocess, time
from concurrent.futures import ThreadPoolExecutor, as_completed

ACCS = ["acc090", "acc095", "acc099"]


def sentinel_output(label, tool, command, repo):
    """A single output path whose existence means the row is done (best-effort)."""
    if tool == "Duplo":
        # Duplo rows are per-accuracy; the targeted {acc}_clusters.json is in the cmd
        m = re.search(r"results/rampsim_synth/sweep_\S+?_clusters\.json", command)
        return os.path.join(repo, m.group(0)) if m else None
    if tool == "BLAT":
        # the run id carries the setting (sweep_blat_<setting>_<label>), so read it off the
        # command's own targets rather than rebuilding it from the label
        tv = os.environ.get("TELSVIRUS_REPO", "")
        m = re.findall(r"results/rampsim_synth/sweep_blat_\S+?_duplicates\.txt", command)
        return os.path.join(tv, m[-1]) if tv and m else None
    if tool == "markdup":                      # bash markdup.sh <reads> <prefix> [ref]
        # the prefix is the 3rd token; a reference may follow it
        toks = command.split()
        return toks[3] + ".picard_dups.txt"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runlist", required=True)
    ap.add_argument("--tools", default="Duplo,BLAT,markdup", help="comma list to run")
    ap.add_argument("--labels", default="", help="comma substrings; run only matching labels")
    ap.add_argument("--jobs", type=int, default=2, help="parallel commands (keep 1-2 for snakemake)")
    ap.add_argument("--log-dir", default="sweep_logs")
    ap.add_argument("--repo", default=os.getcwd())
    ap.add_argument("--skip-done", action="store_true", help="skip rows whose output exists")
    ap.add_argument("--min-achieved", type=int, default=1, help="skip combos with achieved < this")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    tools = set(args.tools.split(","))
    labelf = [z for z in args.labels.split(",") if z]
    repo = os.path.abspath(args.repo)
    os.makedirs(args.log_dir, exist_ok=True)

    rows = []
    with open(args.runlist) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for ln in f:
            r = dict(zip(hdr, ln.rstrip("\n").split("\t")))
            if r["tool"] not in tools:
                continue
            if labelf and not any(s in r["label"] for s in labelf):
                continue
            if int(r["achieved"]) < args.min_achieved:
                continue
            rows.append(r)

    todo, skipped = [], 0
    for r in rows:
        if args.skip_done:
            out = sentinel_output(r["label"], r["tool"], r["command"], repo)
            if out and os.path.exists(out) and os.path.getsize(out) > 0:
                skipped += 1
                continue
        todo.append(r)

    print(f"{len(rows)} matching rows | {skipped} already done | {len(todo)} to run "
          f"| jobs={args.jobs}", file=sys.stderr)
    if args.dry_run:
        for r in todo:
            print(f"  [{r['tool']}] {r['label']}: {r['command'][:110]}")
        return

    def run_one(r):
        tag = f"{r['tool']}_{r['label']}"
        if r["tool"] == "markdup":             # 3 rows/combo share label -> add prefix
            tag += "_" + os.path.basename(r["command"].split()[-1])
        log = os.path.join(args.log_dir, tag + ".log")
        t0 = time.time()
        with open(log, "w") as lf:
            lf.write(r["command"] + "\n\n")
            p = subprocess.run(r["command"], shell=True, cwd=repo,
                               stdout=lf, stderr=subprocess.STDOUT)
        return tag, p.returncode, time.time() - t0, log

    ok = fail = 0
    failed = []
    t_all = time.time()
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = [ex.submit(run_one, r) for r in todo]
        for i, fu in enumerate(as_completed(futs), 1):
            tag, rc, dt, log = fu.result()
            status = "OK" if rc == 0 else f"FAIL(rc={rc})"
            print(f"  [{i}/{len(todo)}] {tag}: {status} [{dt:.0f}s]  {log}", file=sys.stderr)
            if rc == 0:
                ok += 1
            else:
                fail += 1; failed.append(tag)
    print(f"\ndone in {(time.time()-t_all)/60:.1f} min: {ok} ok, {fail} failed, "
          f"{skipped} skipped", file=sys.stderr)
    if failed:
        print("failed: " + ", ".join(failed), file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
