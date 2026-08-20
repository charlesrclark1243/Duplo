# Synthetic Dataset Pipeline for Long-Read Capture Dedup Benchmarking

Reference spec for generating a labeled synthetic dataset to evaluate a metagenomic,
bait-capture, long-read **deduplication** tool. The pipeline produces reads plus a
ground-truth table that says which reads are duplicates of which original molecule.

**Duplicate definition (observational, as used by the tool under test):** two reads are
duplicates if their start and end coordinates agree within a tolerance `eps` **and** their
sequence similarity is above a threshold. Ground truth additionally tracks *provenance*
(which original molecule a read came from), because the two notions diverge — see
[§6](#6-hard-negatives--known-limits).

---

## 0. Pipeline data flow

```
viral refs + 120bp probes
        │  minimap2 (ONT preset): probes -> refs  => probe_alignments.sam
        ▼
   [1] RAmpSim  ──────────────►  fragments.fa        (native headers, NO unique id)
        │  assign_founders.py
        ▼
   [2] founders.fa  +  founders.tsv                  (every fragment gets a unique founder id)
        │  PCR amplification simulator
        ▼
   [3] templates.fa  +  pcr.tsv                      (each founder -> N copies: F{i}.C{k})
        │  pbsim3 --strategy templ --template templates.fa
        ▼
   [4] reads.fastq  +  *.maf/*.sam                   (each read maps to exactly one template)
        │  build_truth.py  (parse MAF, join founders.tsv + pcr.tsv)
        ▼
   [5] truth.tsv  (read_id -> founder -> dup family + provenance + coords)
        │  minimap2 reads -> refs (optional, for evaluating tool in observed space)
        ▼
       evaluate dedup tool against truth.tsv
```

### THE CORE INVARIANT
> A stable **founder id** is assigned once at stage 2 and must survive every downstream
> tool boundary unchanged. Every read must be traceable to exactly one founder. If any
> stage drops, reindexes, or collides the founder id, the ground truth desyncs silently
> and the benchmark is meaningless. Stages 2–5 exist to protect this invariant.

---

## 1. RAmpSim output format

RAmpSim (`read_sim`) writes fragments to a FASTA (`--out-path`). Headers are pipe-delimited
and depend on fragment origin.

**Probe-enriched fragment:**
```
>{probe_name}|{seq_id}|{probe_start}|{frag_start}-{frag_end}
```

**Background (random) fragment:**
```
>Background|{seq_id}|{frag_start}-{frag_end}
```

Field meanings:

| field         | meaning                                                        |
|---------------|----------------------------------------------------------------|
| `probe_name`  | the bait that captured the fragment (`Background` if untargeted)|
| `seq_id`      | reference sequence the fragment was drawn from                  |
| `probe_start` | start coordinate of the **probe binding site** (the capture site)|
| `frag_start`  | start coordinate of the **fragment** on `seq_id`               |
| `frag_end`    | end coordinate of the fragment on `seq_id`                     |

The fragment sequence is `ref_seq[frag_start:frag_end]` verbatim (no error yet — error is
added later by pbsim3).

Optional / auxiliary outputs:
- **Hits file** (`--hits-path`, optional): TSV `probe_name, seq_id, hit_start, hit_end, normalized_score`.
- **Stdout log**: lines like `[TELSEQ]:{ref_id}:{seq_id}:{frag_start}-{frag_end}:{probe_name}`
  and `[BG]:{ref_id}:{seq_id}:{frag_start}-{frag_end}:`. The FASTA header is the richer
  record (it also carries `probe_start`); prefer it.

### Two critical properties of these headers
1. **No unique per-fragment id.** Identity is only `(probe, seq_id, probe_start, frag_start, frag_end)`.
2. **Headers are not guaranteed unique.** Each fragment is an independent draw; the fragment
   center is re-randomized per draw and coordinates are clamped to `[0, len(seq_id)]`. Two
   independent draws from the same site can therefore produce byte-identical headers. **Do
   not use the raw header as a primary key.** See [§6](#6-hard-negatives--known-limits) for
   why this is common on short (viral) genomes.

---

## 2. Identifying duplicates from RAmpSim metadata

### Capture-site key
The **capture site** is identified by:
- Enriched fragments: `(probe_name, seq_id, probe_start)`
- Background fragments: there is no probe; the "site" is just the genomic region `(seq_id, frag_start-frag_end)`.

Two fragments sharing the capture-site key were captured at the same locus. This is **not**
sufficient to call them duplicates — independent molecules captured at the same site are not
duplicates of each other.

### Observational duplicate test
Given coordinates and sequences of two reads `i`, `j`, call them duplicates iff:

```
|start_i - start_j| <= eps   AND   |end_i - end_j| <= eps   AND   seqsim(i, j) >= S
```

where `eps` is the coordinate tolerance and `S` the similarity threshold. There are **two
coordinate spaces** this can be evaluated in:

- **Truth space:** the `frag_start/frag_end` recorded by RAmpSim (exact, error-free). Use
  this to build the observational ground-truth families.
- **Observed space:** coordinates obtained by aligning the *final* reads back to the
  references with minimap2. This is what the tool under test actually sees (it works on
  error-containing reads, not on RAmpSim metadata). Use this to score the tool.

### Provenance vs observational truth — read this before scoring
- **Provenance family** = all reads derived from the same original molecule (same founder).
  These are "true" molecular duplicates (PCR copies, induced in stage 3).
- **Observational family** = all reads that satisfy the test above (same coords + high sim).

These disagree, and the disagreement is the whole point of the benchmark:
- Independent founders captured at the same site with similar coordinates are **observational
  duplicates but not provenance duplicates**. Within a single capture site the sequences are
  identical reference substrings, so after sequencing error they are *indistinguishable* from
  true PCR duplicates by any coordinate- or sequence-based method. A UMI-free tool cannot
  separate them.
- Decide explicitly which truth you score against:
  - Score against **observational** truth → these merges are correct (true positives).
  - Score against **provenance** truth → these merges are an irreducible false-positive floor;
    report the floor, do not count it as a tool error.

---

## 3. Founder-id assignment (stage 2 — the boundary fix)

Because RAmpSim emits no unique id and headers can collide, assign founder ids yourself,
**in file order**, immediately after RAmpSim and before the PCR sim. Parse the provenance
fields out once here and never parse RAmpSim headers again downstream.

Naming grammar (keep all ids whitespace-free; FASTA id is everything up to first space):
- founder id: `F{i}`            (i = 0-based or 1-based record index, your choice — be consistent)
- PCR copy id / template id: `F{i}.C{k}`
- final read id: assigned by pbsim3, but each read maps to one template `F{i}.C{k}` via the MAF

Reference implementation:

```python
# assign_founders.py
# in:  fragments.fa (RAmpSim output)
# out: founders.fa  (headers rewritten to >F{i})
#      founders.tsv (founder_id -> provenance + truth coords)
import sys

frag_fa, founders_fa, founders_tsv = sys.argv[1], sys.argv[2], sys.argv[3]

def parse_header(h):
    # h: header line without leading '>'
    parts = h.strip().split("|")
    if parts[0] == "Background":              # Background|seq_id|fstart-fend
        seq_id = parts[1]
        fstart, fend = parts[2].split("-")
        return dict(ftype="BG", probe=".", seq_id=seq_id,
                    probe_start=".", frag_start=fstart, frag_end=fend)
    else:                                     # probe|seq_id|probe_start|fstart-fend
        probe, seq_id, probe_start = parts[0], parts[1], parts[2]
        fstart, fend = parts[3].split("-")
        return dict(ftype="TELSEQ", probe=probe, seq_id=seq_id,
                    probe_start=probe_start, frag_start=fstart, frag_end=fend)

with open(frag_fa) as fin, open(founders_fa, "w") as ffa, open(founders_tsv, "w") as ftsv:
    ftsv.write("founder_id\tftype\tprobe\tseq_id\tprobe_start\tfrag_start\tfrag_end\n")
    i = 0
    cur = None
    for line in fin:
        if line.startswith(">"):
            fid = f"F{i}"
            cur = parse_header(line[1:])
            ffa.write(f">{fid}\n")
            ftsv.write("\t".join([fid, cur["ftype"], cur["probe"], cur["seq_id"],
                                  cur["probe_start"], cur["frag_start"], cur["frag_end"]]) + "\n")
            i += 1
        else:
            ffa.write(line)
```

After this stage, `F{i}` is the single source of truth for molecular identity. `founders.tsv`
holds everything needed for the observational analysis (coords, capture-site key) so no later
stage needs to parse a FASTA header.

---

## 4. Tracking / inducing duplicates in the PCR simulator (stage 3)

The PCR simulator is where **true (provenance) duplicates are created**: it amplifies each
founder molecule into one or more copies. The dedup tool's job is to collapse each founder's
copies back to one.

### Naming contract
- Input: `founders.fa` with ids `F{i}`.
- For founder `F{i}`, draw a copy count `n_i` and emit copies:
  ```
  >F{i}.C0
  >F{i}.C1
  ...
  >F{i}.C{n_i-1}
  ```
- Output: `templates.fa` (all copies, these become pbsim3 templates) and a log `pcr.tsv`:
  ```
  founder_id   copy_id     n_copies
  F0           F0.C0       3
  F0           F0.C1       3
  F0           F0.C2       3
  F1           F1.C0       1
  ...
  ```

The duplicate family is recovered downstream simply by stripping `.C{k}` from a template id
to get the founder id. **No coordinate or sequence comparison is needed for provenance truth —
the family is encoded in the name.**

### Modeling knobs (realism, optional but recommended)
- **Copy-number distribution.** Per-founder `n_i` should be over-dispersed, not constant —
  e.g., geometric / negative-binomial / log-normal — to mimic amplification efficiency
  variance and PCR "jackpotting." Most founders contribute 1 read; a few contribute many.
- **Shared PCR errors.** Errors introduced in early PCR cycles propagate to all descendants.
  If modeled, apply a small number of substitutions to a founder *before* splitting into
  copies (or to a subtree of copies), so a duplicate family can share a non-reference variant
  on top of the independent sequencing error added later. This makes duplicate families
  "high similarity but not identical" in a realistic way. Record any induced variants in
  `pcr.tsv` if you want variant-aware evaluation.
- **Chimeras (optional).** If you simulate PCR chimeras, give them a distinct id namespace
  (e.g., `X{j}` with a `chimera_of` field) so they are never silently counted as a clean
  founder family.
- **Order matters.** Amplify first, then add sequencing error (stage 4). If you errored
  first, all copies would share identical sequencing errors, which is wrong — duplicates must
  differ by *independent* per-read error.

---

## 5. Tracing pbsim3 reads back to RAmpSim (stage 4 → 5)

Run pbsim3 in template mode so each template is sequenced as itself:

```bash
pbsim --strategy templ --template templates.fa --method <qshmm|errhmm> --<model> <model_file> [options]
```

- `--strategy templ` = full-length sequencing of the user-entered templates (no genomic
  resampling), so molecule identity is preserved by construction.
- Aim for **one read per template** (single-pass, ONT-like) so the molecule↔read mapping is
  1:1 and physically sensible. (If you use HiFi multipass, the multiple subreads collapse to
  one consensus per template — still one molecule.)

### The robust trace mechanism: use the template name, not the read name
pbsim3 emits, alongside the reads, a per-read alignment (MAF by default; SAM with `--sam`)
in which **each read is aligned to exactly one template, and the template's name is recorded
as the alignment reference name.** Recover the mapping `read_id -> template_id` from that
reference field. This is robust regardless of how pbsim3 names the reads themselves.

> Verify the exact output filenames and the read-naming scheme against your installed pbsim3
> version (older versions chunk output as `sd_*.maf` / `sd_*.fastq`). The contract you depend
> on is only: *template name is preserved as the MAF/SAM reference name, and every read maps
> to one template.* If your version mangles template names, pre-pad them or post-map them.

### Build the truth table

```python
# build_truth.py  (sketch)
# in:  reads' MAF (read_id, ref/template name), founders.tsv, pcr.tsv
# out: truth.tsv
import csv

# 1) read_id -> template_id  (parse MAF 's' lines: first 's' = reference/template, second = read)
read2tpl = {}
with open("reads.maf") as f:
    ref = None
    for line in f:
        if line.startswith("s "):
            cols = line.split()
            name = cols[1]
            if ref is None:
                ref = name                 # template/reference row
            else:
                read2tpl[name] = ref       # read row
                ref = None
        elif line.startswith("a"):
            ref = None

# 2) founder provenance
founder = {}
with open("founders.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        founder[r["founder_id"]] = r

# 3) join: template F{i}.C{k} -> founder F{i}
with open("truth.tsv", "w") as out:
    out.write("read_id\tfounder_id\tcopy_id\tdup_family\tftype\tseq_id\t"
              "probe\tprobe_start\tfrag_start\tfrag_end\n")
    for read_id, tpl in read2tpl.items():
        fid = tpl.split(".C")[0]           # strip copy suffix -> founder
        p = founder[fid]
        out.write("\t".join([read_id, fid, tpl, fid, p["ftype"], p["seq_id"],
                             p["probe"], p["probe_start"],
                             p["frag_start"], p["frag_end"]]) + "\n")
```

`dup_family = founder_id` is the **provenance** ground truth: all reads sharing a `founder_id`
are true duplicates.

### Observational ground truth (optional second label)
To also score against the observational definition, cluster rows of `truth.tsv` by
`(seq_id, frag_start≈, frag_end≈)` within `eps` (truth-space coords) and assign an
`obs_family`. Single-linkage clustering on the two coordinates per `seq_id` is sufficient.
Rows where one `obs_family` spans **multiple distinct `founder_id`s** are coincidental
co-locations — your hard negatives ([§6](#6-hard-negatives--known-limits)).

### Observed-space coordinates (for evaluating the tool)
The tool under test sees reads, not metadata. Align the final reads to the references to get
the coordinates and similarities it will actually operate on:

```bash
minimap2 -ax map-ont references.fa reads.fastq | samtools sort -o reads.bam
```

Compare the tool's duplicate calls (computed from `reads.bam`) against `truth.tsv`.

---

## 6. Hard negatives & known limits

### RAmpSim generates coincidental coordinate collisions — by design, and heavily on viral genomes
Each fragment is an independent draw, but the center is uniform over a window only
`~(fragment_len − probe_len)` wide, and `frag_start/frag_end` are clamped to `[0, len(seq_id)]`.
When the mean fragment length exceeds the genome (the default `--flen 8000` on a multi-kb
virus), nearly every draw clamps onto the same near-full-genome span. Monte-Carlo of the exact
RAmpSim coordinate logic, 300 fragments from one site:

| scenario                              | share exact coords | within ±25 bp | unique coord-pairs |
|---------------------------------------|--------------------|---------------|--------------------|
| viral 5 kb genome, default 8 kb frags | 71%                | 87%           | 88 / 300           |
| viral 5 kb genome, 1.5 kb frags       | 0%                 | 23%           | 300 / 300          |
| 2 Mb genome, default 8 kb frags       | 2.7%               | 39%           | 296 / 300          |

Implications:
- These same-site, same-coordinate **independent founders are indistinguishable from PCR
  duplicates** (identical reference substring + independent sequencing error). They are the
  precision floor for any UMI-free dedup tool.
- **Tune `--flen` (and `--lognorm-sd`) to your real library's fragment-size distribution** for
  the genome sizes you target. The default 8 kb on small viruses manufactures collisions via
  clamping. (If your real protocol genuinely yields whole-genome fragments for tiny viruses,
  the high sharing is realistic — keep it, but know it is there.)
- Treat `flen / genome_size` as a deliberate knob: it sets the proportion of unresolvable
  coordinate collisions, letting you generate benchmark sets with a known floor and measure
  how the tool's precision and downstream molecular-diversity estimate degrade as it rises.

### Hard-negative classes to ensure are present
1. **Coincidental co-locations** (above): same site, similar/identical coords, different
   founder. `obs_family` spans multiple `founder_id`s.
2. **Same locus, different coords:** founders at one capture site whose coordinates differ by
   more than `eps`. Must NOT be merged.
3. **Cross-strain at shared coordinates:** if your viral DB has related strains, fragments
   with the same coordinate numbers but different `seq_id`/genome differ by true variants.
   These are separable by sequence even at equal coords — a good test of the similarity arm of
   the tool. (Different capture-site key, since `seq_id` differs.)
4. **Background/off-target reads:** ensure these are not dragged into enriched families.

### Things the simulation cannot resolve (acknowledge, don't score as tool error)
- Within a single capture site, two independent founders that land on identical coordinates
  are unrecoverable without molecular barcodes. Their frequency (column 1 of the table above)
  is a measured ceiling on achievable provenance-precision.

---

## 7. Ground-truth artifacts (schemas summary)

| file           | produced by        | key             | columns                                                                 |
|----------------|--------------------|-----------------|-------------------------------------------------------------------------|
| `founders.tsv` | assign_founders.py | `founder_id`    | founder_id, ftype, probe, seq_id, probe_start, frag_start, frag_end     |
| `pcr.tsv`      | PCR simulator      | `copy_id`       | founder_id, copy_id, n_copies (+ induced_variants if modeled)           |
| `truth.tsv`    | build_truth.py     | `read_id`       | read_id, founder_id, copy_id, dup_family, ftype, seq_id, probe, probe_start, frag_start, frag_end |

`dup_family == founder_id` is the provenance label. Add `obs_family` if scoring observationally.

---

## 8. Implementation checklist

- [ ] minimap2 (ONT preset): align 120 bp probes → references → `probe_alignments.sam`.
- [ ] Run RAmpSim; set `--flen`/`--lognorm-sd` to a realistic fragment size for the target
      genome sizes (do **not** leave 8 kb default on small viral genomes unless intended).
- [ ] `assign_founders.py` → `founders.fa`, `founders.tsv`. Confirm record count matches.
- [ ] PCR simulator → `templates.fa`, `pcr.tsv`. Confirm every template id is `F{i}.C{k}`
      with a known founder. Over-dispersed copy counts; amplify before error.
- [ ] pbsim3 `--strategy templ --template templates.fa`. Verify template names survive into
      the MAF/SAM reference field. Aim for 1 read per template.
- [ ] `build_truth.py` → `truth.tsv`. Assert: every read maps to exactly one template and one
      founder; no orphan reads; founder counts reconcile with `pcr.tsv`.
- [ ] (Optional) cluster truth-space coords → `obs_family`; flag rows where an `obs_family`
      spans multiple founders as hard negatives.
- [ ] minimap2 reads → references for observed-space coordinates the tool consumes.
- [ ] Decide and document: scoring against provenance truth or observational truth. Report the
      coincidental-collision floor either way.

---

## 9. Naming grammar quick reference

```
RAmpSim enriched header : {probe}|{seq_id}|{probe_start}|{frag_start}-{frag_end}
RAmpSim background header: Background|{seq_id}|{frag_start}-{frag_end}
founder id              : F{i}
PCR template / copy id  : F{i}.C{k}
final read id           : <pbsim read id>   (maps to one template via MAF reference name)
capture-site key        : (probe, seq_id, probe_start)        # enriched
duplicate family (prov.): founder_id  ==  template_id with .C{k} stripped
```
