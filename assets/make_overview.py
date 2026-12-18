#!/usr/bin/env python3
"""Draw the Duplo method overview (six panels) as a standalone SVG.

Every number in the figure is the value the code uses (config/config.yaml defaults and the
hard-coded constants in workflow/rules/deduplicate.smk and cpp/include/trim.hpp).
"""
import sys

W, H = 1112, 822
PW, PH = 352, 380
COLX = [14, 380, 746]
ROWY = [14, 428]

FONT = "Helvetica, Arial, sans-serif"
INK = "#1E293B"
GREY = "#64748B"
LINE = "#CBD5E1"
READ = "#0072B2"
BC = "#E69F00"
CUT = "#D55E00"
CROP = "#CBD5E1"
FIRST = "#009E73"
LAST = "#CC79A7"
CL = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9"]
TINT = ["#E0EEF8", "#FCF0D9", "#DDF2EC", "#F7E6F0"]

out = []


def add(s):
    out.append(s)


def text(x, y, s, size=14, weight="normal", fill=INK, anchor="start", italic=False, extra=""):
    st = ' font-style="italic"' if italic else ""
    add(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}"{st}{extra}>{s}</text>')


def lines(x, y, rows, size=14, lh=18, **kw):
    for i, r in enumerate(rows):
        text(x, y + i * lh, r, size=size, **kw)


def rect(x, y, w, h, fill, rx=0, stroke="none", sw=1, extra=""):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" '
        f'stroke="{stroke}" stroke-width="{sw}"{extra}/>')


def line(x1, y1, x2, y2, stroke=INK, sw=1.5, dash=None, marker=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    m = f' marker-end="url(#{marker})"' if marker else ""
    add(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" stroke-width="{sw}"'
        f' stroke-linecap="round"{d}{m}/>')


def path(d, stroke=INK, sw=1.5, fill="none", dash=None, marker=None):
    ds = f' stroke-dasharray="{dash}"' if dash else ""
    m = f' marker-end="url(#{marker})"' if marker else ""
    add(f'<path d="{d}" stroke="{stroke}" stroke-width="{sw}" fill="{fill}" '
        f'stroke-linejoin="round" stroke-linecap="round"{ds}{m}/>')


def circle(cx, cy, r, fill, stroke="#FFFFFF", sw=1.5):
    add(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


def bar(x, y, w, h, fill, rx=2):
    rect(x, y, w, h, fill, rx=rx)


def box(x, y, w, h, rows, size=14, lh=17, fill="#F8FAFC", stroke=LINE):
    rect(x, y, w, h, fill, rx=6, stroke=stroke, sw=1.2)
    n = len(rows)
    y0 = y + h / 2 - (n - 1) * lh / 2 + size * 0.35
    for i, r in enumerate(rows):
        text(x + w / 2, round(y0 + i * lh, 1), r, size=size, anchor="middle")


def panel(col, row, letter, title, step):
    x, y = COLX[col], ROWY[row]
    add(f'<g transform="translate({x},{y})">')
    rect(0, 0, PW, PH, "#FFFFFF", rx=10, stroke=LINE, sw=1.2)
    text(16, 30, letter, size=22, weight="bold")
    text(40, 29, title, size=16, weight="bold")
    text(40, 48, step, size=14, fill=GREY)


def end_panel():
    add("</g>")


# ---------------------------------------------------------------------------------------------
add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
    f'font-family="{FONT}">')
add("<title>How Duplo deduplicates long reads</title>")
add("<desc>Six panels. a, barcode trimming and chimera splitting. b, length binning and capping. "
    "c, sketch-prefiltered, alignment-scored single-linkage clustering within a bin. d, iterative "
    "merging of clusters across capped sub-bins. e, endpoint filter on 60-bp end records with "
    "Leiden-CPM, which can only split clusters. f, SPOA consensus and outputs.</desc>")
add("<defs>"
    f'<marker id="arrow-ink" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" '
    f'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{INK}"/></marker>'
    f'<marker id="arrow-grey" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" '
    f'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{GREY}"/></marker>'
    "</defs>")
rect(0, 0, W, H, "#FFFFFF")

# ---- a: trimming ----------------------------------------------------------------------------
panel(0, 0, "a", "Trim barcodes and split chimeras", "Step 1 · Preprocessing")
text(16, 84, "Barcode within 50 bp of a read end", weight="bold")
# read: barcode | 13-bp margin | kept | 37-bp crop
bar(20, 110, 36, 14, BC)
bar(56, 110, 16, 14, CROP, rx=0)
bar(72, 110, 224, 14, READ, rx=0)
bar(296, 110, 36, 14, CROP)
for cx in (72, 296):
    line(cx, 100, cx, 134, stroke=CUT, sw=2, dash="4 3")
text(38, 104, "barcode", size=14, anchor="middle", fill=GREY)
text(184, 104, "kept", size=14, anchor="middle", fill=GREY)
text(64, 148, "+13 bp", size=14, anchor="middle", fill=GREY)
text(314, 148, "37 bp", size=14, anchor="middle", fill=GREY)
lines(16, 176, ["• Barcode at an end: cut 13 bp past it",
                "• No barcode at an end: crop 37 bp"])
text(16, 230, "Barcode inside the read (chimera)", weight="bold")
bar(20, 246, 140, 14, READ, rx=0)
bar(160, 246, 36, 14, BC, rx=0)
bar(196, 246, 136, 14, READ, rx=0)
line(160, 238, 160, 268, stroke=CUT, sw=2, dash="4 3")
line(90, 266, 90, 282, stroke=GREY, sw=1.5, marker="arrow-grey")
line(246, 266, 246, 282, stroke=GREY, sw=1.5, marker="arrow-grey")
bar(20, 288, 140, 14, READ)
bar(176, 288, 36, 14, BC, rx=0)
bar(212, 288, 120, 14, READ, rx=0)
text(90, 320, "piece A", size=14, anchor="middle", fill=GREY)
text(254, 320, "piece B", size=14, anchor="middle", fill=GREY)
lines(16, 344, ["Split at the barcode; each piece is trimmed again"], fill=INK)
text(16, 366, "Exact matches only · pieces under 50 bp are dropped", fill=GREY)
end_panel()

# ---- b: length bins -------------------------------------------------------------------------
panel(1, 0, "b", "Bin reads by length", "Step 2 · Similarity clustering")
bins = [[118, 122, 125], [168, 172, 177, 181], [232, 238, 243, 249]]
y = 70
for bi, grp in enumerate(bins):
    top = y - 4
    hgt = len(grp) * 13 + 3
    rect(16, top, 320, hgt, TINT[bi], rx=5)
    for L in grp:
        bar(26, y, L, 8, READ)
        y += 13
    text(328, top + hgt / 2 + 5, f"bin {bi + 1}", size=14, anchor="end", fill=GREY)
    y += 9
lines(16, 246, ["Sort by length; each read joins the current",
                "bin if within 5% of the bin's mean length"])
# capping
rect(16, 282, 110, 40, "#F8FAFC", rx=6, stroke=LINE, sw=1.2)
text(71, 307, "large bin", anchor="middle")
line(132, 302, 158, 302, stroke=GREY, sw=1.5, marker="arrow-grey")
dots = [CL[0], CL[1], CL[2], CL[0], CL[2], CL[1]]
for i in range(3):
    bx = 166 + i * 58
    rect(bx, 286, 50, 32, "#F8FAFC", rx=6, stroke=LINE, sw=1.2)
    for j in range(3):
        circle(bx + 13 + j * 12, 302, 4, dots[(i + j * 2) % 6], stroke="none")
lines(16, 346, ["Bins over 40,000 reads are shuffled into",
                "sub-bins of at most 40,000 reads"])
end_panel()

# ---- c: graph within a bin ------------------------------------------------------------------
panel(2, 0, "c", "Link similar reads within a bin", "Step 2 · Similarity clustering")
nodes = {0: (52, 108), 1: (96, 84), 2: (118, 128), 3: (78, 160),
         4: (214, 96), 5: (262, 80), 6: (268, 132), 7: (172, 168), 8: (318, 166)}
add(f'<ellipse cx="86" cy="122" rx="62" ry="56" fill="{TINT[0]}"/>')
add(f'<ellipse cx="248" cy="104" rx="62" ry="42" fill="{TINT[2]}"/>')
for a, b in [(0, 1), (1, 2), (2, 3)]:
    line(*nodes[a], *nodes[b], stroke=INK, sw=2)
for a, b in [(4, 5), (5, 6), (4, 6)]:
    line(*nodes[a], *nodes[b], stroke=INK, sw=2)
for a, b in [(2, 7), (6, 8), (2, 4)]:
    line(*nodes[a], *nodes[b], stroke=GREY, sw=1.5, dash="4 4")
col = {0: CL[0], 1: CL[0], 2: CL[0], 3: CL[0], 4: CL[2], 5: CL[2], 6: CL[2], 7: "#94A3B8", 8: "#94A3B8"}
for k, (cx, cy) in nodes.items():
    circle(cx, cy, 8, col[k])
line(20, 202, 48, 202, stroke=INK, sw=2)
text(56, 207, "identity ≥ 0.70: edge")
line(20, 224, 48, 224, stroke=GREY, sw=1.5, dash="4 4")
text(56, 229, "candidate below 0.70: no edge")
lines(16, 262, ["1", "", "2", "", "3", ""], weight="bold")
lines(34, 262, ["k-mer sketches (k = 15): pairs with",
                "Jaccard ≥ 0.10 become candidates",
                "Align each candidate (edlib, global):",
                "identity = 1 − edits ÷ longer length",
                "Clusters = connected components",
                "(single linkage)"])
end_panel()

# ---- d: merge loop --------------------------------------------------------------------------
panel(0, 1, "d", "Merge clusters across sub-bins", "Step 2 · Similarity clustering")
text(16, 72, "Only bins split in b; other bins pass through", fill=GREY)
bx, bw = 14, 306
box(bx, 82, bw, 42, ["Keep up to 8 representatives per cluster",
                     "(highest mean quality, then longest)"])
line(167, 124, 167, 136, marker="arrow-ink")
box(bx, 138, bw, 42, ["Shuffle; put each representative into",
                      "2 overlapping merge bins"])
line(167, 180, 167, 192, marker="arrow-ink")
box(bx, 194, bw, 30, ["Re-cluster each merge bin as in c"])
line(167, 224, 167, 236, marker="arrow-ink")
box(bx, 238, bw, 30, ["Join clusters that share a read"])
line(167, 268, 167, 280, marker="arrow-ink")
box(62, 282, 210, 30, ["Representative count stable?"], fill="#FFFFFF", stroke=INK)
path("M272,297 H338 V103 H320", marker="arrow-ink")
text(294, 291, "no", fill=GREY)
line(167, 312, 167, 324, marker="arrow-ink")
text(176, 322, "yes", fill=GREY)
box(bx, 326, bw, 30, ["Expand representatives to all their reads"])
text(16, 374, "Stable: change ≤ max(5, 0.5%); at most 10 rounds", fill=GREY)
end_panel()

# ---- e: endpoint filter ---------------------------------------------------------------------
panel(1, 1, "e", "Split clusters by read ends", "Step 3 · Endpoint filter")
bar(16, 84, 30, 12, FIRST, rx=0)
bar(46, 84, 150, 12, READ, rx=0)
bar(196, 84, 30, 12, LAST, rx=0)
text(31, 78, "30 bp", size=14, anchor="middle", fill=GREY)
text(211, 78, "30 bp", size=14, anchor="middle", fill=GREY)
line(236, 90, 258, 90, stroke=GREY, sw=1.5, marker="arrow-grey")
bar(266, 84, 35, 12, FIRST, rx=0)
bar(301, 84, 35, 12, LAST, rx=0)
text(301, 114, "60-bp record", size=14, anchor="middle", fill=GREY)
text(16, 134, "Strand matched to the cluster's first read", fill=GREY)
# one cluster: four reads share both ends, two are offset
spans = [(30, 196), (31, 197), (29, 195), (30, 196), (62, 226), (61, 225)]
for i, (s, e) in enumerate(spans):
    yy = 152 + i * 12
    bar(s, yy, 12, 8, FIRST, rx=0)
    bar(s + 12, yy, e - s - 24, 8, READ, rx=0)
    bar(e - 12, yy, 12, 8, LAST, rx=0)
text(16, 236, "one cluster from c–d", fill=GREY)
line(234, 184, 252, 184, stroke=GREY, sw=1.5, marker="arrow-grey")
en = [(272, 158), (300, 152), (288, 182), (318, 176), (282, 214), (318, 212)]
for a, b in [(0, 1), (0, 2), (1, 3), (2, 3), (0, 3), (1, 2)]:
    line(*en[a], *en[b], stroke=INK, sw=1.5)
line(*en[4], *en[5], stroke=INK, sw=1.5)
for i, (cx, cy) in enumerate(en):
    circle(cx, cy, 7, CL[0] if i < 4 else CL[1])
lines(16, 262, ["All record pairs in a cluster: edge if identity",
                "≥ 0.70; Leiden-CPM (resolution 0.05)",
                "partitions the records"])
lines(16, 320, ["Clusters are intersected with the partition:",
                "they can be split, never merged"], weight="bold")
text(16, 370, "Over 10,000 records: capped and merged as in d", fill=GREY)
end_panel()

# ---- f: consensus ---------------------------------------------------------------------------
panel(2, 1, "f", "Build one consensus per cluster", "Step 4 · Consensus")
errs = [[34, 92, 140], [58, 118], [40, 104, 160], [76, 132]]
for i, es in enumerate(errs):
    yy = 78 + i * 12
    bar(16, yy, 160, 8, READ)
    for ex in es:
        rect(ex, yy, 3, 8, CUT)
line(186, 100, 222, 100, stroke=GREY, sw=1.5, marker="arrow-grey")
text(204, 90, "SPOA", size=14, anchor="middle", fill=GREY)
bar(230, 95, 110, 10, "#1F4E79")
text(285, 126, "rep_cons4", size=14, anchor="middle", fill=GREY)
lines(16, 158, ["Partial-order alignment of all members",
                "gives one consensus read, named after",
                "the representative and the cluster size"])
lines(16, 222, ["Quality: the cluster's mean Phred score,",
                "capped at Q40, at every base"])
rect(16, 262, 320, 104, "#F8FAFC", rx=8, stroke=LINE, sw=1.2)
text(28, 284, "Outputs per sample", weight="bold")
rows = [("dedup.fastq.gz", "consensus + singletons"),
        ("dup_reads.fastq.gz", "other cluster members"),
        ("clusters.json", "cluster → read IDs")]
for i, (f, d) in enumerate(rows):
    yy = 308 + i * 22
    text(28, yy, f, size=14, weight="bold", fill=INK)
    text(184, yy, d, size=14, fill=GREY)
end_panel()

# ---- connectors between panels --------------------------------------------------------------
def chevron(cx, cy):
    circle(cx, cy, 11, "#FFFFFF", stroke=INK, sw=1.5)
    path(f"M{cx - 3},{cy - 5} L{cx + 3},{cy} L{cx - 3},{cy + 5}", stroke=INK, sw=2)


for r in range(2):
    cy = ROWY[r] + PH / 2
    chevron(COLX[0] + PW + 7, cy)
    chevron(COLX[1] + PW + 7, cy)
cx_c = COLX[2] + PW / 2
cx_d = COLX[0] + PW / 2
mid = ROWY[0] + PH + 17
path(f"M{cx_c},{ROWY[0] + PH} V{mid} H{cx_d} V{ROWY[1] - 1}", sw=1.8, marker="arrow-ink")

add("</svg>")
with open(sys.argv[1], "w") as fh:
    fh.write("\n".join(out) + "\n")
