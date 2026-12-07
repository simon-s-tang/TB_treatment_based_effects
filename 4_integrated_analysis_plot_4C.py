#!/usr/bin/env python3
"""
Transcript structure of MZB1 around the rMATS-turbo A3SS event MZB1_A3SS_39165
(minus strand).

Every annotated MZB1 transcript is drawn on a shared genomic axis and
coloured by how it relates to the event:
  blue    contains the spliced region
  orange  lacks the region, via the exact junction rMATS scores as skipping
  aqua    lacks the region, via a different splicing pattern
  grey    does not span the event
Exons: tall filled = CDS, short hollow = UTR. Dashed box = spliced region.

Requires: Python 3 and matplotlib (tested with Python 3.11 and matplotlib 3.10.1)
"""
import gzip
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

# ── Inputs ────────────────────────────────────────────────────────────────────
EVENT = "MZB1_A3SS_39165"   # <geneSymbol>_<event type>_<rMATS ID>

RMATS_DIR = Path(
    # rmats-turbo output directory (contains <event type>.MATS.JC.txt)
)
# GENCODE v49 annotation (gencode.v49.annotation.gtf.gz), as downloaded by
# 0_Input.Rmd into SpliceImpactR's cache (macOS or Linux)
GTF = next(gtf for cache in ("Library/Caches/org.R-project.R/R", ".cache/R")
           for gtf in (Path.home() / cache / "SpliceImpactR" / "BiocFileCache")
           .glob("*_gencode.v49.annotation.gtf.gz"))
L1, L2 = "Before", "After"  # labels of rMATS sample group 1 / group 2
OUTDIR = Path(f"transcripts_{EVENT}")

# ── 1. Event coordinates and PSI from the rMATS table (converted to 1-based) ──
gene, etype, event_id = EVENT.rsplit("_", 2)
with open(RMATS_DIR / f"{etype}.MATS.JC.txt") as fh:
    header = fh.readline().rstrip("\n").split("\t")
    row = next((dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh
                if line.split("\t", 1)[0] == event_id), None)
assert row and row["geneSymbol"].strip('"') == gene, f"{EVENT} not found"
chrom, strand = row["chr"], row["strand"]
gene_id = row["GeneID"].strip('"').split(".")[0]
num = lambda col: int(row[col])

# Minus strand: the long and short exons share their start and differ at the end.
# The alternative segment is the part of the long exon that the short exon lacks.
long_ex = (num("longExonStart_0base") + 1, num("longExonEnd"))
short_ex = (num("shortES") + 1, num("shortEE"))
seg_start, seg_end = short_ex[1] + 1, long_ex[1]

psi1, psi2 = ([None if v.strip() in ("", "NA") else float(v)
               for v in row[c].split(",")] for c in ("IncLevel1", "IncLevel2"))
fdr, dpsi = (float("nan") if row[c] in ("", "NA") else float(row[c])
             for c in ("FDR", "IncLevelDifference"))

# ── 2. All transcripts of the gene from the GTF ───────────────────────────────
attr = lambda f, key: re.findall(rf'(?:^|;)\s*{key} "([^"]*)"', f)
txs = {}
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if gene_id not in line or line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if (len(f) < 9 or f[0] != chrom or f[2] not in ("exon", "CDS")
                or attr(f[8], "gene_id")[0].split(".")[0] != gene_id):
            continue
        tid = attr(f[8], "transcript_id")[0]
        tx = txs.setdefault(tid, {
            "id": tid, "name": (attr(f[8], "transcript_name") or [tid])[0],
            "strand": f[6], "tags": attr(f[8], "tag"), "exons": [], "cds": []})
        tx["exons" if f[2] == "exon" else "cds"].append((int(f[3]), int(f[4])))
for tx in txs.values():
    tx["exons"].sort()
    tx["cds"].sort()
    tx["start"], tx["end"] = tx["exons"][0][0], max(e for _, e in tx["exons"])
assert txs, f"no transcripts of {gene_id} in the GTF"

# ── 3. Classify transcripts by their relation to the event ────────────────────
# 0 contains region | 1 lacks it via the rMATS skipping junction
# 2 lacks it via another pattern | 3 does not span the event
def classify(tx):
    ex = tx["exons"]
    if any(e[1] == long_ex[1] for e in ex):
        return 0
    if any(e[1] == short_ex[1] for e in ex):
        return 1
    return 2 if tx["start"] <= long_ex[0] and tx["end"] >= long_ex[1] else 3


def sort_key(tx):  # MANE Select, then Ensembl canonical, then longest protein
    rank = 0 if "MANE_Select" in tx["tags"] else 1 if "Ensembl_canonical" in tx["tags"] else 2
    n = sum(e - s + 1 for s, e in tx["cds"])
    return rank, -(n // 3 if n % 3 == 0 else 0), tx["id"]


LABELS = ["Contains the region", "Lacks region — via rMATS junction",
          "Lacks region — different pattern", "Does not span the event"]
COLOURS = ["#2a78d6", "#eb6834", "#1baf7a", "#86857e"]  # blue, orange, aqua, grey
groups = [(LABELS[g], COLOURS[g],
           sorted((t for t in txs.values() if classify(t) == g), key=sort_key))
          for g in range(4)]
groups = [g for g in groups if g[2]]

# ── 4. Plot ───────────────────────────────────────────────────────────────────
INK, INK_SOFT, INK_MUTED = "#0b0b0b", "#52514e", "#8a8880"
ROW_H, GROUP_GAP, HEADER_H, AXIS_H = 0.30, 0.42, 1.35, 0.55  # inches
H_CDS, H_UTR = 0.72, 0.34                                    # fraction of a row
LEFT, RIGHT = 0.190, 0.800

n_rows = sum(len(m) for _, _, m in groups)
fig_h = HEADER_H + AXIS_H + n_rows * ROW_H + (len(groups) - 1) * GROUP_GAP
fig = plt.figure(figsize=(15, fig_h), facecolor="none")
ax = fig.add_axes([LEFT, AXIS_H / fig_h, RIGHT - LEFT, 1 - (HEADER_H + AXIS_H) / fig_h])
ax.set_facecolor("none")
gmin = min(t["start"] for t in txs.values())
gmax = max(t["end"] for t in txs.values())
pad = max((gmax - gmin) * 0.01, 1)
ax.set_xlim(gmin - pad, gmax + pad)

placed, y = [], 0.0  # rows top-down, blank gap between groups
for gi, (_, colour, members) in enumerate(groups):
    y += GROUP_GAP / ROW_H if gi else 0
    for tx in members:
        placed.append((tx, colour, y))
        y += 1.0
total = y
ax.set_ylim(total, -0.6)

for tx, colour, yy in placed:
    cy = yy + 0.5
    # Backbone drawn per intron, so it does not strike through hollow UTRs
    ex = tx["exons"]
    introns = [(a + 1, b - 1) for (_, a), (b, _) in zip(ex, ex[1:]) if b - 1 >= a + 1]
    for s, e in introns:
        ax.plot([s, e], [cy, cy], color=colour, lw=1.0, solid_capstyle="butt", zorder=2)
    span = tx["end"] - tx["start"]
    for k in range(1, 12):  # strand arrows, on introns only
        x = tx["start"] + span * k / 12.0
        if any(s <= x <= e for s, e in introns):
            ax.plot(x, cy, marker="4" if tx["strand"] == "-" else "3",
                    color=colour, markersize=2.6, zorder=3)
    for es, ee in ex:  # split each exon into CDS (filled) and UTR (hollow) blocks
        cds, utr, cur = [], [], es
        for cs, ce in tx["cds"]:
            lo, hi = max(cs, es), min(ce, ee)
            if lo > hi:
                continue
            if lo > cur:
                utr.append((cur, lo - 1))
            cds.append((lo, hi))
            cur = hi + 1
        if cur <= ee:
            utr.append((cur, ee))
        for s, e in cds:
            ax.add_patch(Rectangle((s, cy - H_CDS / 2), max(e - s + 1, 1), H_CDS,
                                   facecolor=colour, edgecolor=colour, lw=0.4, zorder=4))
        for s, e in utr:
            ax.add_patch(Rectangle((s, cy - H_UTR / 2), max(e - s + 1, 1), H_UTR,
                                   facecolor="none", edgecolor=colour, lw=0.8, zorder=4))
    ax.text(-0.012, cy, tx["name"], transform=ax.get_yaxis_transform(),
            ha="right", va="center", fontsize=8.2, color=INK)
    ax.text(-0.255, cy, tx["id"], transform=ax.get_yaxis_transform(),
            ha="left", va="center", fontsize=6.2, color=INK_MUTED)

# dashed box across all tracks
ax.add_patch(Rectangle((seg_start, -0.45), seg_end - seg_start + 1, total + 0.35,
                       facecolor="none", edgecolor=INK, lw=1.1, linestyle=(0, (3, 2)),
                       zorder=6))
ax.text((seg_start + seg_end + 1) / 2, -0.5, "alternative segment",
        ha="center", va="bottom", fontsize=7.5, color=INK)

# x-axis in Mb, with just enough decimals to keep tick labels distinct
ax.set_yticks([])
for side in ("top", "left", "right"):
    ax.spines[side].set_visible(False)
ax.spines["bottom"].set_color(INK_MUTED)
ax.spines["bottom"].set_linewidth(0.6)
ax.tick_params(axis="x", colors=INK_SOFT, labelsize=7.5, length=3, width=0.6)
ticks = ax.get_xticks()
step = min(b - a for a, b in zip(ticks, ticks[1:])) if len(ticks) > 1 else None
dec = max(0, math.ceil(-math.log10(max(step, 1) / 1e6))) if step else 3
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1e6:.{dec}f}"))
ax.set_xlabel(f"{chrom} (Mb)   {strand} strand", fontsize=8, color=INK_SOFT)

# Header: event, coordinates, mean PSI per group, |dPSI| and FDR
mean = lambda v: (lambda x: sum(x) / len(x) if x else None)([p for p in v if p is not None])
fmt = lambda x, spec: "NA" if x is None or math.isnan(x) else format(x, spec)
stars = ("" if math.isnan(fdr) else "***" if fdr < 0.001 else "**" if fdr < 0.01
         else "*" if fdr < 0.05 else "n.s.")
seg_len = seg_end - seg_start + 1
top = 1 - 0.30 / fig_h
fig.text(LEFT, top, f"{gene}   {EVENT}", fontsize=13, fontweight="bold", color=INK, va="top")
fig.text(LEFT, top - 0.235 / fig_h,
         f"{etype}   {chrom}:{seg_start}-{seg_end}"
         f"   {seg_len} nt ({'in frame' if seg_len % 3 == 0 else 'frameshifting'})",
         fontsize=8.5, color=INK_SOFT, va="top")
lab1, lab2, lab3 = f"PSI {L1}:", f"PSI {L2}:", "|dPSI|:"
w = max(len(lab1), len(lab2), len(lab3))
fig.text(LEFT, top - 0.52 / fig_h,
         f"{lab1:<{w}}  {fmt(mean(psi1), '.3f')}   "
         f"(n={sum(p is not None for p in psi1)}/{len(psi1)})\n"
         f"{lab2:<{w}}  {fmt(mean(psi2), '.3f')}   "
         f"(n={sum(p is not None for p in psi2)}/{len(psi2)})\n"
         f"{lab3:<{w}}  {fmt(abs(dpsi), '.3f')}      FDR {fmt(fdr, '.2e')}  {stars}",
         fontsize=9, color=INK, va="top", linespacing=1.6, family="DejaVu Sans Mono")

handles = [Line2D([], [], marker="s", linestyle="none", markersize=8, markerfacecolor=c,
                  markeredgecolor=c, label=f"{lab}  ({len(m)})") for lab, c, m in groups]
handles += [Line2D([], [], color=INK, lw=1.1, linestyle=(0, (3, 2)), label="Spliced region"),
            Line2D([], [], marker="s", linestyle="none", markersize=8, markerfacecolor="none",
                   markeredgecolor=INK_SOFT, label="UTR (hollow) / CDS (filled)")]
leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(RIGHT + 0.012, top),
                 frameon=False, fontsize=8, labelspacing=0.9, handletextpad=0.8)
for t in leg.get_texts():
    t.set_color(INK_SOFT)

OUTDIR.mkdir(parents=True, exist_ok=True)
for ext in ("pdf", "svg", "png"):  # transparent background
    fig.savefig(OUTDIR / f"{EVENT}.tracks.{ext}", dpi=200, transparent=True)
