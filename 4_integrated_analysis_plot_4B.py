#!/usr/bin/env python3
"""
Sashimi plot of a single rMATS-turbo splicing event (Fig. 4B: MZB1_A3SS_39165), 
with replicates averaged into one track per condition.

Requires: Python 3.10, pandas 2.3, rmats2sashimiplot 3.0.0, samtools 1.21
"""
import subprocess
from pathlib import Path

import pandas as pd

# ── Inputs ────────────────────────────────────────────────────────────────────
EVENT = "MZB1_A3SS_39165"   # <geneSymbol>_<event type>_<rMATS ID>

RMATS_DIR = Path(
    # rmats-turbo output directory (contains <event type>.MATS.JC.txt)
)
B1_BAMS = [
    # bam files from rmats-turbo output, group 1 (same order as rMATS --b1)
]
B2_BAMS = [
    # bam files from rmats-turbo output, group 2 (same order as rMATS --b2)
]
L1, L2 = "Before", "After"  # group labels
OUTDIR = Path(f"sashimi_{EVENT}")

# ── 1. Extract the event row from the rMATS table ─────────────────────────────
gene, event_type, event_id = EVENT.rsplit("_", 2)
OUTDIR.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(RMATS_DIR / f"{event_type}.MATS.JC.txt", sep="\t", dtype=str)
for col in ("GeneID", "geneSymbol"):
    df[col] = df[col].str.strip('"')
row = df[df.iloc[:, 0] == event_id]
assert len(row) == 1 and row["geneSymbol"].iloc[0] == gene, f"{EVENT} not found"

# rMATS tables have two 'ID' columns; pandas renames the second to 'ID.1'
event_file = OUTDIR / f"{EVENT}.rmats_event.txt"
row.rename(columns={"ID.1": "ID"}).to_csv(event_file, sep="\t", index=False)

# ── 2. Group file: average replicates into one track per condition ────────────
n1, n2 = len(B1_BAMS), len(B2_BAMS)
group_file = OUTDIR / f"{EVENT}.group_info.gf"
group_file.write_text(
    f"{L1}:{','.join(str(i) for i in range(1, n1 + 1))}\n"
    f"{L2}:{','.join(str(i) for i in range(n1 + 1, n1 + n2 + 1))}\n"
)

# ── 3. Plot ───────────────────────────────────────────────────────────────────
subprocess.run([
    "rmats2sashimiplot",
    "--b1", ",".join(map(str, B1_BAMS)), "--b2", ",".join(map(str, B2_BAMS)),
    "--l1", L1, "--l2", L2,
    "--event-type", event_type, "-e", str(event_file),
    "--group-info", str(group_file),
    "--exon_s", "1", "--intron_s", "5", "--min-counts", "0",
    "--fig-height", "5", "--fig-width", "8",
    "-o", str(OUTDIR),
], check=True)
