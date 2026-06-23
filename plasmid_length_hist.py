#!/usr/bin/env python3
"""Plot plasmid contig length distribution from geNomad results."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

samples = ["C", "P", "DF"]
platforms = ["ont", "pacbio", "illumina"]
base_dir = Path("results/genomad_assemblies")

fig, axes = plt.subplots(3, 1, figsize=(14, 12), sharex=False)

for i, sample in enumerate(samples):
    ax = axes[i]
    for platform in platforms:
        tsv = base_dir / f"{sample}_{platform}" / "contigs_summary" / "contigs_plasmid_summary.tsv"
        if not tsv.exists():
            continue
        df = pd.read_csv(tsv, sep="\t")
        if df.empty:
            continue
        lengths = df["length"].values
        label = f"{platform.upper()} (n={len(lengths):,}, median={np.median(lengths):,.0f} bp)"
        ax.hist(lengths, bins=80, alpha=0.55, label=label, edgecolor="black", linewidth=0.3)

    ax.set_ylabel("Number of contigs")
    ax.set_title(f"Sample {sample} — Plasmid contig length distribution")
    ax.legend()
    ax.set_yscale("log")

axes[-1].set_xlabel("Contig length (bp)")
plt.tight_layout()
plt.savefig("plasmid_length_hist.png", dpi=200)
print("Saved to plasmid_length_hist.png")

# Also print summary stats
print("\nSummary statistics:")
print(f"{'Sample':<8} {'Platform':<10} {'Count':>6} {'Min':>8} {'Median':>8} {'Mean':>8} {'Max':>10}")
for sample in samples:
    for platform in platforms:
        tsv = base_dir / f"{sample}_{platform}" / "contigs_summary" / "contigs_plasmid_summary.tsv"
        if not tsv.exists():
            continue
        df = pd.read_csv(tsv, sep="\t")
        if df.empty:
            continue
        L = df["length"]
        print(f"{sample:<8} {platform:<10} {len(L):>6,} {L.min():>8,} {np.median(L):>8,.0f} {L.mean():>8,.0f} {L.max():>10,}")
