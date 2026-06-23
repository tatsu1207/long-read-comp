#!/usr/bin/env python3
"""Plot chromosome vs plasmid vs virus contig length distributions from geNomad results."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path
from Bio import SeqIO

samples = ["C", "P", "DF"]
platforms = ["ont", "pacbio", "illumina"]
asm_dir = Path("results/assembly")
genomad_dir = Path("results/genomad_assemblies")

asm_paths = {
    "ont": lambda s: asm_dir / f"{s}_ont" / "contigs.fa",
    "pacbio": lambda s: asm_dir / f"{s}_pacbio" / "contigs.fa",
    "illumina": lambda s: asm_dir / f"{s}_illumina_megahit" / "contigs.fa",
}

fig, axes = plt.subplots(3, 3, figsize=(18, 12))

print(f"{'Sample':<8} {'Platform':<10} {'Class':<12} {'Count':>7} {'Total bp':>12} {'Median':>8} {'Mean':>8} {'Max':>10}")

for i, sample in enumerate(samples):
    for j, platform in enumerate(platforms):
        ax = axes[i][j]
        fasta = asm_paths[platform](sample)

        # Get all contig lengths
        all_contigs = {}
        for rec in SeqIO.parse(fasta, "fasta"):
            all_contigs[rec.id] = len(rec.seq)

        # Get plasmid and virus contig names
        plasmid_ids = set()
        virus_ids = set()
        psum = genomad_dir / f"{sample}_{platform}" / "contigs_summary" / "contigs_plasmid_summary.tsv"
        vsum = genomad_dir / f"{sample}_{platform}" / "contigs_summary" / "contigs_virus_summary.tsv"
        if psum.exists():
            df = pd.read_csv(psum, sep="\t")
            plasmid_ids = set(df["seq_name"])
        if vsum.exists():
            df = pd.read_csv(vsum, sep="\t")
            # virus seq_names may have |provirus suffixes
            virus_ids = set(df["seq_name"].str.split("|").str[0])

        chrom_lengths = np.array([v for k, v in all_contigs.items() if k not in plasmid_ids and k not in virus_ids])
        plasmid_lengths = np.array([all_contigs[k] for k in plasmid_ids if k in all_contigs])
        virus_lengths = np.array([all_contigs.get(k.split("|")[0], 0) for k in virus_ids if k.split("|")[0] in all_contigs])

        # Use common log-spaced bins
        all_lens = np.concatenate([chrom_lengths, plasmid_lengths, virus_lengths])
        bins = np.logspace(np.log10(max(all_lens.min(), 100)), np.log10(all_lens.max()), 60)

        for lengths, label, color in [
            (chrom_lengths, "Chromosome", "#4477AA"),
            (plasmid_lengths, "Plasmid", "#EE6677"),
            (virus_lengths, "Virus", "#228833"),
        ]:
            if len(lengths) > 0:
                ax.hist(lengths, bins=bins, alpha=0.55, label=f"{label} (n={len(lengths):,})",
                        color=color, edgecolor="black", linewidth=0.2)
                print(f"{sample:<8} {platform:<10} {label:<12} {len(lengths):>7,} {lengths.sum():>12,} {np.median(lengths):>8,.0f} {lengths.mean():>8,.0f} {lengths.max():>10,}")

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.legend(fontsize=7)
        ax.set_title(f"{sample} — {platform.upper()}", fontsize=10)
        if i == 2:
            ax.set_xlabel("Contig length (bp)")
        if j == 0:
            ax.set_ylabel("Count")

plt.suptitle("Contig length distribution by geNomad classification", fontsize=14, y=1.01)
plt.tight_layout()
plt.savefig("contig_class_length_hist.png", dpi=200, bbox_inches="tight")
print("\nSaved to contig_class_length_hist.png")
