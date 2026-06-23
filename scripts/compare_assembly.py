"""
Compare assembly statistics across platforms and assemblers.

Outputs:
  - Assembly metrics bar plots (N50, total length, # contigs)
  - Per-sample comparison grouped bar charts
"""

import os
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns


def save_fig(fig, outdir, name, formats, dpi):
    for fmt in formats:
        fig.savefig(os.path.join(outdir, f"{name}.{fmt}"), dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def parse_assembly_id(asmid):
    """Parse 'C_illumina_megahit' into sample, platform, assembler."""
    parts = asmid.split("_")
    sample = parts[0]
    if "megahit" in asmid:
        return sample, "NovaSeq", "MEGAHIT"
    elif "metaspades" in asmid:
        return sample, "NovaSeq", "metaSPAdes"
    elif "pacbio" in asmid:
        return sample, "PacBio HiFi", "hifiasm-meta"
    elif "ont" in asmid:
        return sample, "ONT", "metaFlye"
    return sample, "unknown", "unknown"


def main():
    outdir = snakemake.output.dir
    os.makedirs(outdir, exist_ok=True)
    formats = snakemake.params.formats
    dpi = snakemake.params.dpi

    df = pd.read_csv(snakemake.input.quast_summary, sep="\t")

    # Parse assembly IDs
    parsed = df["assembly"].apply(parse_assembly_id)
    df["sample"] = [p[0] for p in parsed]
    df["platform"] = [p[1] for p in parsed]
    df["assembler"] = [p[2] for p in parsed]

    # Convert numeric columns
    for col in ["contigs", "total_length", "largest_contig", "N50", "L50"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    # Save parsed table
    df.to_csv(os.path.join(outdir, "assembly_stats_parsed.tsv"), sep="\t", index=False)

    # ---- N50 comparison ----
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.barplot(data=df, x="sample", y="N50", hue="assembler", ax=ax)
    ax.set_ylabel("N50 (bp)")
    ax.set_title("Assembly N50 by Sample and Assembler")
    ax.ticklabel_format(style="sci", axis="y", scilimits=(0, 0))
    save_fig(fig, outdir, "n50_comparison", formats, dpi)

    # ---- Total length ----
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.barplot(data=df, x="sample", y="total_length", hue="assembler", ax=ax)
    ax.set_ylabel("Total Length (bp)")
    ax.set_title("Total Assembly Length by Sample and Assembler")
    ax.ticklabel_format(style="sci", axis="y", scilimits=(0, 0))
    save_fig(fig, outdir, "total_length_comparison", formats, dpi)

    # ---- Number of contigs ----
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.barplot(data=df, x="sample", y="contigs", hue="assembler", ax=ax)
    ax.set_ylabel("Number of Contigs")
    ax.set_title("Contig Count by Sample and Assembler")
    save_fig(fig, outdir, "contig_count_comparison", formats, dpi)

    # ---- Multi-metric panel per sample ----
    metrics = ["N50", "total_length", "contigs", "largest_contig"]
    metric_labels = ["N50 (bp)", "Total Length (bp)", "# Contigs", "Largest Contig (bp)"]

    for sample in df["sample"].unique():
        sdf = df[df["sample"] == sample]
        fig, axes = plt.subplots(1, 4, figsize=(18, 5))
        for ax, metric, label in zip(axes, metrics, metric_labels):
            sns.barplot(data=sdf, x="assembler", y=metric, ax=ax, palette="Set2")
            ax.set_ylabel(label)
            ax.set_xlabel("")
            ax.tick_params(axis="x", rotation=30)
        fig.suptitle(f"Assembly Metrics - {sample}")
        fig.tight_layout()
        save_fig(fig, outdir, f"metrics_{sample}", formats, dpi)


main()
