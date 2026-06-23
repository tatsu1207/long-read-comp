"""
Generate final summary report combining all comparison results.

Outputs:
  - Combined summary table
  - Overview figure with key metrics across platforms
  - Functional profiling comparison (HUMAnN3 + AMR)
"""

import os
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial.distance import braycurtis

PLATFORMS = ["illumina", "pacbio", "ont"]
PLATFORM_LABELS = {"illumina": "NovaSeq", "pacbio": "PacBio HiFi", "ont": "ONT"}


def save_fig(fig, outdir, name, formats, dpi):
    for fmt in formats:
        fig.savefig(os.path.join(outdir, f"{name}.{fmt}"), dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def plot_humann_pathway_comparison(pa_file, outdir, formats, dpi, samples):
    """Compare pathway abundances across platforms."""
    df = pd.read_csv(pa_file, sep="\t", index_col=0)
    if df.empty:
        return

    # Remove unmapped/unintegrated rows
    df = df[~df.index.str.contains("UNMAPPED|UNINTEGRATED|\\|", na=False)]

    # Get top 20 pathways by mean abundance
    top_pathways = df.mean(axis=1).sort_values(ascending=False).head(20).index
    plot_df = df.loc[top_pathways]

    fig, ax = plt.subplots(figsize=(14, 8))
    sns.heatmap(plot_df, cmap="YlOrRd", ax=ax, xticklabels=True, yticklabels=True)
    ax.set_title("Top 20 Pathways (HUMAnN3 - Relative Abundance)")
    ax.tick_params(axis="y", labelsize=8)
    ax.tick_params(axis="x", labelsize=8, rotation=45)
    fig.tight_layout()
    save_fig(fig, outdir, "humann_top_pathways", formats, dpi)


def plot_amr_comparison(abricate_file, outdir, formats, dpi, samples):
    """Compare AMR gene detection across platforms."""
    df = pd.read_csv(abricate_file, sep="\t")
    if df.empty or len(df.columns) < 2:
        return

    # ABRicate summary format: first col is FILE, rest are genes
    df = df.set_index(df.columns[0])
    df.index = [os.path.basename(str(x)).replace(".tsv", "") for x in df.index]

    # Parse sample and platform
    records = []
    for idx in df.index:
        parts = idx.split("_")
        sample = parts[0]
        platform = "_".join(parts[1:])
        present = (df.loc[idx] != ".").sum()
        records.append({"sample": sample, "platform": PLATFORM_LABELS.get(platform, platform), "amr_genes": present})

    amr_df = pd.DataFrame(records)

    fig, ax = plt.subplots(figsize=(10, 6))
    sns.barplot(data=amr_df, x="sample", y="amr_genes", hue="platform", ax=ax)
    ax.set_ylabel("Number of AMR Genes Detected")
    ax.set_title("AMR Gene Detection by Platform (ABRicate)")
    fig.tight_layout()
    save_fig(fig, outdir, "amr_gene_counts", formats, dpi)


def create_overview_table(outdir, samples):
    """Create a summary table pulling from sub-results."""
    sections = []

    # Assembly stats
    asm_path = os.path.join(outdir, "..", "assembly", "assembly_stats_parsed.tsv")
    if os.path.exists(asm_path):
        sections.append(("Assembly", pd.read_csv(asm_path, sep="\t")))

    # MAG counts
    mag_path = os.path.join(outdir, "..", "mags", "mag_counts.tsv")
    if os.path.exists(mag_path):
        sections.append(("MAGs", pd.read_csv(mag_path, sep="\t")))

    # Write summary text
    with open(os.path.join(outdir, "summary.txt"), "w") as f:
        f.write("=" * 70 + "\n")
        f.write("SHOTGUN METAGENOMICS MULTI-PLATFORM COMPARISON SUMMARY\n")
        f.write("=" * 70 + "\n\n")
        f.write(f"Samples: {', '.join(samples)}\n")
        f.write(f"Platforms: NovaSeq (Illumina), PacBio HiFi, ONT\n")
        f.write(f"Taxonomy tools: Kraken2+Bracken, MetaPhlAn4\n")
        f.write(f"Assemblers: MEGAHIT, metaSPAdes (Illumina), hifiasm-meta (PacBio), metaFlye (ONT)\n\n")

        for name, df in sections:
            f.write(f"\n--- {name} ---\n")
            f.write(df.to_string(index=False))
            f.write("\n")


def main():
    outdir = snakemake.output.dir
    os.makedirs(outdir, exist_ok=True)
    formats = snakemake.params.formats
    dpi = snakemake.params.dpi
    samples = snakemake.params.samples

    # Functional comparisons
    plot_humann_pathway_comparison(str(snakemake.input.humann_pa), outdir, formats, dpi, samples)
    plot_amr_comparison(str(snakemake.input.amr_abricate), outdir, formats, dpi, samples)

    # Overview
    create_overview_table(outdir, samples)


main()
