"""
Compare taxonomic profiles across platforms (Illumina, PacBio, ONT)
and tools (Kraken2+Bracken vs MetaPhlAn4).

Outputs:
  - Bray-Curtis distance heatmap (platform × platform per sample)
  - Alpha diversity bar plots (Shannon, Simpson)
  - Abundance correlation scatter plots (platform pairs)
  - Shared/unique taxa UpSet plots
  - Top taxa stacked bar plots
  - Kraken2 vs MetaPhlAn4 concordance
"""

import os
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial.distance import braycurtis
from scipy.stats import spearmanr

PLATFORMS = ["illumina", "pacbio", "ont"]
PLATFORM_LABELS = {"illumina": "NovaSeq", "pacbio": "PacBio HiFi", "ont": "ONT"}


def save_fig(fig, outdir, name, formats, dpi):
    for fmt in formats:
        fig.savefig(os.path.join(outdir, f"{name}.{fmt}"), dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def load_bracken(bracken_files, samples, platforms):
    """Load Bracken results into a sample×platform abundance matrix."""
    abundance = {}
    for sample in samples:
        for platform in platforms:
            fname = [f for f in bracken_files if f"{sample}_{platform}" in f][0]
            df = pd.read_csv(fname, sep="\t")
            abundance[f"{sample}_{platform}"] = df.set_index("name")["fraction_total_reads"]
    return pd.DataFrame(abundance).fillna(0)


def load_metaphlan(metaphlan_files, samples, platforms):
    """Load MetaPhlAn profiles into a sample×platform abundance matrix."""
    abundance = {}
    for sample in samples:
        for platform in platforms:
            fname = [f for f in metaphlan_files if f"{sample}_{platform}" in f][0]
            df = pd.read_csv(fname, sep="\t", comment="#")
            if len(df.columns) >= 2:
                # Filter to species level
                species = df[df.iloc[:, 0].str.contains(r"\|s__", na=False)].copy()
                if len(species) > 0:
                    species["taxon"] = species.iloc[:, 0].str.split("|").str[-1]
                    vals = species.set_index("taxon").iloc[:, 0].astype(float) / 100.0
                    abundance[f"{sample}_{platform}"] = vals
    return pd.DataFrame(abundance).fillna(0)


def shannon_diversity(abundances):
    """Calculate Shannon diversity index."""
    p = abundances[abundances > 0]
    return -np.sum(p * np.log(p))


def simpson_diversity(abundances):
    """Calculate Simpson diversity index (1 - D)."""
    return 1 - np.sum(abundances**2)


def plot_alpha_diversity(abundance_df, tool_name, outdir, formats, dpi, samples):
    """Plot alpha diversity (Shannon + Simpson) per sample per platform."""
    records = []
    for col in abundance_df.columns:
        sample, platform = col.rsplit("_", 1)
        vals = abundance_df[col]
        vals = vals / vals.sum() if vals.sum() > 0 else vals
        records.append({
            "sample": sample,
            "platform": PLATFORM_LABELS.get(platform, platform),
            "Shannon": shannon_diversity(vals),
            "Simpson": simpson_diversity(vals),
        })
    div_df = pd.DataFrame(records)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, metric in zip(axes, ["Shannon", "Simpson"]):
        sns.barplot(data=div_df, x="sample", y=metric, hue="platform", ax=ax)
        ax.set_title(f"{metric} Diversity ({tool_name})")
        ax.legend(title="Platform")
    fig.tight_layout()
    save_fig(fig, outdir, f"alpha_diversity_{tool_name.lower()}", formats, dpi)


def plot_braycurtis_heatmap(abundance_df, tool_name, outdir, formats, dpi, samples):
    """Plot Bray-Curtis distance heatmap between all sample-platform combos."""
    cols = abundance_df.columns.tolist()
    n = len(cols)
    dist_matrix = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            dist_matrix[i, j] = braycurtis(abundance_df.iloc[:, i], abundance_df.iloc[:, j])

    labels = [f"{c.rsplit('_', 1)[0]}\n{PLATFORM_LABELS.get(c.rsplit('_', 1)[1], c.rsplit('_', 1)[1])}" for c in cols]

    fig, ax = plt.subplots(figsize=(10, 8))
    sns.heatmap(
        pd.DataFrame(dist_matrix, index=labels, columns=labels),
        annot=True, fmt=".2f", cmap="RdYlBu_r", vmin=0, vmax=1, ax=ax,
    )
    ax.set_title(f"Bray-Curtis Dissimilarity ({tool_name})")
    fig.tight_layout()
    save_fig(fig, outdir, f"braycurtis_{tool_name.lower()}", formats, dpi)


def plot_top_taxa_barplot(abundance_df, tool_name, outdir, formats, dpi, top_n=20):
    """Stacked bar plot of top N taxa."""
    mean_abundance = abundance_df.mean(axis=1).sort_values(ascending=False)
    top_taxa = mean_abundance.head(top_n).index
    plot_df = abundance_df.loc[top_taxa].T
    plot_df["Other"] = 1 - plot_df.sum(axis=1)
    plot_df = plot_df.clip(lower=0)

    fig, ax = plt.subplots(figsize=(14, 6))
    plot_df.plot(kind="bar", stacked=True, ax=ax, colormap="tab20")
    ax.set_ylabel("Relative Abundance")
    ax.set_title(f"Top {top_n} Taxa ({tool_name})")
    ax.legend(bbox_to_anchor=(1.05, 1), loc="upper left", fontsize=7)
    fig.tight_layout()
    save_fig(fig, outdir, f"top_taxa_{tool_name.lower()}", formats, dpi)


def plot_platform_correlation(abundance_df, tool_name, outdir, formats, dpi, samples):
    """Scatter plots comparing abundance between platform pairs per sample."""
    platform_pairs = [("illumina", "pacbio"), ("illumina", "ont"), ("pacbio", "ont")]

    for sample in samples:
        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        for ax, (p1, p2) in zip(axes, platform_pairs):
            c1, c2 = f"{sample}_{p1}", f"{sample}_{p2}"
            if c1 in abundance_df.columns and c2 in abundance_df.columns:
                x = abundance_df[c1]
                y = abundance_df[c2]
                mask = (x > 0) | (y > 0)
                x, y = x[mask], y[mask]
                ax.scatter(x, y, alpha=0.5, s=10)
                if len(x) > 2:
                    rho, pval = spearmanr(x, y)
                    ax.set_title(f"{PLATFORM_LABELS[p1]} vs {PLATFORM_LABELS[p2]}\nρ={rho:.3f}")
                ax.set_xlabel(PLATFORM_LABELS[p1])
                ax.set_ylabel(PLATFORM_LABELS[p2])
                ax.set_xscale("log")
                ax.set_yscale("log")
        fig.suptitle(f"Abundance Correlation - {sample} ({tool_name})")
        fig.tight_layout()
        save_fig(fig, outdir, f"correlation_{sample}_{tool_name.lower()}", formats, dpi)


def plot_tool_concordance(bracken_df, metaphlan_df, outdir, formats, dpi, samples):
    """Compare Kraken2+Bracken vs MetaPhlAn4 for each sample-platform."""
    shared_cols = sorted(set(bracken_df.columns) & set(metaphlan_df.columns))
    if not shared_cols:
        return

    fig, axes = plt.subplots(1, len(shared_cols), figsize=(5 * len(shared_cols), 5))
    if len(shared_cols) == 1:
        axes = [axes]

    for ax, col in zip(axes, shared_cols):
        # Match taxa by name (best effort)
        br = bracken_df[col].copy()
        mp = metaphlan_df[col].copy()
        # Clean MetaPhlAn names
        mp.index = mp.index.str.replace("s__", "").str.replace("_", " ")

        shared_taxa = sorted(set(br.index) & set(mp.index))
        if shared_taxa:
            x = br.loc[shared_taxa]
            y = mp.loc[shared_taxa]
            ax.scatter(x, y, alpha=0.5, s=10)
            if len(shared_taxa) > 2:
                rho, _ = spearmanr(x, y)
                ax.set_title(f"{col}\nρ={rho:.3f}, shared={len(shared_taxa)}")
        ax.set_xlabel("Kraken2+Bracken")
        ax.set_ylabel("MetaPhlAn4")
        ax.set_xscale("log")
        ax.set_yscale("log")

    fig.suptitle("Kraken2+Bracken vs MetaPhlAn4 Concordance")
    fig.tight_layout()
    save_fig(fig, outdir, "tool_concordance", formats, dpi)


def main():
    outdir = snakemake.output.dir
    os.makedirs(outdir, exist_ok=True)

    formats = snakemake.params.formats
    dpi = snakemake.params.dpi
    samples = snakemake.params.samples

    bracken_files = [str(f) for f in snakemake.input.bracken]
    metaphlan_files = [str(f) for f in snakemake.input.metaphlan]

    bracken_df = load_bracken(bracken_files, samples, PLATFORMS)
    metaphlan_df = load_metaphlan(metaphlan_files, samples, PLATFORMS)

    # Save abundance tables
    bracken_df.to_csv(os.path.join(outdir, "bracken_abundance_matrix.tsv"), sep="\t")
    metaphlan_df.to_csv(os.path.join(outdir, "metaphlan_abundance_matrix.tsv"), sep="\t")

    # Plots
    for df, name in [(bracken_df, "Kraken2_Bracken"), (metaphlan_df, "MetaPhlAn4")]:
        if df.shape[1] > 0:
            plot_alpha_diversity(df, name, outdir, formats, dpi, samples)
            plot_braycurtis_heatmap(df, name, outdir, formats, dpi, samples)
            plot_top_taxa_barplot(df, name, outdir, formats, dpi)
            plot_platform_correlation(df, name, outdir, formats, dpi, samples)

    plot_tool_concordance(bracken_df, metaphlan_df, outdir, formats, dpi, samples)


main()
