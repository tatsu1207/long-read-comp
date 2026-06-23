"""
Compare MAG recovery across platforms.

Outputs:
  - MAG quality scatter plots (completeness vs contamination)
  - High-quality MAG count comparison
  - Shared MAG heatmap from dRep results
  - GTDB-Tk taxonomy summary
"""

import os
import glob
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

PLATFORMS = ["illumina", "pacbio", "ont"]
PLATFORM_LABELS = {"illumina": "NovaSeq", "pacbio": "PacBio HiFi", "ont": "ONT"}


def save_fig(fig, outdir, name, formats, dpi):
    for fmt in formats:
        fig.savefig(os.path.join(outdir, f"{name}.{fmt}"), dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def load_checkm_results(checkm_files, samples):
    """Load all CheckM2 results and annotate with sample/platform."""
    all_dfs = []
    for f in checkm_files:
        parts = f.replace("results/binning/", "").replace("/checkm2/quality_report.tsv", "")
        sample = parts.split("_")[0]
        platform = "_".join(parts.split("_")[1:])

        df = pd.read_csv(f, sep="\t")
        df["sample"] = sample
        df["platform"] = PLATFORM_LABELS.get(platform, platform)
        df["sample_platform"] = f"{sample}_{platform}"
        all_dfs.append(df)

    return pd.concat(all_dfs, ignore_index=True) if all_dfs else pd.DataFrame()


def plot_quality_scatter(checkm_df, outdir, formats, dpi):
    """Scatter plot: completeness vs contamination, colored by platform."""
    if checkm_df.empty:
        return

    fig, ax = plt.subplots(figsize=(10, 8))
    sns.scatterplot(
        data=checkm_df, x="Completeness", y="Contamination",
        hue="platform", style="sample", s=60, alpha=0.7, ax=ax,
    )
    # Quality thresholds
    ax.axvline(x=90, color="green", linestyle="--", alpha=0.5, label="HQ: comp≥90%")
    ax.axhline(y=5, color="red", linestyle="--", alpha=0.5, label="HQ: cont≤5%")
    ax.axvline(x=50, color="orange", linestyle="--", alpha=0.3, label="MQ: comp≥50%")
    ax.axhline(y=10, color="orange", linestyle="--", alpha=0.3, label="MQ: cont≤10%")
    ax.set_xlim(0, 105)
    ax.set_ylim(-1, max(checkm_df["Contamination"].max() * 1.1, 20))
    ax.set_title("MAG Quality (CheckM2)")
    ax.legend(bbox_to_anchor=(1.05, 1), loc="upper left")
    fig.tight_layout()
    save_fig(fig, outdir, "mag_quality_scatter", formats, dpi)


def plot_mag_counts(checkm_df, outdir, formats, dpi):
    """Bar plot: number of HQ/MQ MAGs per sample per platform."""
    if checkm_df.empty:
        return

    records = []
    for (sample, platform), grp in checkm_df.groupby(["sample", "platform"]):
        hq = ((grp["Completeness"] >= 90) & (grp["Contamination"] <= 5)).sum()
        mq = ((grp["Completeness"] >= 50) & (grp["Contamination"] <= 10)).sum() - hq
        records.append({"sample": sample, "platform": platform, "High Quality": hq, "Medium Quality": mq})

    count_df = pd.DataFrame(records)
    count_df_melted = count_df.melt(
        id_vars=["sample", "platform"], value_vars=["High Quality", "Medium Quality"],
        var_name="quality", value_name="count",
    )

    fig, ax = plt.subplots(figsize=(12, 6))
    x_labels = [f"{r['sample']}\n{r['platform']}" for _, r in count_df.iterrows()]

    # Stacked bars
    bottom = np.zeros(len(count_df))
    colors = {"High Quality": "#2ecc71", "Medium Quality": "#f39c12"}
    for quality in ["High Quality", "Medium Quality"]:
        vals = count_df[quality].values
        ax.bar(range(len(count_df)), vals, bottom=bottom, label=quality, color=colors[quality])
        bottom += vals

    ax.set_xticks(range(len(count_df)))
    ax.set_xticklabels(x_labels, rotation=45, ha="right")
    ax.set_ylabel("Number of MAGs")
    ax.set_title("MAG Recovery by Platform")
    ax.legend()
    fig.tight_layout()
    save_fig(fig, outdir, "mag_counts", formats, dpi)

    # Save table
    count_df.to_csv(os.path.join(outdir, "mag_counts.tsv"), sep="\t", index=False)


def analyze_drep(drep_dir, outdir, formats, dpi):
    """Analyze dRep results to find shared/unique MAGs across platforms."""
    cdb_path = os.path.join(drep_dir, "data_tables", "Cdb.csv")
    if not os.path.exists(cdb_path):
        return

    cdb = pd.read_csv(cdb_path)
    # Parse platform from genome name
    cdb["platform"] = cdb["genome"].apply(
        lambda x: "NovaSeq" if "illumina" in x else ("PacBio HiFi" if "pacbio" in x else "ONT")
    )
    cdb["sample"] = cdb["genome"].apply(lambda x: x.split("_")[0])

    # Count clusters per platform
    cluster_platform = cdb.groupby("secondary_cluster")["platform"].apply(set).reset_index()
    cluster_platform["n_platforms"] = cluster_platform["platform"].apply(len)
    cluster_platform["platforms"] = cluster_platform["platform"].apply(lambda x: ", ".join(sorted(x)))

    summary = cluster_platform["platforms"].value_counts()
    summary.to_csv(os.path.join(outdir, "drep_shared_mags.tsv"), sep="\t")

    if len(summary) > 0:
        fig, ax = plt.subplots(figsize=(10, 6))
        summary.plot(kind="barh", ax=ax, color="steelblue")
        ax.set_xlabel("Number of MAG Clusters")
        ax.set_ylabel("Platform Combination")
        ax.set_title("Shared MAG Clusters Across Platforms (dRep)")
        fig.tight_layout()
        save_fig(fig, outdir, "drep_shared_mags", formats, dpi)


def main():
    outdir = snakemake.output.dir
    os.makedirs(outdir, exist_ok=True)
    formats = snakemake.params.formats
    dpi = snakemake.params.dpi
    samples = snakemake.params.samples

    checkm_files = [str(f) for f in snakemake.input.checkm]
    drep_dir = str(snakemake.input.drep)

    checkm_df = load_checkm_results(checkm_files, samples)

    if not checkm_df.empty:
        checkm_df.to_csv(os.path.join(outdir, "all_checkm2_results.tsv"), sep="\t", index=False)
        plot_quality_scatter(checkm_df, outdir, formats, dpi)
        plot_mag_counts(checkm_df, outdir, formats, dpi)

    analyze_drep(drep_dir, outdir, formats, dpi)


main()
