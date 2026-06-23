#!/usr/bin/env python3
"""Plot read length distribution histogram from fastq.gz files (ONT/PacBio)."""

import argparse
import gzip
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def get_read_lengths(fastq_gz_path):
    """Extract read lengths from a fastq.gz file."""
    lengths = []
    with gzip.open(fastq_gz_path, "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 1:  # sequence line
                lengths.append(len(line.strip()))
    return lengths


def main():
    parser = argparse.ArgumentParser(
        description="Plot read length distribution from fastq.gz files"
    )
    parser.add_argument("fastq_files", nargs="+", help="Input fastq.gz file(s)")
    parser.add_argument("-o", "--output", default="read_length_hist.png",
                        help="Output plot file (default: read_length_hist.png)")
    parser.add_argument("-b", "--bins", type=int, default=100,
                        help="Number of histogram bins (default: 100)")
    parser.add_argument("--log", action="store_true",
                        help="Use log scale on y-axis")
    parser.add_argument("--max-len", type=int, default=None,
                        help="Max read length to display (truncates x-axis)")
    args = parser.parse_args()

    fig, ax = plt.subplots(figsize=(12, 6))

    for fpath in args.fastq_files:
        if not Path(fpath).exists():
            print(f"Error: {fpath} not found", file=sys.stderr)
            sys.exit(1)

        label = Path(fpath).name
        print(f"Reading {label}...")
        lengths = get_read_lengths(fpath)

        if not lengths:
            print(f"Warning: no reads found in {label}", file=sys.stderr)
            continue

        lengths = np.array(lengths)
        n50_idx = np.searchsorted(np.cumsum(np.sort(lengths)[::-1]),
                                  lengths.sum() / 2)
        n50 = np.sort(lengths)[::-1][n50_idx]

        stats = (f"{label}\n"
                 f"  Reads: {len(lengths):,} | "
                 f"Mean: {lengths.mean():,.0f} | "
                 f"Median: {np.median(lengths):,.0f} | "
                 f"N50: {n50:,} | "
                 f"Max: {lengths.max():,}")
        print(stats)

        plot_lengths = lengths[lengths <= args.max_len] if args.max_len else lengths
        ax.hist(plot_lengths, bins=args.bins, alpha=0.6, label=label, edgecolor="black",
                linewidth=0.3)

    ax.set_xlabel("Read Length (bp)", fontsize=12)
    ax.set_ylabel("Number of Reads", fontsize=12)
    ax.set_title("Read Length Distribution", fontsize=14)
    if args.log:
        ax.set_yscale("log")
    ax.legend()
    plt.tight_layout()
    plt.savefig(args.output, dpi=200)
    print(f"Saved to {args.output}")


if __name__ == "__main__":
    main()
