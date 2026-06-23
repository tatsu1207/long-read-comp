#!/usr/bin/env python3
"""Generate all main figures and tables for the manuscript."""

import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import os
import glob

plt.rcParams.update({
    'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
    'figure.dpi': 300, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.3
})

OUTDIR = 'long/figures'
os.makedirs(OUTDIR, exist_ok=True)

SAMPLES = ['C', 'P', 'DF']
SAMPLE_LABELS = {'C': 'Cattle', 'P': 'Pig', 'DF': 'Human'}
STRATEGIES = ['illumina_megahit', 'ont', 'pacbio', 'hybrid_ont', 'hybrid_pacbio', 'operams_ont', 'operams_pacbio']
STRATEGY_LABELS = {
    'illumina_megahit': 'MEGAHIT\n(Illumina)',
    'ont': 'metaFlye\n(ONT)',
    'pacbio': 'hifiasm\n(PacBio)',
    'hybrid_ont': 'metaSPAdes\n(Ill+ONT)',
    'hybrid_pacbio': 'metaSPAdes\n(Ill+PacBio)',
    'operams_ont': 'OPERA-MS\n(Ill+ONT)',
    'operams_pacbio': 'OPERA-MS\n(Ill+PacBio)',
}
STRATEGY_SHORT = {
    'illumina_megahit': 'MEGAHIT',
    'ont': 'metaFlye',
    'pacbio': 'hifiasm-meta',
    'hybrid_ont': 'mSPAdes+ONT',
    'hybrid_pacbio': 'mSPAdes+PB',
    'operams_ont': 'OPERA+ONT',
    'operams_pacbio': 'OPERA+PB',
}
STRATEGY_COLORS = {
    'illumina_megahit': '#4477AA',
    'ont': '#EE6677',
    'pacbio': '#228833',
    'hybrid_ont': '#CCBB44',
    'hybrid_pacbio': '#66CCEE',
    'operams_ont': '#AA3377',
    'operams_pacbio': '#BBBBBB',
}

# ============================================================
# Fig 1: Taxonomic composition barplots (phylum level)
# ============================================================
print("Generating Fig 1: Taxonomy...")

def parse_kreport_phylum(filepath):
    phyla = {}
    with open(filepath) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 6 and parts[3].strip() == 'P':
                pct = float(parts[0].strip())
                name = parts[5].strip()
                phyla[name] = pct
    return phyla

tax_data = []
for s in SAMPLES:
    for p in ['illumina', 'ont', 'pacbio']:
        kreport = f'results/taxonomy/kraken2/{s}_{p}.kreport'
        if os.path.exists(kreport):
            phyla = parse_kreport_phylum(kreport)
            for phylum, pct in phyla.items():
                tax_data.append({'Sample': SAMPLE_LABELS[s], 'Platform': p.upper().replace('ILLUMINA','Illumina').replace('ONT','ONT').replace('PACBIO','PacBio'), 'Phylum': phylum, 'Abundance': pct})

df_tax = pd.DataFrame(tax_data)
# Top 10 phyla
top_phyla = df_tax.groupby('Phylum')['Abundance'].sum().nlargest(10).index.tolist()
df_tax['Phylum'] = df_tax['Phylum'].apply(lambda x: x if x in top_phyla else 'Other')
df_tax = df_tax.groupby(['Sample', 'Platform', 'Phylum'], as_index=False)['Abundance'].sum()

# Normalize to 100% (exclude unclassified)
for (sample, platform), grp in df_tax.groupby(['Sample', 'Platform']):
    total = grp['Abundance'].sum()
    if total > 0:
        df_tax.loc[grp.index, 'Abundance'] = grp['Abundance'] / total * 100

phylum_colors = sns.color_palette('Set3', len(top_phyla) + 1)
phylum_cmap = {p: phylum_colors[i] for i, p in enumerate(top_phyla + ['Other'])}

fig, axes = plt.subplots(1, 3, figsize=(12, 5), sharey=True)
platforms = ['Illumina', 'ONT', 'PacBio']
for idx, sample in enumerate(['Cattle', 'Pig', 'Human']):
    ax = axes[idx]
    sub = df_tax[df_tax['Sample'] == sample]
    pivot = sub.pivot_table(index='Platform', columns='Phylum', values='Abundance', fill_value=0)
    pivot = pivot.reindex(platforms)
    ordered_phyla = [p for p in top_phyla + ['Other'] if p in pivot.columns]
    pivot = pivot[ordered_phyla]
    pivot.plot(kind='bar', stacked=True, ax=ax, color=[phylum_cmap[p] for p in ordered_phyla], width=0.7, legend=False)
    ax.set_title(sample, fontweight='bold')
    ax.set_xlabel('')
    ax.set_ylabel('Relative abundance (%)' if idx == 0 else '')
    ax.set_xticklabels(platforms, rotation=0)

handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc='lower center', ncol=4, bbox_to_anchor=(0.5, -0.15))
# title removed for journal submission
plt.tight_layout(rect=[0, 0, 0.98, 1])
plt.savefig(f'{OUTDIR}/fig2_taxonomy.png', bbox_inches='tight')
plt.savefig(f'{OUTDIR}/fig2_taxonomy.pdf', bbox_inches='tight')
plt.close()

# ============================================================
# Fig 2: Contig classification stacked bar (chromosome/plasmid/virus)
# ============================================================
print("Generating Fig 2: Mobilome classification...")

mob_data = []
for s in SAMPLES:
    for strat in STRATEGIES:
        label = f'{s}_{strat}'
        # Get total assembly size
        quast_dir = f'results/assembly/{label}/quast'
        total_bp = 0
        report = f'{quast_dir}/report.tsv'
        if os.path.exists(report):
            with open(report) as f:
                for line in f:
                    if line.startswith('Total length (>= 0 bp)'):
                        total_bp = int(line.strip().split('\t')[1])

        pfile = f'results/genomad_assemblies/{label}/contigs_summary/contigs_plasmid_summary.tsv'
        vfile = f'results/genomad_assemblies/{label}/contigs_summary/contigs_virus_summary.tsv'
        pbp = vbp = 0
        if os.path.exists(pfile):
            df_p = pd.read_csv(pfile, sep='\t')
            pbp = df_p['length'].sum() if 'length' in df_p.columns else 0
        if os.path.exists(vfile):
            df_v = pd.read_csv(vfile, sep='\t')
            vbp = df_v['length'].sum() if 'length' in df_v.columns else 0
        chrom_bp = max(0, total_bp - pbp - vbp)
        mob_data.append({'Sample': SAMPLE_LABELS[s], 'Strategy': strat,
                         'Chromosome': chrom_bp/1e6, 'Plasmid': pbp/1e6, 'Virus': vbp/1e6})

df_mob = pd.DataFrame(mob_data)

# Fig 3: Merged mobilome (A: Chromosome, B: Plasmid, C: Prophage)
fig3_contents = [
    ('Chromosome', '#4477AA', 'Chromosome content (Mb)'),
    ('Plasmid', '#EE6677', 'Plasmid content (Mb)'),
    ('Virus', '#228833', 'Prophage content (Mb)'),
]
panel_labels = ['A', 'B', 'C']

# Individual panels
for content_col, color, ylabel in fig3_contents:
    fig, axes = plt.subplots(1, 3, figsize=(14, 5), sharey=False)
    for idx, sample in enumerate(['Cattle', 'Pig', 'Human']):
        ax = axes[idx]
        sub = df_mob[df_mob['Sample'] == sample]
        x = np.arange(len(STRATEGIES))
        ax.bar(x, sub[content_col].values, 0.6, color=color)
        ax.set_xticks(x)
        ax.set_xticklabels([STRATEGY_SHORT[s] for s in STRATEGIES], rotation=45, ha='right', fontsize=10)
        ax.set_title(sample, fontweight='bold', fontsize=14)
        ax.set_ylabel(ylabel if idx == 0 else '', fontsize=12)
        ax.tick_params(axis='y', labelsize=10)
    plt.tight_layout(rect=[0, 0, 0.98, 1])
    suffix_map = {'Chromosome': ('a', 'chromosome'), 'Plasmid': ('b', 'plasmid'), 'Virus': ('c', 'virus')}
    letter, suffix = suffix_map[content_col]
    for ext in ['png', 'pdf', 'tiff']:
        plt.savefig(f'{OUTDIR}/fig3{letter}_{suffix}.{ext}', bbox_inches='tight')
    plt.close()

# Merged 3-row figure
fig, all_axes = plt.subplots(3, 3, figsize=(16, 14))
for row, (content_col, color, ylabel) in enumerate(fig3_contents):
    for col, sample in enumerate(['Cattle', 'Pig', 'Human']):
        ax = all_axes[row][col]
        sub = df_mob[df_mob['Sample'] == sample]
        x = np.arange(len(STRATEGIES))
        ax.bar(x, sub[content_col].values, 0.6, color=color)
        ax.set_xticks(x)
        ax.set_xticklabels([STRATEGY_SHORT[s] for s in STRATEGIES], rotation=45, ha='right', fontsize=10)
        if row == 0:
            ax.set_title(sample, fontweight='bold', fontsize=14)
        if col == 0:
            ax.set_ylabel(ylabel, fontsize=12)
            ax.text(-0.25, 1.05, panel_labels[row], transform=ax.transAxes, fontsize=16, fontweight='bold', va='bottom')
        ax.tick_params(axis='both', labelsize=10)
plt.tight_layout()
for ext in ['png', 'pdf', 'tiff']:
    plt.savefig(f'{OUTDIR}/fig3_mobilome.{ext}', bbox_inches='tight')
plt.close()

# ============================================================
# Fig 3: Plasmid contig length distribution
# ============================================================
print("Generating Fig 3: Plasmid length distribution...")

plen_data = []
for s in SAMPLES:
    for strat in STRATEGIES:
        label = f'{s}_{strat}'
        pfile = f'results/genomad_assemblies/{label}/contigs_summary/contigs_plasmid_summary.tsv'
        if os.path.exists(pfile):
            df_p = pd.read_csv(pfile, sep='\t')
            if 'length' in df_p.columns:
                for length in df_p['length']:
                    plen_data.append({'Sample': SAMPLE_LABELS[s], 'Strategy': STRATEGY_SHORT[strat], 'Length': length/1000, 'strategy_key': strat})

df_plen = pd.DataFrame(plen_data)

fig, axes = plt.subplots(1, 3, figsize=(14, 5), sharey=True)
for idx, sample in enumerate(['Cattle', 'Pig', 'Human']):
    ax = axes[idx]
    sub = df_plen[df_plen['Sample'] == sample]
    strats_order = [STRATEGY_SHORT[s] for s in STRATEGIES]
    sns.boxplot(data=sub, x='Strategy', y='Length', order=strats_order, ax=ax,
                palette=[STRATEGY_COLORS[s] for s in STRATEGIES], fliersize=1, linewidth=0.8)
    ax.set_title(sample, fontweight='bold')
    ax.set_ylabel('Plasmid contig length (kb)' if idx == 0 else '')
    ax.set_xlabel('')
    ax.set_ylim(0, min(200, sub['Length'].quantile(0.99) * 1.2) if len(sub) > 0 else 200)
    ax.set_xticklabels(strats_order, rotation=45, ha='right', fontsize=7)

# title removed for journal submission
plt.tight_layout(rect=[0, 0, 0.98, 1])
plt.savefig(f'{OUTDIR}/fig4_plasmid_length.png', bbox_inches='tight')
plt.savefig(f'{OUTDIR}/fig4_plasmid_length.pdf', bbox_inches='tight')
plt.close()

# ============================================================
# Fig 4: ARG heatmap — drug class × assembly strategy
# ============================================================
print("Generating Fig 4: ARG heatmap...")

def dedup_hifiasm(df_amr, contig_col):
    """Deduplicate hifiasm-meta haplotype contigs by collapsing to subgraph level."""
    df_amr = df_amr.copy()
    df_amr['_subgraph'] = df_amr[contig_col].str.replace(r'\.ctg.*', '', regex=True)
    return df_amr

amr_data = []
for s in SAMPLES:
    for strat in STRATEGIES:
        label = f'{s}_{strat}'
        f = f'results/amrfinder_plasmids/{label}_plasmid_amr.tsv'
        if os.path.exists(f):
            try:
                df_amr = pd.read_csv(f, sep='\t', comment='#')
                if 'Subclass' in df_amr.columns:
                    col = 'Subclass'
                elif 'Class' in df_amr.columns:
                    col = 'Class'
                else:
                    col = df_amr.columns[11] if len(df_amr.columns) > 11 else None
                if col and len(df_amr) > 0:
                    contig_col = df_amr.columns[1]
                    # Deduplicate hifiasm haplotypes: unique (subgraph, gene, class) combos
                    if strat == 'pacbio':
                        df_amr = dedup_hifiasm(df_amr, contig_col)
                        df_amr = df_amr.drop_duplicates(subset=['_subgraph', 'Element symbol', col])
                    for cls in df_amr[col].dropna().unique():
                        count = (df_amr[col] == cls).sum()
                        amr_data.append({'Sample': SAMPLE_LABELS[s], 'Strategy': STRATEGY_SHORT[strat],
                                         'Drug_class': cls, 'Count': count, 'strategy_key': strat})
            except Exception:
                pass

df_amr_all = pd.DataFrame(amr_data)
if len(df_amr_all) > 0:
    fig, axes = plt.subplots(1, 3, figsize=(16, 8), sharey=True)
    for idx, sample in enumerate(['Cattle', 'Pig', 'Human']):
        ax = axes[idx]
        sub = df_amr_all[df_amr_all['Sample'] == sample]
        if len(sub) > 0:
            pivot = sub.pivot_table(index='Drug_class', columns='Strategy', values='Count', fill_value=0, aggfunc='sum')
            strat_order = [STRATEGY_SHORT[s] for s in STRATEGIES if STRATEGY_SHORT[s] in pivot.columns]
            pivot = pivot.reindex(columns=strat_order)
            # Top 15 drug classes
            top_classes = pivot.sum(axis=1).nlargest(15).index
            pivot = pivot.loc[top_classes]
            from matplotlib.colors import LogNorm
            # Use log scale to prevent outliers from washing out the color range
            vmax = max(pivot.max().max(), 1)
            sns.heatmap(pivot, ax=ax, cmap='YlOrRd', annot=True, fmt='g', linewidths=0.5,
                        cbar=idx == 2, annot_kws={'size': 7},
                        norm=LogNorm(vmin=1, vmax=vmax),
                        vmin=0.5)
            ax.set_title(sample, fontweight='bold')
            ax.set_ylabel('Drug class' if idx == 0 else '')
            ax.set_xlabel('')
            ax.tick_params(axis='x', rotation=45)

    # title removed for journal submission
    plt.tight_layout()
    plt.savefig(f'{OUTDIR}/fig5_arg_heatmap.png', bbox_inches='tight')
    plt.savefig(f'{OUTDIR}/fig5_arg_heatmap.pdf', bbox_inches='tight')
    plt.close()

# ============================================================
# Fig 5: Multi-drug resistance — ARG co-occurrence on plasmids
# ============================================================
print("Generating Fig 5: MDR plasmids...")

mdr_data = []
for s in SAMPLES:
    for strat in STRATEGIES:
        label = f'{s}_{strat}'
        f = f'results/amrfinder_plasmids/{label}_plasmid_amr.tsv'
        if os.path.exists(f):
            try:
                df_amr = pd.read_csv(f, sep='\t', comment='#')
                if len(df_amr) > 0:
                    col = 'Subclass' if 'Subclass' in df_amr.columns else ('Class' if 'Class' in df_amr.columns else df_amr.columns[11] if len(df_amr.columns) > 11 else None)
                    contig_col = df_amr.columns[1] if len(df_amr.columns) > 1 else None
                    gene_col = 'Element symbol' if 'Element symbol' in df_amr.columns else (df_amr.columns[6] if len(df_amr.columns) > 6 else None)
                    if col and contig_col:
                        # For hifiasm-meta: group by subgraph instead of contig
                        if strat == 'pacbio':
                            df_amr = dedup_hifiasm(df_amr, contig_col)
                            group_col = '_subgraph'
                        else:
                            group_col = contig_col
                        contig_classes = df_amr.groupby(group_col)[col].apply(lambda x: set(x.dropna())).reset_index()
                        contig_classes['n_classes'] = contig_classes[col].apply(len)
                        mdr_contigs = contig_classes[contig_classes['n_classes'] >= 2]
                        unique_genes = df_amr[gene_col].nunique() if gene_col else 0
                        drug_classes = df_amr[col].nunique()
                        mdr_data.append({
                            'Sample': SAMPLE_LABELS[s],
                            'Strategy': STRATEGY_SHORT[strat],
                            'MDR_plasmids': len(mdr_contigs),
                            'Unique_genes': unique_genes,
                            'Drug_classes': drug_classes,
                            'strategy_key': strat
                        })
            except Exception:
                pass

df_mdr = pd.DataFrame(mdr_data)
if len(df_mdr) > 0:
    fig, axes = plt.subplots(2, 3, figsize=(14, 8), gridspec_kw={'height_ratios': [1, 1]})

    # Row 1: Unique ARG genes and drug classes (grouped bar)
    for idx, sample in enumerate(['Cattle', 'Pig', 'Human']):
        ax = axes[0][idx]
        sub = df_mdr[df_mdr['Sample'] == sample]
        x = np.arange(len(STRATEGIES))
        w = 0.35
        vals_genes = []
        vals_classes = []
        for strat in STRATEGIES:
            row = sub[sub['strategy_key'] == strat]
            vals_genes.append(row['Unique_genes'].values[0] if len(row) > 0 else 0)
            vals_classes.append(row['Drug_classes'].values[0] if len(row) > 0 else 0)
        ax.bar(x - w/2, vals_genes, w, label='Unique ARG genes', color='#4477AA')
        ax.bar(x + w/2, vals_classes, w, label='Drug classes', color='#CCBB44')
        ax.set_xticks(x)
        ax.set_xticklabels([STRATEGY_SHORT[s] for s in STRATEGIES], rotation=45, ha='right', fontsize=7)
        ax.set_title(sample, fontweight='bold')
        ax.set_ylabel('Count' if idx == 0 else '')
    axes[0][0].legend(loc='upper right', fontsize=8)

    # Row 2: MDR plasmid count
    for idx, sample in enumerate(['Cattle', 'Pig', 'Human']):
        ax = axes[1][idx]
        sub = df_mdr[df_mdr['Sample'] == sample]
        x = np.arange(len(STRATEGIES))
        vals_mdr = []
        for strat in STRATEGIES:
            row = sub[sub['strategy_key'] == strat]
            vals_mdr.append(row['MDR_plasmids'].values[0] if len(row) > 0 else 0)
        ax.bar(x, vals_mdr, 0.6, color='#EE6677')
        ax.set_xticks(x)
        ax.set_xticklabels([STRATEGY_SHORT[s] for s in STRATEGIES], rotation=45, ha='right', fontsize=7)
        ax.set_ylabel('MDR plasmids (≥2 classes)' if idx == 0 else '')

    # title removed for journal submission
    plt.tight_layout()
    plt.savefig(f'{OUTDIR}/fig6_mdr_plasmids.png', bbox_inches='tight')
    plt.savefig(f'{OUTDIR}/fig6_mdr_plasmids.pdf', bbox_inches='tight')
    plt.close()

# ============================================================
# Fig 6: Hybrid vs single-platform comparison
# ============================================================
print("Generating Fig 6: Assembly strategy comparison...")

# Collect all QUAST data
quast_data = []
for s in SAMPLES:
    for strat in STRATEGIES:
        label = f'{s}_{strat}'
        report = f'results/assembly/{label}/quast/report.tsv'
        if os.path.exists(report):
            stats = {}
            with open(report) as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        stats[parts[0]] = parts[1]
            quast_data.append({
                'Sample': SAMPLE_LABELS[s], 'Strategy': STRATEGY_SHORT[strat],
                'strategy_key': strat,
                'N50': int(stats.get('N50', 0)),
                'Contigs': int(stats.get('# contigs (>= 0 bp)', 0)),
                'Total_length': int(stats.get('Total length (>= 0 bp)', 0)),
                'Largest': int(stats.get('Largest contig', 0)),
            })

# Also add from the summary file for single-platform
summary = 'results/assembly/quast_summary.tsv'
if os.path.exists(summary):
    df_qs = pd.read_csv(summary, sep='\t')
    for _, row in df_qs.iterrows():
        label = row['assembly']
        # Map to sample and strategy
        for s in SAMPLES:
            if label.startswith(f'{s}_'):
                strat_part = label[len(f'{s}_'):]
                if strat_part in STRATEGY_SHORT:
                    # Check if already in quast_data
                    exists = any(d['Sample'] == SAMPLE_LABELS[s] and d['strategy_key'] == strat_part for d in quast_data)
                    if not exists:
                        quast_data.append({
                            'Sample': SAMPLE_LABELS[s], 'Strategy': STRATEGY_SHORT[strat_part],
                            'strategy_key': strat_part,
                            'N50': int(row.get('N50', 0)),
                            'Contigs': int(row.get('contigs', 0)),
                            'Total_length': int(row.get('total_length', 0)),
                            'Largest': int(row.get('largest_contig', 0)),
                        })

df_quast = pd.DataFrame(quast_data)

fig, axes = plt.subplots(1, 3, figsize=(14, 5))

# N50 across strategies
for idx, sample in enumerate(['Cattle', 'Pig', 'Human']):
    ax = axes[idx]
    sub = df_quast[df_quast['Sample'] == sample].drop_duplicates('strategy_key')
    vals = []
    for strat in STRATEGIES:
        row = sub[sub['strategy_key'] == strat]
        vals.append(row['N50'].values[0] if len(row) > 0 else 0)
    bars = ax.bar(range(len(STRATEGIES)), [v/1000 for v in vals], color=[STRATEGY_COLORS[s] for s in STRATEGIES])
    ax.set_xticks(range(len(STRATEGIES)))
    ax.set_xticklabels([STRATEGY_SHORT[s] for s in STRATEGIES], rotation=45, ha='right', fontsize=7)
    ax.set_title(sample, fontweight='bold')
    ax.set_ylabel('N50 (kb)' if idx == 0 else '')

# title removed for journal submission
plt.tight_layout(rect=[0, 0, 0.98, 1])
plt.savefig(f'{OUTDIR}/fig1_hybrid_comparison.png', bbox_inches='tight')
plt.savefig(f'{OUTDIR}/fig1_hybrid_comparison.pdf', bbox_inches='tight')
plt.close()

# ============================================================
# Table 1: MAG recovery summary
# ============================================================
print("Generating Table 1: MAG recovery...")

mag_rows = []
for s in SAMPLES:
    for strat in STRATEGIES:
        label = f'{s}_{strat}'
        f = f'results/binning/{label}/checkm2/quality_report.tsv'
        if os.path.exists(f):
            df_ck = pd.read_csv(f, sep='\t')
            total = len(df_ck)
            hq = len(df_ck[(df_ck['Completeness'] >= 90) & (df_ck['Contamination'] < 5)])
            mq = len(df_ck[(df_ck['Completeness'] >= 50) & (df_ck['Contamination'] < 10) & ~((df_ck['Completeness'] >= 90) & (df_ck['Contamination'] < 5))])
            lq = total - hq - mq
            mag_rows.append({
                'Sample': SAMPLE_LABELS[s], 'Strategy': STRATEGY_SHORT[strat],
                'Total bins': total, 'HQ (≥90C/<5Ct)': hq,
                'MQ (≥50C/<10Ct)': mq, 'LQ': lq
            })

df_mag = pd.DataFrame(mag_rows)
df_mag.to_csv(f'{OUTDIR}/table1_mag_recovery.tsv', sep='\t', index=False)
print(df_mag.to_string(index=False))

# ============================================================
# Table 2: Plasmid-borne ARG summary
# ============================================================
print("\nGenerating Table 2: Plasmid-borne ARGs...")

arg_rows = []
for s in SAMPLES:
    for strat in STRATEGIES:
        label = f'{s}_{strat}'
        f = f'results/amrfinder_plasmids/{label}_plasmid_amr.tsv'
        total_hits = unique_genes = drug_classes = mdr_count = 0
        if os.path.exists(f):
            try:
                df_a = pd.read_csv(f, sep='\t', comment='#')
                if len(df_a) > 0:
                    gene_col = 'Gene symbol' if 'Gene symbol' in df_a.columns else (df_a.columns[6] if len(df_a.columns) > 6 else None)
                    class_col = 'Subclass' if 'Subclass' in df_a.columns else ('Class' if 'Class' in df_a.columns else (df_a.columns[11] if len(df_a.columns) > 11 else None))
                    contig_col = df_a.columns[1] if len(df_a.columns) > 1 else None
                    # For hifiasm-meta: deduplicate by subgraph
                    if strat == 'pacbio' and contig_col:
                        df_a = dedup_hifiasm(df_a, contig_col)
                        group_col = '_subgraph'
                        if gene_col and class_col:
                            df_a = df_a.drop_duplicates(subset=['_subgraph', gene_col, class_col])
                    else:
                        group_col = contig_col
                    total_hits = len(df_a)
                    if gene_col:
                        unique_genes = df_a[gene_col].nunique()
                    if class_col:
                        drug_classes = df_a[class_col].nunique()
                    if class_col and group_col:
                        cg = df_a.groupby(group_col)[class_col].nunique()
                        mdr_count = (cg >= 2).sum()
            except Exception:
                pass
        arg_rows.append({
            'Sample': SAMPLE_LABELS[s], 'Strategy': STRATEGY_SHORT[strat],
            'Total ARG hits': total_hits, 'Unique genes': unique_genes,
            'Drug classes': drug_classes, 'MDR plasmids': mdr_count
        })

df_arg = pd.DataFrame(arg_rows)
df_arg.to_csv(f'{OUTDIR}/table2_plasmid_args.tsv', sep='\t', index=False)
print(df_arg.to_string(index=False))

# ============================================================
# Supplementary: Assembly stats table (Table S2)
# ============================================================
print("\nGenerating Table S2: Assembly statistics...")

asm_rows = []
for s in SAMPLES:
    for strat in STRATEGIES:
        label = f'{s}_{strat}'
        report = f'results/assembly/{label}/quast/report.tsv'
        if os.path.exists(report):
            stats = {}
            with open(report) as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        stats[parts[0]] = parts[1]
            asm_rows.append({
                'Sample': SAMPLE_LABELS[s], 'Strategy': STRATEGY_SHORT[strat],
                'Contigs': stats.get('# contigs (>= 0 bp)', 'NA'),
                'Total length (bp)': stats.get('Total length (>= 0 bp)', 'NA'),
                'Largest contig': stats.get('Largest contig', 'NA'),
                'N50': stats.get('N50', 'NA'),
                'GC (%)': stats.get('GC (%)', 'NA'),
            })

df_asm = pd.DataFrame(asm_rows)
df_asm.to_csv(f'{OUTDIR}/tableS2_assembly_stats.tsv', sep='\t', index=False)

print("\n=== All figures and tables generated in long/figures/ ===")
print("Files:")
for f in sorted(os.listdir(OUTDIR)):
    print(f"  {f}")
