#!/bin/bash
# Run geNomad on downsampled assemblies and summarize results
set -euo pipefail

OUTBASE="results/downsample"
GENOMAD_DB="/path/to/databases/genomad_db"
THREADS=32

for s in C P; do
    for plat in ont pacbio; do
        dir="${OUTBASE}/${s}_${plat}_sub"
        echo "$(date) Running geNomad on ${s}_${plat}_sub..."
        rm -rf ${dir}/genomad 2>/dev/null
        genomad end-to-end \
            ${dir}/contigs.fa \
            ${dir}/genomad \
            ${GENOMAD_DB} \
            --threads ${THREADS} \
            2> ${dir}/genomad.log && echo "  ${s}_${plat} DONE" || echo "  ${s}_${plat} FAILED"
    done
done

echo "=== geNomad complete, running summary ==="

python3 -c "
import pandas as pd
import os

outbase = '${OUTBASE}'
samples = {'C': 'Cattle', 'P': 'Pig'}
platforms = ['ont', 'pacbio']

print(f'{\"Sample\":<8} {\"Platform\":<10} {\"Full-depth Plasmid(Mb)\":>22} {\"Subsampled Plasmid(Mb)\":>22} {\"Ratio\":>8}')
print('-' * 75)

full = {
    ('C','ont'): 15.6, ('C','pacbio'): 11.9,
    ('P','ont'): 17.9, ('P','pacbio'): 22.5,
}

for s, label in samples.items():
    for plat in platforms:
        pfile = f'{outbase}/{s}_{plat}_sub/genomad/contigs_summary/contigs_plasmid_summary.tsv'
        if os.path.exists(pfile):
            df = pd.read_csv(pfile, sep='\t')
            sub_mb = df['length'].sum() / 1e6
        else:
            sub_mb = float('nan')
        full_mb = full[(s, plat)]
        ratio = sub_mb / full_mb if not pd.isna(sub_mb) else float('nan')
        print(f'{label:<8} {plat:<10} {full_mb:>22.1f} {sub_mb:>22.1f} {ratio:>8.2f}')
"

echo "=== Done ==="
