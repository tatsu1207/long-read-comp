#!/bin/bash
# Downsample cattle and pig long reads to match human depth,
# then reassemble and run geNomad to test if long-read advantage persists.
#
# Human depths: ONT=6.02 Gb, PacBio=7.39 Gb
# Subsampling fractions:
#   C_ont:    6.02/10.07 = 0.5977
#   C_pacbio: 7.39/10.16 = 0.7274
#   P_ont:    6.02/9.70  = 0.6206
#   P_pacbio: 7.39/11.77 = 0.6279

set -euo pipefail
THREADS=64
OUTBASE="results/downsample"
GENOMAD_DB="/path/to/databases/genomad_db"
CONDA_ENV="/path/to/project/.snakemake/conda/e9f6a87f602cda2ab87b67c44c70c42f_"
HIFIASM_META=".snakemake/hifiasm-meta/hifiasm_meta"
FLYE="${CONDA_ENV}/bin/flye"
GFATOOLS="/path/to/project/.snakemake/conda/2f5fde14542de29ad898d9454dd1e220_/bin/gfatools"

# Add minimap2 and conda env to PATH so flye can find dependencies
MINIMAP2_DIR="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
export PATH="${MINIMAP2_DIR}:${CONDA_ENV}/bin:${PATH}"

mkdir -p ${OUTBASE}

echo "=== Step 1: Subsampling reads ==="

# Cattle ONT: 0.5977
if [ ! -f ${OUTBASE}/C_ont_sub.fastq.gz ]; then
    echo "Subsampling C_ont (fraction=0.5977)..."
    seqtk sample -s42 results/hostremoval/C_ont.fastq.gz 0.5977 | gzip > ${OUTBASE}/C_ont_sub.fastq.gz
else echo "C_ont_sub.fastq.gz exists, skipping"; fi

# Cattle PacBio: 0.7274
if [ ! -f ${OUTBASE}/C_pacbio_sub.fastq.gz ]; then
    echo "Subsampling C_pacbio (fraction=0.7274)..."
    seqtk sample -s42 results/hostremoval/C_pacbio.fastq.gz 0.7274 | gzip > ${OUTBASE}/C_pacbio_sub.fastq.gz
else echo "C_pacbio_sub.fastq.gz exists, skipping"; fi

# Pig ONT: 0.6206
if [ ! -f ${OUTBASE}/P_ont_sub.fastq.gz ]; then
    echo "Subsampling P_ont (fraction=0.6206)..."
    seqtk sample -s42 results/hostremoval/P_ont.fastq.gz 0.6206 | gzip > ${OUTBASE}/P_ont_sub.fastq.gz
else echo "P_ont_sub.fastq.gz exists, skipping"; fi

# Pig PacBio: 0.6279
if [ ! -f ${OUTBASE}/P_pacbio_sub.fastq.gz ]; then
    echo "Subsampling P_pacbio (fraction=0.6279)..."
    seqtk sample -s42 results/hostremoval/P_pacbio.fastq.gz 0.6279 | gzip > ${OUTBASE}/P_pacbio_sub.fastq.gz
else echo "P_pacbio_sub.fastq.gz exists, skipping"; fi

echo "=== Step 2: Assembly ==="

# metaFlye for ONT
for s in C P; do
    echo "Assembling ${s}_ont_sub with metaFlye..."
    mkdir -p ${OUTBASE}/${s}_ont_sub
    ${FLYE} --nano-raw ${OUTBASE}/${s}_ont_sub.fastq.gz \
        --out-dir ${OUTBASE}/${s}_ont_sub \
        --meta --threads ${THREADS} \
        2> ${OUTBASE}/${s}_ont_sub/flye.log
    cp ${OUTBASE}/${s}_ont_sub/assembly.fasta ${OUTBASE}/${s}_ont_sub/contigs.fa
done

# hifiasm-meta for PacBio
for s in C P; do
    echo "Assembling ${s}_pacbio_sub with hifiasm-meta..."
    mkdir -p ${OUTBASE}/${s}_pacbio_sub
    ${HIFIASM_META} -t ${THREADS} \
        -o ${OUTBASE}/${s}_pacbio_sub/asm \
        ${OUTBASE}/${s}_pacbio_sub.fastq.gz \
        2> ${OUTBASE}/${s}_pacbio_sub/hifiasm.log
    ${GFATOOLS} gfa2fa ${OUTBASE}/${s}_pacbio_sub/asm.p_ctg.gfa > ${OUTBASE}/${s}_pacbio_sub/contigs.fa
done

echo "=== Step 3: geNomad ==="

for s in C P; do
    for plat in ont pacbio; do
        echo "Running geNomad on ${s}_${plat}_sub..."
        genomad end-to-end \
            ${OUTBASE}/${s}_${plat}_sub/contigs.fa \
            ${OUTBASE}/${s}_${plat}_sub/genomad \
            ${GENOMAD_DB} \
            --threads ${THREADS} \
            2> ${OUTBASE}/${s}_${plat}_sub/genomad.log
    done
done

echo "=== Step 4: Summary ==="

python3 -c "
import pandas as pd
import os

outbase = '${OUTBASE}'
samples = {'C': 'Cattle', 'P': 'Pig'}
platforms = ['ont', 'pacbio']

print(f'{\"Sample\":<8} {\"Platform\":<10} {\"Full-depth Plasmid(Mb)\":>22} {\"Subsampled Plasmid(Mb)\":>22} {\"Ratio\":>8}')
print('-' * 75)

# Full-depth values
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

# Email notification
