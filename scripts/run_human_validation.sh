#!/bin/bash
# Process human validation samples: subsample, assemble (MEGAHIT + metaFlye), geNomad
set -euo pipefail

BASEDIR="/path/to/project/results/validation"
DL="${BASEDIR}/downloads"
THREADS=64
CONDA_ENV="/path/to/project/.snakemake/conda/e9f6a87f602cda2ab87b67c44c70c42f_"
FLYE="${CONDA_ENV}/bin/flye"
MINIMAP2_DIR="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
GENOMAD_DB="/path/to/databases/genomad_db"
export PATH="${MINIMAP2_DIR}:${CONDA_ENV}/bin:${PATH}"

TARGET_ONT_GB=8

# Mapping: H1=ERR6797444/ERR12203906, H2=ERR6797445/ERR12203907, H3=ERR6797446/ERR12203908
ILL_ACCS=(ERR6797444 ERR6797445 ERR6797446)
ONT_ACCS=(ERR12203906 ERR12203907 ERR12203908)

echo "$(date) === Processing 3 human validation samples ==="

for i in 0 1 2; do
    N=$((i+1))
    ILL_ACC=${ILL_ACCS[$i]}
    ONT_ACC=${ONT_ACCS[$i]}

    echo "$(date) --- H${N} ---"

    # Illumina: these are already ~5-6 Gb total (under 8 Gb target), just symlink
    if [ ! -f ${BASEDIR}/human/H${N}_illumina_1.fastq.gz ]; then
        echo "  Linking Illumina (already under target depth)..."
        ln -sf ${DL}/${ILL_ACC}_1.fastq.gz ${BASEDIR}/human/H${N}_illumina_1.fastq.gz
        ln -sf ${DL}/${ILL_ACC}_2.fastq.gz ${BASEDIR}/human/H${N}_illumina_2.fastq.gz
    fi

    # ONT: subsample to 8 Gb if needed
    if [ ! -f ${BASEDIR}/human/H${N}_ont.fastq.gz ]; then
        ONT_BASES=$(seqtk size ${DL}/${ONT_ACC}.fastq.gz | awk '{print $2}')
        TARGET=$((TARGET_ONT_GB * 1000000000))
        FRAC=$(python3 -c "f=min(1.0, ${TARGET}/${ONT_BASES}); print(f)")
        IS_ONE=$(python3 -c "print('yes' if min(1.0, ${TARGET}/${ONT_BASES}) >= 1.0 else 'no')")
        if [ "$IS_ONE" = "yes" ]; then
            echo "  ONT already under ${TARGET_ONT_GB} Gb, linking..."
            ln -sf ${DL}/${ONT_ACC}.fastq.gz ${BASEDIR}/human/H${N}_ont.fastq.gz
        else
            echo "  Subsampling ONT (frac=${FRAC})..."
            seqtk sample -s42 ${DL}/${ONT_ACC}.fastq.gz ${FRAC} | gzip > ${BASEDIR}/human/H${N}_ont.fastq.gz
        fi
    fi

    # MEGAHIT
    ASMDIR="${BASEDIR}/human/assemblies/H${N}_illumina"
    if [ ! -f ${ASMDIR}/contigs.fa ]; then
        echo "  $(date) Assembling Illumina with MEGAHIT..."
        mkdir -p ${ASMDIR}
        megahit -1 ${BASEDIR}/human/H${N}_illumina_1.fastq.gz \
                -2 ${BASEDIR}/human/H${N}_illumina_2.fastq.gz \
                -o ${ASMDIR}_tmp -t ${THREADS} --min-contig-len 1000 2> ${ASMDIR}.log
        mv ${ASMDIR}_tmp/final.contigs.fa ${ASMDIR}/contigs.fa
        rm -rf ${ASMDIR}_tmp
    else echo "  MEGAHIT assembly exists, skipping"; fi

    # metaFlye
    ASMDIR="${BASEDIR}/human/assemblies/H${N}_ont"
    if [ ! -f ${ASMDIR}/contigs.fa ]; then
        echo "  $(date) Assembling ONT with metaFlye..."
        mkdir -p ${ASMDIR}
        ${FLYE} --nano-raw ${BASEDIR}/human/H${N}_ont.fastq.gz \
            --out-dir ${ASMDIR} --meta --threads ${THREADS} \
            2> ${ASMDIR}/flye.log
        cp ${ASMDIR}/assembly.fasta ${ASMDIR}/contigs.fa
    else echo "  metaFlye assembly exists, skipping"; fi

    # geNomad
    for plat in illumina ont; do
        ASMDIR="${BASEDIR}/human/assemblies/H${N}_${plat}"
        if [ -f ${ASMDIR}/contigs.fa ] && [ ! -f ${ASMDIR}/genomad/contigs_summary/contigs_plasmid_summary.tsv ]; then
            echo "  $(date) Running geNomad on H${N}_${plat}..."
            genomad end-to-end ${ASMDIR}/contigs.fa ${ASMDIR}/genomad ${GENOMAD_DB} --threads 32 2> ${ASMDIR}/genomad.log
        else echo "  geNomad for H${N}_${plat} exists or no assembly, skipping"; fi
    done

    echo "  $(date) H${N} complete"
done

# Summary
echo ""
echo "$(date) === RESULTS ==="
python3 -c "
import pandas as pd
import os

basedir = '${BASEDIR}'
print(f'{\"Sample\":<10} {\"Platform\":<12} {\"Contigs\":>8} {\"Total(Mb)\":>10} {\"Median(bp)\":>11}')
print('-' * 55)

for i in range(1,4):
    for plat in ['illumina', 'ont']:
        pfile = f'{basedir}/human/assemblies/H{i}_{plat}/genomad/contigs_summary/contigs_plasmid_summary.tsv'
        if os.path.exists(pfile):
            df = pd.read_csv(pfile, sep='\t')
            print(f'H{i:<9} {plat:<12} {len(df):>8} {df[\"length\"].sum()/1e6:>10.1f} {df[\"length\"].median():>11.0f}')
        else:
            print(f'H{i:<9} {plat:<12} {\"N/A\":>8} {\"N/A\":>10} {\"N/A\":>11}')

print()
print('ONT/Illumina plasmid content ratio:')
for i in range(1,4):
    ill_f = f'{basedir}/human/assemblies/H{i}_illumina/genomad/contigs_summary/contigs_plasmid_summary.tsv'
    ont_f = f'{basedir}/human/assemblies/H{i}_ont/genomad/contigs_summary/contigs_plasmid_summary.tsv'
    if os.path.exists(ill_f) and os.path.exists(ont_f):
        ill_mb = pd.read_csv(ill_f, sep='\t')['length'].sum()/1e6
        ont_mb = pd.read_csv(ont_f, sep='\t')['length'].sum()/1e6
        ratio = ont_mb/ill_mb if ill_mb > 0 else float('inf')
        print(f'  H{i}: ONT={ont_mb:.1f} Mb / Illumina={ill_mb:.1f} Mb = {ratio:.1f}x')

print()
print('Our study: Human ONT=12.8 Mb / Illumina=12.5 Mb = 1.0x')
print('Our study: Cattle ONT=15.6 Mb / Illumina=2.9 Mb = 5.4x')
print('Our study: Pig    ONT=17.9 Mb / Illumina=3.2 Mb = 5.6x')
"

echo ""
echo "$(date) === Done ==="
