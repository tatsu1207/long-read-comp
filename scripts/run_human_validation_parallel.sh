#!/bin/bash
# Process human validation samples IN PARALLEL
set -euo pipefail

BASEDIR="/path/to/project/results/validation"
DL="${BASEDIR}/downloads"
CONDA_ENV="/path/to/project/.snakemake/conda/e9f6a87f602cda2ab87b67c44c70c42f_"
FLYE="${CONDA_ENV}/bin/flye"
MINIMAP2_DIR="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
GENOMAD_DB="/path/to/databases/genomad_db"
export PATH="${MINIMAP2_DIR}:${CONDA_ENV}/bin:${PATH}"

TARGET_ONT_GB=8
ILL_ACCS=(ERR6797444 ERR6797445 ERR6797446)
ONT_ACCS=(ERR12203906 ERR12203907 ERR12203908)

# Function to process one sample end-to-end
process_sample() {
    local N=$1
    local ILL_ACC=$2
    local ONT_ACC=$3
    local THR=$4  # threads per job

    echo "$(date) [H${N}] Starting..."

    # Illumina symlinks
    ln -sf ${DL}/${ILL_ACC}_1.fastq.gz ${BASEDIR}/human/H${N}_illumina_1.fastq.gz 2>/dev/null || true
    ln -sf ${DL}/${ILL_ACC}_2.fastq.gz ${BASEDIR}/human/H${N}_illumina_2.fastq.gz 2>/dev/null || true

    # ONT subsample
    if [ ! -f ${BASEDIR}/human/H${N}_ont.fastq.gz ]; then
        ONT_BASES=$(seqtk size ${DL}/${ONT_ACC}.fastq.gz | awk '{print $2}')
        TARGET=$((TARGET_ONT_GB * 1000000000))
        FRAC=$(python3 -c "f=min(1.0, ${TARGET}/${ONT_BASES}); print(f)")
        IS_ONE=$(python3 -c "print('yes' if min(1.0, ${TARGET}/${ONT_BASES}) >= 1.0 else 'no')")
        if [ "$IS_ONE" = "yes" ]; then
            ln -sf ${DL}/${ONT_ACC}.fastq.gz ${BASEDIR}/human/H${N}_ont.fastq.gz
        else
            seqtk sample -s42 ${DL}/${ONT_ACC}.fastq.gz ${FRAC} | gzip > ${BASEDIR}/human/H${N}_ont.fastq.gz
        fi
        echo "$(date) [H${N}] ONT subsampled"
    fi

    # MEGAHIT
    ASMDIR="${BASEDIR}/human/assemblies/H${N}_illumina"
    if [ ! -f ${ASMDIR}/contigs.fa ]; then
        mkdir -p ${ASMDIR}
        megahit -1 ${BASEDIR}/human/H${N}_illumina_1.fastq.gz \
                -2 ${BASEDIR}/human/H${N}_illumina_2.fastq.gz \
                -o ${ASMDIR}_tmp -t ${THR} --min-contig-len 1000 2> ${ASMDIR}.log
        mv ${ASMDIR}_tmp/final.contigs.fa ${ASMDIR}/contigs.fa
        rm -rf ${ASMDIR}_tmp
        echo "$(date) [H${N}] MEGAHIT done"
    else echo "$(date) [H${N}] MEGAHIT exists"; fi

    # metaFlye
    ASMDIR="${BASEDIR}/human/assemblies/H${N}_ont"
    if [ ! -f ${ASMDIR}/contigs.fa ]; then
        mkdir -p ${ASMDIR}
        ${FLYE} --nano-raw ${BASEDIR}/human/H${N}_ont.fastq.gz \
            --out-dir ${ASMDIR} --meta --threads ${THR} \
            2> ${ASMDIR}/flye.log
        cp ${ASMDIR}/assembly.fasta ${ASMDIR}/contigs.fa
        echo "$(date) [H${N}] metaFlye done"
    else echo "$(date) [H${N}] metaFlye exists"; fi

    # geNomad (use fewer threads to avoid mmseqs2 issues)
    for plat in illumina ont; do
        ASMDIR="${BASEDIR}/human/assemblies/H${N}_${plat}"
        if [ -f ${ASMDIR}/contigs.fa ] && [ ! -f ${ASMDIR}/genomad/contigs_summary/contigs_plasmid_summary.tsv ]; then
            echo "$(date) [H${N}] geNomad on ${plat}..."
            genomad end-to-end ${ASMDIR}/contigs.fa ${ASMDIR}/genomad ${GENOMAD_DB} --threads ${THR} 2> ${ASMDIR}/genomad.log
            echo "$(date) [H${N}] geNomad ${plat} done"
        fi
    done

    echo "$(date) [H${N}] ALL DONE"
}

echo "$(date) === Processing 3 human samples in PARALLEL ==="

# Run all 3 samples in parallel, ~70 threads each (224 total available)
process_sample 1 ERR6797444 ERR12203906 70 > ${BASEDIR}/human/H1.log 2>&1 &
PID1=$!
process_sample 2 ERR6797445 ERR12203907 70 > ${BASEDIR}/human/H2.log 2>&1 &
PID2=$!
process_sample 3 ERR6797446 ERR12203908 70 > ${BASEDIR}/human/H3.log 2>&1 &
PID3=$!

echo "Launched: H1=PID:${PID1} H2=PID:${PID2} H3=PID:${PID3}"

# Wait for all
wait $PID1 && echo "$(date) H1 finished OK" || echo "$(date) H1 FAILED"
wait $PID2 && echo "$(date) H2 finished OK" || echo "$(date) H2 FAILED"
wait $PID3 && echo "$(date) H3 finished OK" || echo "$(date) H3 FAILED"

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
