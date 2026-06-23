#!/bin/bash
# Validation: Human gut WGS metagenome - parallel version (3 samples simultaneously)
# Source: Wang et al. 2022, Nature Comms, PRJNA820119
set -euo pipefail

MEGAHIT="/path/to/project/.snakemake/conda/404e4f494c453694ff39e08d156367fd_/bin/megahit"
FLYE="/path/to/project/.snakemake/conda/e9f6a87f602cda2ab87b67c44c70c42f_/bin/flye"
MINIMAP2="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/minimap2"
GENOMAD="genomad"
GENOMAD_DB="/path/to/databases/genomad_db"
FLYE_ENV="/path/to/project/.snakemake/conda/e9f6a87f602cda2ab87b67c44c70c42f_"
export PATH="${FLYE_ENV}/bin:$(dirname ${MINIMAP2}):$PATH"

OUTBASE="results/validation_human_wgs"
mkdir -p ${OUTBASE}/downloads ${OUTBASE}/assemblies ${OUTBASE}/genomad

run_sample() {
    local SAMPLE=$1
    local ONT_SRR=$2
    local ILL_SRR=$3
    local THREADS=$4
    local LOG="${OUTBASE}/${SAMPLE}.log"

    # Ensure minimap2 is in PATH for flye
    export PATH="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin:$PATH"

    echo "$(date) === ${SAMPLE} started ===" > ${LOG}

    ONT_DIR="${OUTBASE}/downloads/${SAMPLE}_ont"
    ILL_DIR="${OUTBASE}/downloads/${SAMPLE}_illumina"

    # Download ONT
    if [ ! -f "${ONT_DIR}/${ONT_SRR}.fastq.gz" ] && [ ! -f "${ONT_DIR}/${ONT_SRR}_1.fastq.gz" ]; then
        echo "$(date) Downloading ONT (${ONT_SRR})..." >> ${LOG}
        mkdir -p ${ONT_DIR}
        fasterq-dump --split-files --threads ${THREADS} --outdir ${ONT_DIR} ${ONT_SRR} 2>> ${LOG}
        for fq in ${ONT_DIR}/*.fastq; do
            [ -f "$fq" ] && pigz -p ${THREADS} "$fq"
        done
        echo "$(date) ONT download done" >> ${LOG}
    else
        echo "ONT exists, skipping" >> ${LOG}
    fi

    # Download Illumina
    if [ ! -f "${ILL_DIR}/${ILL_SRR}_1.fastq.gz" ]; then
        echo "$(date) Downloading Illumina (${ILL_SRR})..." >> ${LOG}
        mkdir -p ${ILL_DIR}
        fasterq-dump --split-files --threads ${THREADS} --outdir ${ILL_DIR} ${ILL_SRR} 2>> ${LOG}
        for fq in ${ILL_DIR}/*.fastq; do
            [ -f "$fq" ] && pigz -p ${THREADS} "$fq"
        done
        echo "$(date) Illumina download done" >> ${LOG}
    else
        echo "Illumina exists, skipping" >> ${LOG}
    fi

    # Find reads
    ONT_READS=$(ls ${ONT_DIR}/*.fastq.gz 2>/dev/null | head -1)
    ILL_R1="${ILL_DIR}/${ILL_SRR}_1.fastq.gz"
    ILL_R2="${ILL_DIR}/${ILL_SRR}_2.fastq.gz"

    # MEGAHIT
    MEGAHIT_OUT="${OUTBASE}/assemblies/${SAMPLE}_illumina"
    if [ ! -f "${MEGAHIT_OUT}/final.contigs.fa" ]; then
        echo "$(date) Running MEGAHIT..." >> ${LOG}
        ${MEGAHIT} -1 ${ILL_R1} -2 ${ILL_R2} -o ${MEGAHIT_OUT} -t ${THREADS} --min-contig-len 1000 2>> ${LOG}
        echo "$(date) MEGAHIT done" >> ${LOG}
    else
        echo "MEGAHIT exists, skipping" >> ${LOG}
    fi

    # metaFlye
    FLYE_OUT="${OUTBASE}/assemblies/${SAMPLE}_ont"
    if [ ! -f "${FLYE_OUT}/assembly.fasta" ]; then
        echo "$(date) Running metaFlye..." >> ${LOG}
        mkdir -p ${FLYE_OUT}
        ${FLYE} --nano-raw ${ONT_READS} --out-dir ${FLYE_OUT} --threads ${THREADS} --meta 2>> ${LOG}
        echo "$(date) metaFlye done" >> ${LOG}
    else
        echo "metaFlye exists, skipping" >> ${LOG}
    fi

    # geNomad on both assemblies
    for plat in illumina ont; do
        if [ "$plat" = "illumina" ]; then
            CONTIGS="${MEGAHIT_OUT}/final.contigs.fa"
        else
            CONTIGS="${FLYE_OUT}/assembly.fasta"
        fi
        GENOMAD_OUT="${OUTBASE}/genomad/${SAMPLE}_${plat}"
        if [ ! -d "${GENOMAD_OUT}" ] || [ -z "$(find ${GENOMAD_OUT} -name '*plasmid_summary.tsv' 2>/dev/null)" ]; then
            echo "$(date) Running geNomad for ${plat}..." >> ${LOG}
            mkdir -p ${GENOMAD_OUT}
            ${GENOMAD} end-to-end ${CONTIGS} ${GENOMAD_OUT} ${GENOMAD_DB} --threads ${THREADS} 2>> ${LOG}
            echo "$(date) geNomad done for ${plat}" >> ${LOG}
        else
            echo "geNomad ${plat} exists, skipping" >> ${LOG}
        fi
    done

    echo "$(date) === ${SAMPLE} complete ===" >> ${LOG}
}

# Run 3 samples in parallel with ~70 threads each
run_sample H1 SRR18491208 SRR18491179 70 &
PID1=$!
run_sample H2 SRR18491193 SRR18491049 70 &
PID2=$!
run_sample H3 SRR18491186 SRR18491209 70 &
PID3=$!

echo "$(date) Launched H1 (PID=$PID1), H2 (PID=$PID2), H3 (PID=$PID3)"
echo "Waiting for all to finish..."

wait $PID1 $PID2 $PID3

echo "$(date) All samples complete"

# Summary
python3 -c "
import pandas as pd
import os, glob

base = 'results/validation_human_wgs'
print(f'{\"Sample\":<8} {\"Platform\":<12} {\"Plasmid contigs\":>15} {\"Total (Mb)\":>12} {\"Median len\":>12} {\"N50\":>8}')
print('-' * 70)

for s in ['H1', 'H2', 'H3']:
    for plat in ['illumina', 'ont']:
        for pat in glob.glob(f'{base}/genomad/{s}_{plat}/*_summary/*plasmid_summary.tsv'):
            df = pd.read_csv(pat, sep='\t')
            total_mb = df['length'].sum() / 1e6
            median_len = df['length'].median()
            lens = sorted(df['length'].values, reverse=True)
            cumsum = 0
            total = sum(lens)
            n50 = 0
            for l in lens:
                cumsum += l
                if cumsum >= total/2:
                    n50 = l
                    break
            print(f'{s:<8} {plat:<12} {len(df):>15} {total_mb:>12.2f} {median_len:>12,.0f} {n50:>8,}')
            break
    print()
"

