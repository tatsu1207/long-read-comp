#!/bin/bash
# Validation: Human gut WGS metagenome - Illumina vs ONT plasmid recovery
# Source: Wang et al. 2022, Nature Comms, PRJNA820119
# 3 cross-sectional healthy adult fecal samples, each with paired Illumina NovaSeq 6000 + ONT PromethION
set -euo pipefail

THREADS=64
OUTBASE="results/validation_human_wgs"
MEGAHIT="/path/to/project/.snakemake/conda/404e4f494c453694ff39e08d156367fd_/bin/megahit"
FLYE="/path/to/project/.snakemake/conda/e9f6a87f602cda2ab87b67c44c70c42f_/bin/flye"
MINIMAP2="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/minimap2"
GENOMAD="genomad"
GENOMAD_DB="/path/to/databases/genomad_db"

# Add minimap2 to PATH for flye
export PATH="$(dirname ${MINIMAP2}):$PATH"

mkdir -p ${OUTBASE}/downloads

# Sample definitions: name ONT_acc Illumina_acc
declare -A ONT_ACC=(["H1"]="SRR18491208" ["H2"]="SRR18491193" ["H3"]="SRR18491186")
declare -A ILL_ACC=(["H1"]="SRR18491179" ["H2"]="SRR18491049" ["H3"]="SRR18491209")

# Step 1: Download
for s in H1 H2 H3; do
    echo "$(date) === Processing ${s} ==="

    ONT_DIR="${OUTBASE}/downloads/${s}_ont"
    ILL_DIR="${OUTBASE}/downloads/${s}_illumina"

    # Download ONT
    if [ ! -f "${ONT_DIR}/${ONT_ACC[$s]}.fastq.gz" ] && [ ! -f "${ONT_DIR}/${ONT_ACC[$s]}_1.fastq.gz" ]; then
        echo "$(date) Downloading ONT for ${s} (${ONT_ACC[$s]})..."
        mkdir -p ${ONT_DIR}
        fasterq-dump --split-files --threads ${THREADS} --outdir ${ONT_DIR} ${ONT_ACC[$s]} 2>&1
        # Compress
        for fq in ${ONT_DIR}/*.fastq; do
            [ -f "$fq" ] && pigz -p ${THREADS} "$fq"
        done
        echo "$(date) ONT download done"
    else
        echo "ONT for ${s} exists, skipping download"
    fi

    # Download Illumina
    if [ ! -f "${ILL_DIR}/${ILL_ACC[$s]}_1.fastq.gz" ]; then
        echo "$(date) Downloading Illumina for ${s} (${ILL_ACC[$s]})..."
        mkdir -p ${ILL_DIR}
        fasterq-dump --split-files --threads ${THREADS} --outdir ${ILL_DIR} ${ILL_ACC[$s]} 2>&1
        for fq in ${ILL_DIR}/*.fastq; do
            [ -f "$fq" ] && pigz -p ${THREADS} "$fq"
        done
        echo "$(date) Illumina download done"
    else
        echo "Illumina for ${s} exists, skipping download"
    fi

    # Identify read files
    ONT_READS=$(ls ${ONT_DIR}/*.fastq.gz 2>/dev/null | head -1)
    ILL_R1="${ILL_DIR}/${ILL_ACC[$s]}_1.fastq.gz"
    ILL_R2="${ILL_DIR}/${ILL_ACC[$s]}_2.fastq.gz"

    # Step 2: Assembly
    # MEGAHIT (Illumina)
    MEGAHIT_OUT="${OUTBASE}/assemblies/${s}_illumina"
    if [ ! -f "${MEGAHIT_OUT}/final.contigs.fa" ]; then
        echo "$(date) Running MEGAHIT for ${s}..."
        ${MEGAHIT} -1 ${ILL_R1} -2 ${ILL_R2} -o ${MEGAHIT_OUT} -t ${THREADS} --min-contig-len 1000 2>&1
        echo "$(date) MEGAHIT done"
    else
        echo "MEGAHIT for ${s} exists, skipping"
    fi

    # metaFlye (ONT)
    FLYE_OUT="${OUTBASE}/assemblies/${s}_ont"
    if [ ! -f "${FLYE_OUT}/assembly.fasta" ]; then
        echo "$(date) Running metaFlye for ${s}..."
        mkdir -p ${FLYE_OUT}
        ${FLYE} --nano-raw ${ONT_READS} --out-dir ${FLYE_OUT} --threads ${THREADS} --meta 2>&1
        echo "$(date) metaFlye done"
    else
        echo "metaFlye for ${s} exists, skipping"
    fi

    # Step 3: geNomad
    for plat in illumina ont; do
        if [ "$plat" = "illumina" ]; then
            CONTIGS="${MEGAHIT_OUT}/final.contigs.fa"
        else
            CONTIGS="${FLYE_OUT}/assembly.fasta"
        fi
        GENOMAD_OUT="${OUTBASE}/genomad/${s}_${plat}"
        if [ ! -f "${GENOMAD_OUT}/contigs_summary/contigs_plasmid_summary.tsv" ] && \
           [ ! -f "${GENOMAD_OUT}/final.contigs_summary/final.contigs_plasmid_summary.tsv" ] && \
           [ ! -f "${GENOMAD_OUT}/assembly_summary/assembly_plasmid_summary.tsv" ]; then
            echo "$(date) Running geNomad for ${s}_${plat}..."
            mkdir -p ${GENOMAD_OUT}
            CONTIG_BASE=$(basename ${CONTIGS} .fa)
            CONTIG_BASE=$(basename ${CONTIG_BASE} .fasta)
            ${GENOMAD} end-to-end ${CONTIGS} ${GENOMAD_OUT} ${GENOMAD_DB} --threads ${THREADS} 2>&1
            echo "$(date) geNomad done"
        else
            echo "geNomad for ${s}_${plat} exists, skipping"
        fi
    done

    echo "$(date) ${s} complete"
done

# Step 4: Summary
echo ""
echo "$(date) === PLASMID RECOVERY COMPARISON ==="
python3 -c "
import pandas as pd
import os, glob

base = 'results/validation_human_wgs'
print(f'{\"Sample\":<8} {\"Platform\":<12} {\"Plasmid contigs\":>15} {\"Total (Mb)\":>12} {\"Median len\":>12} {\"N50\":>8}')
print('-' * 70)

for s in ['H1', 'H2', 'H3']:
    for plat in ['illumina', 'ont']:
        # Find plasmid summary
        patterns = [
            f'{base}/genomad/{s}_{plat}/contigs_summary/contigs_plasmid_summary.tsv',
            f'{base}/genomad/{s}_{plat}/final.contigs_summary/final.contigs_plasmid_summary.tsv',
            f'{base}/genomad/{s}_{plat}/assembly_summary/assembly_plasmid_summary.tsv',
        ]
        for pat in patterns:
            matches = glob.glob(pat)
            if matches:
                df = pd.read_csv(matches[0], sep='\t')
                total_mb = df['length'].sum() / 1e6
                median_len = df['length'].median()
                # N50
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

echo "$(date) === Done ==="
