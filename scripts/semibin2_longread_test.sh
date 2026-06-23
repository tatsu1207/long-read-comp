#!/bin/bash
# Test SemiBin2 in long-read mode for hifiasm assemblies
# Map PacBio/ONT reads back to their own assemblies, then bin with SemiBin2 --sequencing-type long_read
set -euo pipefail

SEMIBIN="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin/SemiBin2"
MINIMAP2="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin/minimap2"
SAMTOOLS="samtools"
CHECKM2="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/checkm2"
THREADS=64
OUTBASE="results/binning_longread"

mkdir -p ${OUTBASE}

# Process hifiasm (PacBio) and metaFlye (ONT) for all 3 samples
for s in C P DF; do
    for plat in pacbio ont; do
        ASSEMBLY="results/assembly/${s}_${plat}/contigs.fa"
        if [ "$plat" = "pacbio" ]; then
            READS="results/hostremoval/${s}_pacbio.fastq.gz"
            PRESET="map-hifi"
        else
            READS="results/hostremoval/${s}_ont.fastq.gz"
            PRESET="map-ont"
        fi

        OUTDIR="${OUTBASE}/${s}_${plat}"
        mkdir -p ${OUTDIR}

        # Step 1: Map long reads to assembly
        BAM="${OUTDIR}/mapped.sorted.bam"
        if [ ! -f "$BAM" ]; then
            echo "$(date) Mapping ${s}_${plat} reads to assembly..."
            ${MINIMAP2} -ax ${PRESET} -t ${THREADS} ${ASSEMBLY} ${READS} 2>/dev/null | \
                ${SAMTOOLS} sort -@ 16 -o ${BAM}
            ${SAMTOOLS} index ${BAM}
            echo "$(date) Mapping done"
        else echo "${BAM} exists, skipping"; fi

        # Step 2: SemiBin2 in long-read mode
        SEMIBIN_OUT="${OUTDIR}/semibin2_longread"
        if [ ! -d "${SEMIBIN_OUT}/output_bins" ]; then
            echo "$(date) Running SemiBin2 long-read mode on ${s}_${plat}..."
            ${SEMIBIN} single_easy_bin \
                -i ${ASSEMBLY} \
                -b ${BAM} \
                -o ${SEMIBIN_OUT} \
                --sequencing-type long_read \
                --threads ${THREADS} \
                2> ${OUTDIR}/semibin2.log
            echo "$(date) SemiBin2 done"
        else echo "SemiBin2 for ${s}_${plat} exists, skipping"; fi

        # Step 3: Decompress bins for CheckM2
        BIN_DIR="${SEMIBIN_OUT}/output_bins_fa"
        if [ ! -d "$BIN_DIR" ]; then
            mkdir -p ${BIN_DIR}
            for gz in ${SEMIBIN_OUT}/output_bins/*.fa.gz; do
                [ -f "$gz" ] && gunzip -c "$gz" > "${BIN_DIR}/$(basename ${gz} .gz)"
            done
        fi

        # Step 4: CheckM2
        CHECKM_OUT="${OUTDIR}/checkm2"
        if [ ! -f "${CHECKM_OUT}/quality_report.tsv" ]; then
            echo "$(date) Running CheckM2 on ${s}_${plat}..."
            ${CHECKM2} predict \
                --input ${BIN_DIR} \
                -x fa \
                --output-directory ${CHECKM_OUT} \
                --threads ${THREADS} \
                --force \
                2> ${OUTDIR}/checkm2.log
            echo "$(date) CheckM2 done"
        else echo "CheckM2 for ${s}_${plat} exists, skipping"; fi

        echo "$(date) ${s}_${plat} complete"
    done
done

# Summary: compare MetaBat2 (Illumina coverage) vs SemiBin2 (long-read coverage)
echo ""
echo "$(date) === COMPARISON: MetaBat2 (Illumina cov) vs SemiBin2 (long-read cov) ==="
python3 -c "
import pandas as pd
import os

print(f'{\"Sample\":<10} {\"Method\":<30} {\"Total\":>6} {\"HQ\":>5} {\"MQ\":>5} {\"LQ\":>5} {\"HQ+MQ\":>7} {\"LQ%\":>6}')
print('-' * 75)

for s, host in [('C','Cattle'), ('P','Pig'), ('DF','Human')]:
    for plat in ['pacbio', 'ont']:
        # MetaBat2 (original)
        ck1 = f'results/binning/{s}_{plat}/checkm2/quality_report.tsv'
        if os.path.exists(ck1):
            df1 = pd.read_csv(ck1, sep='\t')
            hq1 = ((df1['Completeness']>=90) & (df1['Contamination']<5)).sum()
            mq1 = ((df1['Completeness']>=50) & (df1['Contamination']<10) & ~((df1['Completeness']>=90) & (df1['Contamination']<5))).sum()
            lq1 = len(df1) - hq1 - mq1
            lpct1 = lq1/len(df1)*100 if len(df1) > 0 else 0
            print(f'{host+\" \"+plat:<10} {\"MetaBat2 (Illumina cov)\":<30} {len(df1):>6} {hq1:>5} {mq1:>5} {lq1:>5} {hq1+mq1:>7} {lpct1:>5.0f}%')

        # SemiBin2 long-read
        ck2 = f'results/binning_longread/{s}_{plat}/checkm2/quality_report.tsv'
        if os.path.exists(ck2):
            df2 = pd.read_csv(ck2, sep='\t')
            hq2 = ((df2['Completeness']>=90) & (df2['Contamination']<5)).sum()
            mq2 = ((df2['Completeness']>=50) & (df2['Contamination']<10) & ~((df2['Completeness']>=90) & (df2['Contamination']<5))).sum()
            lq2 = len(df2) - hq2 - mq2
            lpct2 = lq2/len(df2)*100 if len(df2) > 0 else 0
            print(f'{\"\":<10} {\"SemiBin2 (long-read cov)\":<30} {len(df2):>6} {hq2:>5} {mq2:>5} {lq2:>5} {hq2+mq2:>7} {lpct2:>5.0f}%')
        print()
"

echo "$(date) === Done ==="
