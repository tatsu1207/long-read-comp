#!/bin/bash
# Run GTDB-Tk on HQ+MQ SemiBin2 long-read bins
set -euo pipefail

CONDA_ENV="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_"
export PATH="${CONDA_ENV}/bin:$PATH"
GTDBTK="${CONDA_ENV}/bin/gtdbtk"
export GTDBTK_DATA_PATH="/path/to/databases/gtdbtk"
THREADS=64
OUTBASE="results/binning_longread"

for s in C P DF; do
    for plat in pacbio ont; do
        SAMPLE="${s}_${plat}"
        CHECKM="${OUTBASE}/${SAMPLE}/checkm2/quality_report.tsv"
        BIN_SRC="${OUTBASE}/${SAMPLE}/semibin2_longread/output_bins_fa"
        GTDBTK_OUT="${OUTBASE}/${SAMPLE}/gtdbtk"

        if [ -f "${GTDBTK_OUT}/gtdbtk.bac120.summary.tsv" ]; then
            echo "$(date) GTDB-Tk for ${SAMPLE} exists, skipping"
            continue
        fi

        echo "$(date) Preparing HQ+MQ bins for ${SAMPLE}..."

        # Create directory with only HQ+MQ bins
        HQMQ_DIR="${OUTBASE}/${SAMPLE}/hqmq_bins"
        rm -rf ${HQMQ_DIR}
        mkdir -p ${HQMQ_DIR}

        # Extract HQ+MQ bin names from CheckM2
        awk -F'\t' 'NR>1 && (($2>=90 && $3<5) || ($2>=50 && $3<10)){print $1}' ${CHECKM} | while read bin; do
            if [ -f "${BIN_SRC}/${bin}.fa" ]; then
                cp "${BIN_SRC}/${bin}.fa" "${HQMQ_DIR}/"
            fi
        done

        NBIN=$(ls ${HQMQ_DIR}/*.fa 2>/dev/null | wc -l)
        echo "$(date) ${SAMPLE}: ${NBIN} HQ+MQ bins"

        if [ "$NBIN" -eq 0 ]; then
            echo "$(date) No HQ+MQ bins for ${SAMPLE}, skipping"
            continue
        fi

        # Run GTDB-Tk
        echo "$(date) Running GTDB-Tk on ${SAMPLE}..."
        mkdir -p ${GTDBTK_OUT}
        ${GTDBTK} classify_wf \
            --genome_dir ${HQMQ_DIR} \
            -x fa \
            --out_dir ${GTDBTK_OUT} \
            --cpus ${THREADS} \
            --skip_ani_screen \
            2>&1 | tee ${OUTBASE}/${SAMPLE}/gtdbtk.log

        echo "$(date) GTDB-Tk done for ${SAMPLE}"
    done
done

echo "$(date) === All GTDB-Tk runs complete ==="
