#!/bin/bash
set -euo pipefail

DB="$HOME/DB/genomad_db"
OUTDIR="results/genomad_reads"
QCDIR="results/qc"
THREADS=8

mkdir -p "$OUTDIR"

for sample in C P DF; do
    for platform in ont pacbio; do
        fq="${QCDIR}/${sample}_${platform}.fastq.gz"
        fa="${OUTDIR}/${sample}_${platform}.fasta"
        outdir="${OUTDIR}/${sample}_${platform}"

        if [ ! -f "$fq" ]; then
            echo "Skipping: $fq not found"
            continue
        fi

        if [ -d "$outdir" ]; then
            echo "Skipping: $outdir already exists"
            continue
        fi

        echo "=== Converting $fq to FASTA ==="
        zcat "$fq" | awk 'NR%4==1{print ">"substr($0,2)} NR%4==2{print}' > "$fa"

        echo "=== Running geNomad on ${sample}_${platform} ==="
        genomad end-to-end --threads "$THREADS" "$fa" "$outdir" "$DB"

        # Clean up intermediate FASTA to save space
        rm -f "$fa"

        echo "=== Done: ${sample}_${platform} ==="
    done
done

echo "All done. Summarizing plasmid reads..."

echo -e "sample\tplatform\ttotal_reads\tplasmid_reads\tplasmid_pct"
for sample in C P DF; do
    for platform in ont pacbio; do
        outdir="${OUTDIR}/${sample}_${platform}"
        summary="${outdir}/${sample}_${platform}_summary/${sample}_${platform}_plasmid_summary.tsv"
        if [ -f "$summary" ]; then
            plasmid_reads=$(tail -n +2 "$summary" | wc -l)
            total_reads=$(zcat "${QCDIR}/${sample}_${platform}.fastq.gz" | awk 'NR%4==1' | wc -l)
            pct=$(awk "BEGIN {printf \"%.2f\", 100*${plasmid_reads}/${total_reads}}")
            echo -e "${sample}\t${platform}\t${total_reads}\t${plasmid_reads}\t${pct}%"
        fi
    done
done
