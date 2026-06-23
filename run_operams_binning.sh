#!/bin/bash
set -euo pipefail
cd /path/to/project

CONDA_BIN="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
BOWTIE2_BUILD="$CONDA_BIN/bowtie2-build"
BOWTIE2="$CONDA_BIN/bowtie2"
SAMTOOLS="$CONDA_BIN/samtools"
METABAT2="$CONDA_BIN/metabat2"
JGI_DEPTH="$CONDA_BIN/jgi_summarize_bam_contig_depths"
DAS_TOOL="$CONDA_BIN/../share/das_tool-1.1.7-0/DAS_Tool"
THREADS=24
LOG="operams_binning.log"

export PATH="$CONDA_BIN:$PATH"

notify() { bash notify.sh "$1" "$2"; }
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_operams_${lr_platform}"
        contigs="results/assembly/${label}/contigs.fa"
        bindir="results/binning/${label}"

        if [ ! -f "$contigs" ]; then
            log "SKIP $label: no contigs"
            continue
        fi
        if [ -d "$bindir/dastool/dastool_DASTool_bins" ]; then
            log "SKIP $label: binning already done"
            continue
        fi

        log "Binning $label..."
        mkdir -p "$bindir"

        "$BOWTIE2_BUILD" "$contigs" "$bindir/contigs_idx" --threads "$THREADS" 2>> "$LOG"
        "$BOWTIE2" -x "$bindir/contigs_idx" \
            -1 "results/hostremoval/${sample}_illumina_1.fastq.gz" \
            -2 "results/hostremoval/${sample}_illumina_2.fastq.gz" \
            --threads "$THREADS" 2>> "$LOG" | \
            "$SAMTOOLS" sort -@ "$THREADS" -o "$bindir/mapped.sorted.bam" 2>> "$LOG"
        "$SAMTOOLS" index "$bindir/mapped.sorted.bam" 2>> "$LOG"

        "$JGI_DEPTH" --outputDepth "$bindir/depth.txt" \
            "$bindir/mapped.sorted.bam" 2>> "$LOG"

        mkdir -p "$bindir/metabat2"
        "$METABAT2" -i "$contigs" -a "$bindir/depth.txt" \
            -o "$bindir/metabat2/bin" \
            -t "$THREADS" 2>> "$LOG"

        mkdir -p "$bindir/dastool"
        for binfile in "$bindir/metabat2"/bin.*.fa; do
            binname=$(basename "$binfile" .fa)
            grep ">" "$binfile" | sed "s/>//" | awk -v b="$binname" '{print $1"\t"b}'
        done > "$bindir/dastool/metabat2.tsv"

        "$DAS_TOOL" -i "$bindir/dastool/metabat2.tsv" -l metabat2 \
            -c "$contigs" -o "$bindir/dastool/dastool" \
            --threads "$THREADS" --write_bins \
            --search_engine diamond 2>> "$LOG"

        log "Binning $label done."
    done
done

log "=== ALL OPERA-MS BINNING COMPLETE ==="

# ============================================================
# CheckM2 on OPERA-MS bins
# ============================================================
CHECKM2_BIN="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/checkm2"
CHECKM2_DB="$HOME/DB/checkm2/CheckM2_database/uniref100.KO.1.dmnd"

log "Running CheckM2 on OPERA-MS bins..."
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_operams_${lr_platform}"
        bindir="results/binning/${label}/dastool/dastool_DASTool_bins"
        outdir="results/binning/${label}/checkm2"

        if [ ! -d "$bindir" ]; then
            log "  SKIP CheckM2 $label: no bins"
            continue
        fi
        if [ -f "$outdir/quality_report.tsv" ]; then
            log "  SKIP CheckM2 $label: already done"
            continue
        fi

        log "  CheckM2 $label..."
        rm -rf "$outdir"
        "$CHECKM2_BIN" predict \
            --input "$bindir" \
            --output-directory "$outdir" \
            --threads "$THREADS" \
            --database_path "$CHECKM2_DB" \
            -x fa 2>&1 | tee -a "$LOG"
        log "  CheckM2 $label done."
    done
done

# ============================================================
# GTDB-Tk on OPERA-MS bins
# ============================================================
GTDBTK_ENV="radar-gtdbtk"
export GTDBTK_DATA_PATH="$HOME/DB/gtdbtk"

log "Running GTDB-Tk on OPERA-MS bins..."
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_operams_${lr_platform}"
        bindir="results/binning/${label}/dastool/dastool_DASTool_bins"
        outdir="results/binning/${label}/gtdbtk"

        if [ ! -d "$bindir" ]; then
            log "  SKIP GTDB-Tk $label: no bins"
            continue
        fi
        if [ -f "$outdir/gtdbtk.bac120.summary.tsv" ] || [ -f "$outdir/classify/gtdbtk.bac120.summary.tsv" ]; then
            log "  SKIP GTDB-Tk $label: already done"
            continue
        fi

        log "  GTDB-Tk $label..."
        GTDBTK_DATA_PATH="$HOME/DB/gtdbtk" conda run -n "$GTDBTK_ENV" \
            gtdbtk classify_wf \
            --genome_dir "$bindir" \
            --out_dir "$outdir" \
            --cpus "$THREADS" \
            --extension fa 2>&1 | tee -a "$LOG"
        log "  GTDB-Tk $label done."
    done
done

log "=== ALL OPERA-MS BINNING + CHECKM2 + GTDB-Tk COMPLETE ==="
notify "[shotgun] OPERA-MS binning+CheckM2+GTDB-Tk ALL DONE" "$(tail -30 "$LOG")"
