#!/bin/bash
set -euo pipefail

CHECKM2_BIN="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/checkm2"
GTDBTK_ENV="radar-gtdbtk"
DB_DIR="$HOME/DB"
RESULTS="results"
THREADS=24
LOG="download_and_run.log"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

# ============================================================
# 1. Download CheckM2 database
# ============================================================
if [ ! -f "$DB_DIR/checkm2/CheckM2_database/uniref100.KO.1.dmnd" ]; then
    log "Downloading CheckM2 database..."
    rm -rf "$DB_DIR/checkm2"
    "$CHECKM2_BIN" database --download --path "$DB_DIR/checkm2" 2>&1 | tee -a "$LOG"
    log "CheckM2 database download complete."
else
    log "CheckM2 database already exists, skipping."
fi

# ============================================================
# 2. Run CheckM2 on all 9 bin sets
# ============================================================
log "Running CheckM2 on all bin sets..."
for sample in C P DF; do
    for platform in ont pacbio illumina; do
        bindir="$RESULTS/binning/${sample}_${platform}/dastool/dastool_DASTool_bins"
        outdir="$RESULTS/binning/${sample}_${platform}/checkm2"
        if [ ! -d "$bindir" ]; then
            log "  SKIP ${sample}_${platform}: no DAS Tool bins found at $bindir"
            continue
        fi
        if [ -f "$outdir/quality_report.tsv" ]; then
            log "  SKIP ${sample}_${platform}: CheckM2 already done"
            continue
        fi
        log "  Running CheckM2 on ${sample}_${platform}..."
        rm -rf "$outdir"
        "$CHECKM2_BIN" predict \
            --input "$bindir" \
            --output-directory "$outdir" \
            --threads "$THREADS" \
            --database_path "$DB_DIR/checkm2/CheckM2_database/uniref100.KO.1.dmnd" \
            -x fa 2>&1 | tee -a "$LOG"
        log "  CheckM2 ${sample}_${platform} done."
    done
done
log "All CheckM2 runs complete."

# ============================================================
# 3. Download GTDB-Tk database
# ============================================================
GTDB_RELEASE="https://data.ace.uq.edu.au/public/gtdb/data/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz"
GTDB_DIR="$DB_DIR/gtdbtk"

if find "$GTDB_DIR" -maxdepth 2 -name "metadata" -type d 2>/dev/null | grep -q .; then
    log "GTDB-Tk database already exists, skipping."
elif pgrep -f "gtdbtk_data.tar.gz" > /dev/null 2>&1; then
    log "GTDB-Tk download running externally, waiting for it to finish..."
    while pgrep -f "gtdbtk_data.tar.gz" > /dev/null 2>&1; do sleep 60; done
    log "External download finished, checking database..."
    if ! find "$GTDB_DIR" -maxdepth 2 -name "metadata" -type d 2>/dev/null | grep -q .; then
        log "ERROR: external download finished but database not found"; exit 1
    fi
    log "GTDB-Tk database ready (from external download)."
elif true; then
    log "Downloading GTDB-Tk database (~85 GB, this will take a while)..."
    mkdir -p "$GTDB_DIR"
    wget -c -O "$GTDB_DIR/gtdbtk_data.tar.gz" "$GTDB_RELEASE" 2>&1 | tee -a "$LOG"
    log "Extracting GTDB-Tk database..."
    tar xzf "$GTDB_DIR/gtdbtk_data.tar.gz" -C "$GTDB_DIR" --strip-components=1 2>&1 | tee -a "$LOG"
    rm -f "$GTDB_DIR/gtdbtk_data.tar.gz"
    log "GTDB-Tk database download and extraction complete."
fi

export GTDBTK_DATA_PATH="$GTDB_DIR"
log "GTDBTK_DATA_PATH=$GTDBTK_DATA_PATH"

# ============================================================
# 4. Run GTDB-Tk on all 9 bin sets
# ============================================================
log "Running GTDB-Tk classify_wf on all bin sets..."
for sample in C P DF; do
    for platform in ont pacbio illumina; do
        bindir="$RESULTS/binning/${sample}_${platform}/dastool/dastool_DASTool_bins"
        outdir="$RESULTS/binning/${sample}_${platform}/gtdbtk"
        if [ ! -d "$bindir" ]; then
            log "  SKIP ${sample}_${platform}: no DAS Tool bins found"
            continue
        fi
        if [ -f "$outdir/gtdbtk.bac120.summary.tsv" ] || [ -f "$outdir/classify/gtdbtk.bac120.summary.tsv" ]; then
            log "  SKIP ${sample}_${platform}: GTDB-Tk already done"
            continue
        fi
        log "  Running GTDB-Tk on ${sample}_${platform}..."
        GTDBTK_DATA_PATH="$GTDB_DIR" conda run -n "$GTDBTK_ENV" \
            gtdbtk classify_wf \
            --genome_dir "$bindir" \
            --out_dir "$outdir" \
            --cpus "$THREADS" \
            --extension fa 2>&1 | tee -a "$LOG"
        log "  GTDB-Tk ${sample}_${platform} done."
    done
done

log "=== ALL DONE ==="
