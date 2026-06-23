#!/bin/bash
set -euo pipefail
cd /path/to/project

GTDBTK_ENV="radar-gtdbtk"
DB_DIR="$HOME/DB/gtdbtk"
GTDB_URL="https://data.ace.uq.edu.au/public/gtdb/data/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz"
RESULTS="results"
THREADS=24
LOG="gtdbtk.log"

notify() { bash notify.sh "$1" "$2"; }
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

# ============================================================
# 1. Download GTDB-Tk database
# ============================================================
if find "$DB_DIR" -maxdepth 2 -name "metadata" -type d 2>/dev/null | grep -q .; then
    log "GTDB-Tk database already exists, skipping download."
else
    log "Downloading GTDB-Tk database (~85 GB)..."
    mkdir -p "$DB_DIR"
    if ! wget -c -O "$DB_DIR/gtdbtk_data.tar.gz" "$GTDB_URL" 2>&1 | tee -a "$LOG"; then
        log "ERROR: GTDB-Tk download failed."
        notify "[shotgun] GTDB-Tk download FAILED" "wget failed.\n\nLast 10 lines:\n$(tail -10 "$LOG")"
        exit 1
    fi
    log "Extracting GTDB-Tk database..."
    if ! tar xzf "$DB_DIR/gtdbtk_data.tar.gz" -C "$DB_DIR" --strip-components=1 2>&1 | tee -a "$LOG"; then
        log "ERROR: GTDB-Tk extraction failed."
        notify "[shotgun] GTDB-Tk extraction FAILED" "tar failed.\n\nLast 10 lines:\n$(tail -10 "$LOG")"
        exit 1
    fi
    rm -f "$DB_DIR/gtdbtk_data.tar.gz"
    log "GTDB-Tk database ready."
    notify "[shotgun] GTDB-Tk DB download DONE" "Database downloaded and extracted to $DB_DIR"
fi

export GTDBTK_DATA_PATH="$DB_DIR"

# ============================================================
# 2. Run GTDB-Tk on all bin sets (single-platform + hybrid)
# ============================================================
log "Running GTDB-Tk classify_wf..."

for sample in C P DF; do
    for label in ${sample}_ont ${sample}_pacbio ${sample}_illumina ${sample}_hybrid_ont ${sample}_hybrid_pacbio; do
        bindir="$RESULTS/binning/${label}/dastool/dastool_DASTool_bins"
        outdir="$RESULTS/binning/${label}/gtdbtk"

        if [ ! -d "$bindir" ]; then
            log "  SKIP $label: no bins at $bindir"
            continue
        fi

        if [ -f "$outdir/gtdbtk.bac120.summary.tsv" ] || [ -f "$outdir/classify/gtdbtk.bac120.summary.tsv" ]; then
            log "  SKIP $label: GTDB-Tk already done"
            continue
        fi

        log "  Running GTDB-Tk on $label..."
        if ! GTDBTK_DATA_PATH="$DB_DIR" conda run -n "$GTDBTK_ENV" \
            gtdbtk classify_wf \
            --genome_dir "$bindir" \
            --out_dir "$outdir" \
            --cpus "$THREADS" \
            --extension fa 2>&1 | tee -a "$LOG"; then
            log "  ERROR: GTDB-Tk failed on $label"
            notify "[shotgun] GTDB-Tk FAILED on $label" "classify_wf failed.\n\nLast 20 lines:\n$(tail -20 "$LOG")"
            continue
        fi
        log "  GTDB-Tk $label done."
    done
done

log "=== ALL GTDB-Tk RUNS COMPLETE ==="
notify "[shotgun] GTDB-Tk ALL DONE" "All classify_wf runs completed.\n\nSummary:\n$(tail -30 "$LOG")"
