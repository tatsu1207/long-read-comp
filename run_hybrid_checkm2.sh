#!/bin/bash
set -euo pipefail
cd /path/to/project

CHECKM2_BIN="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/checkm2"
CHECKM2_DB="$HOME/DB/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
THREADS=24
LOG="hybrid_checkm2.log"

notify() { bash notify.sh "$1" "$2"; }
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

log "Running CheckM2 on metaSPAdes hybrid bins..."
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_hybrid_${lr_platform}"
        bindir="results/binning/${label}/dastool/dastool_DASTool_bins"
        outdir="results/binning/${label}/checkm2"

        if [ ! -d "$bindir" ]; then
            log "  SKIP $label: no bins"
            continue
        fi
        if [ -f "$outdir/quality_report.tsv" ]; then
            log "  SKIP $label: already done"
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

log "=== ALL metaSPAdes hybrid CheckM2 COMPLETE ==="

# ============================================================
# GTDB-Tk on metaSPAdes hybrid bins
# ============================================================
GTDBTK_ENV="radar-gtdbtk"
export GTDBTK_DATA_PATH="$HOME/DB/gtdbtk"

log "Running GTDB-Tk on metaSPAdes hybrid bins..."
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_hybrid_${lr_platform}"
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

log "=== ALL metaSPAdes hybrid CheckM2 + GTDB-Tk COMPLETE ==="
notify "[shotgun] metaSPAdes hybrid CheckM2+GTDB-Tk DONE" "$(tail -20 "$LOG")"

# Auto-launch cleanup to fill any missing steps
log "Auto-launching cleanup script..."
bash /path/to/project/run_cleanup.sh 2>&1 | tee -a "$LOG"
