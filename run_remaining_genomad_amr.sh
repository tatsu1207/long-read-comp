#!/bin/bash
# Finish remaining geNomad + AMRFinderPlus jobs
# Self-contained: safe to run even if session drops

set -e
GENOMAD_DB="$HOME/DB/genomad_db"
THREADS=16
LOG="run_remaining_genomad_amr.log"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a "$LOG"; }

notify() {
Subject: $1

$2
EOF
}

# --- geNomad ---
GENOMAD_SAMPLES=(
    "C_illumina_megahit:results/assembly/C_illumina_megahit/contigs.fa"
    "P_illumina_megahit:results/assembly/P_illumina_megahit/contigs.fa"
    "DF_illumina_megahit:results/assembly/DF_illumina_megahit/contigs.fa"
    "DF_hybrid_ont:results/assembly/DF_hybrid_ont/contigs.fa"
    "DF_hybrid_pacbio:results/assembly/DF_hybrid_pacbio/contigs.fa"
    "P_hybrid_ont:results/assembly/P_hybrid_ont/contigs.fa"
    "P_hybrid_pacbio:results/assembly/P_hybrid_pacbio/contigs.fa"
)

log "Starting remaining geNomad runs..."
for entry in "${GENOMAD_SAMPLES[@]}"; do
    label="${entry%%:*}"
    contigs="${entry##*:}"
    outdir="results/genomad_assemblies/${label}"

    if [ -f "${outdir}/contigs_summary/contigs_plasmid_summary.tsv" ]; then
        log "  geNomad ${label}: already done, skipping"
        continue
    fi

    log "  geNomad ${label}: starting"
    rm -rf "$outdir" 2>/dev/null
    if genomad end-to-end --threads "$THREADS" --splits 4 "$contigs" "$outdir" "$GENOMAD_DB" >> "$LOG" 2>&1; then
        log "  geNomad ${label}: DONE"
    else
        log "  geNomad ${label}: FAILED"
    fi
done
log "All geNomad runs finished."

# --- AMRFinderPlus ---
AMR_SAMPLES=(
    "C_hybrid_pacbio"
    "DF_hybrid_ont"
    "DF_hybrid_pacbio"
    "P_hybrid_ont"
    "P_hybrid_pacbio"
)

log "Starting remaining AMRFinderPlus runs..."
for label in "${AMR_SAMPLES[@]}"; do
    fna="results/genomad_assemblies/${label}/contigs_summary/contigs_plasmid.fna"
    out="results/amrfinder_plasmids/${label}_plasmid_amr.tsv"

    if [ -f "$out" ]; then
        log "  AMRFinder ${label}: already done, skipping"
        continue
    fi

    if [ ! -f "$fna" ]; then
        log "  AMRFinder ${label}: no plasmid contigs from geNomad, creating empty output"
        echo -e "# No plasmid contigs found by geNomad" > "$out"
        continue
    fi

    log "  AMRFinder ${label}: starting"
    if conda run -n radar-amr amrfinder -n "$fna" --threads "$THREADS" --plus -o "$out" >> "$LOG" 2>&1; then
        log "  AMRFinder ${label}: DONE"
    else
        log "  AMRFinder ${label}: FAILED"
    fi
done
log "All AMRFinderPlus runs finished."

# --- Summary ---
echo "" | tee -a "$LOG"
log "=== FINAL STATUS ==="
total=0; done=0
for d in results/genomad_assemblies/*/; do
    label=$(basename "$d")
    total=$((total+1))
    [ -f "${d}contigs_summary/contigs_plasmid_summary.tsv" ] && done=$((done+1))
done
log "geNomad: ${done}/${total}"

total=0; done=0
for f in results/amrfinder_plasmids/*_plasmid_amr.tsv; do
    total=$((total+1))
    done=$((done+1))
done
log "AMRFinder: ${done} files"

# Send email notification
notify "Pipeline complete: geNomad + AMRFinder" "All remaining geNomad and AMRFinderPlus jobs finished. Check run_remaining_genomad_amr.log for details."
log "Email notification sent."
