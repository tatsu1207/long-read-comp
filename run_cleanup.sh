#!/bin/bash
set -euo pipefail
cd /path/to/project

# Tool paths
CONDA_BIN="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
QUAST="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/quast"
CHECKM2="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/checkm2"
CHECKM2_DB="$HOME/DB/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
GENOMAD_DB="$HOME/DB/genomad_db"
THREADS=32
LOG="cleanup.log"
export PATH="$CONDA_BIN:$PATH"

notify() { bash notify.sh "$1" "$2" 2>/dev/null || true; }
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

log "=== Cleanup: filling missing steps ==="

for sample in C P DF; do
    for strategy in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        label="${sample}_${strategy}"
        contigs="results/assembly/${label}/contigs.fa"
        [ ! -f "$contigs" ] && continue

        # QUAST
        if [ ! -d "results/assembly/${label}/quast" ]; then
            log "  QUAST ${label}"
            "$QUAST" "$contigs" -o "results/assembly/${label}/quast" --min-contig 1000 2>> "$LOG" || true
        fi

        # Prokka
        if [ ! -f "results/prokka/${label}/${label}.txt" ]; then
            log "  Prokka ${label}"
            rm -rf "results/prokka/${label}" 2>/dev/null
            conda run -n prokka prokka --outdir "results/prokka/${label}" --prefix "$label" \
                --metagenome --cpus "$THREADS" --force --centre X --compliant "$contigs" 2>&1 | tee -a "$LOG" || true
        fi

        # geNomad
        if [ ! -f "results/genomad_assemblies/${label}/contigs_summary/contigs_plasmid_summary.tsv" ]; then
            log "  geNomad ${label}"
            genomad end-to-end --threads "$THREADS" "$contigs" "results/genomad_assemblies/${label}" "$GENOMAD_DB" 2>&1 | tee -a "$LOG" || true
        fi

        # AMRFinderPlus
        fna="results/genomad_assemblies/${label}/contigs_summary/contigs_plasmid.fna"
        out="results/amrfinder_plasmids/${label}_plasmid_amr.tsv"
        if [ -f "$fna" ] && [ ! -f "$out" ]; then
            log "  AMRFinderPlus ${label}"
            conda run -n radar-amr amrfinder -n "$fna" --threads "$THREADS" --plus -o "$out" 2>&1 | tee -a "$LOG" || true
        fi

        # Binning
        bindir="results/binning/${label}"
        if [ -f "$contigs" ] && [ ! -d "$bindir/dastool/dastool_DASTool_bins" ]; then
            log "  Binning ${label}"
            mkdir -p "$bindir"
            "$CONDA_BIN/bowtie2-build" "$contigs" "$bindir/contigs_idx" --threads "$THREADS" 2>> "$LOG"
            "$CONDA_BIN/bowtie2" -x "$bindir/contigs_idx" \
                -1 "results/hostremoval/${sample}_illumina_1.fastq.gz" \
                -2 "results/hostremoval/${sample}_illumina_2.fastq.gz" \
                --threads "$THREADS" 2>> "$LOG" | \
                "$CONDA_BIN/samtools" sort -@ "$THREADS" -o "$bindir/mapped.sorted.bam" 2>> "$LOG"
            "$CONDA_BIN/samtools" index "$bindir/mapped.sorted.bam" 2>> "$LOG"
            "$CONDA_BIN/jgi_summarize_bam_contig_depths" --outputDepth "$bindir/depth.txt" "$bindir/mapped.sorted.bam" 2>> "$LOG"
            mkdir -p "$bindir/metabat2"
            "$CONDA_BIN/metabat2" -i "$contigs" -a "$bindir/depth.txt" -o "$bindir/metabat2/bin" -t "$THREADS" 2>> "$LOG" || true
            mkdir -p "$bindir/dastool"
            for binfile in "$bindir/metabat2"/bin.*.fa; do
                binname=$(basename "$binfile" .fa)
                grep ">" "$binfile" | sed "s/>//" | awk -v b="$binname" '{print $1"\t"b}'
            done > "$bindir/dastool/metabat2.tsv"
            "$CONDA_BIN/../share/das_tool-1.1.7-0/DAS_Tool" -i "$bindir/dastool/metabat2.tsv" -l metabat2 \
                -c "$contigs" -o "$bindir/dastool/dastool" \
                --threads "$THREADS" --write_bins --search_engine diamond 2>> "$LOG" || true
            log "  Binning ${label} done."
        fi

        # CheckM2
        bindir_bins="results/binning/${label}/dastool/dastool_DASTool_bins"
        if [ -d "$bindir_bins" ] && [ ! -f "results/binning/${label}/checkm2/quality_report.tsv" ]; then
            log "  CheckM2 ${label}"
            rm -rf "results/binning/${label}/checkm2"
            "$CHECKM2" predict --input "$bindir_bins" --output-directory "results/binning/${label}/checkm2" \
                --threads "$THREADS" --database_path "$CHECKM2_DB" -x fa 2>&1 | tee -a "$LOG" || true
        fi

        # GTDB-Tk
        outdir="results/binning/${label}/gtdbtk"
        if [ -d "$bindir_bins" ] && [ ! -f "$outdir/gtdbtk.bac120.summary.tsv" ] && [ ! -f "$outdir/classify/gtdbtk.bac120.summary.tsv" ]; then
            log "  GTDB-Tk ${label}"
            GTDBTK_DATA_PATH="$HOME/DB/gtdbtk" conda run -n radar-gtdbtk \
                gtdbtk classify_wf --genome_dir "$bindir_bins" --out_dir "$outdir" \
                --cpus "$THREADS" --extension fa 2>&1 | tee -a "$LOG" || true
        fi
    done
done

# Final status
log ""
log "=== Cleanup complete. Final status: ==="
for step in QUAST Prokka geNomad AMRFinder Binning CheckM2 GTDB-Tk; do
    d=0
    for s in C P DF; do for st in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        label="${s}_${st}"
        case $step in
            QUAST) [ -d "results/assembly/${label}/quast" ] && ((d++));;
            Prokka) [ -f "results/prokka/${label}/${label}.txt" ] && ((d++));;
            geNomad) [ -f "results/genomad_assemblies/${label}/contigs_summary/contigs_plasmid_summary.tsv" ] && ((d++));;
            AMRFinder) [ -f "results/amrfinder_plasmids/${label}_plasmid_amr.tsv" ] && ((d++));;
            Binning) [ -d "results/binning/${label}/dastool/dastool_DASTool_bins" ] && ((d++));;
            CheckM2) [ -f "results/binning/${label}/checkm2/quality_report.tsv" ] && ((d++));;
            GTDB-Tk) outdir="results/binning/${label}/gtdbtk"; ([ -f "$outdir/gtdbtk.bac120.summary.tsv" ] || [ -f "$outdir/classify/gtdbtk.bac120.summary.tsv" ]) && ((d++));;
        esac
    done; done
    printf "  %-12s %d/21\n" "$step" "$d"
done

log "=========================================="
notify "[shotgun] CLEANUP COMPLETE" "All missing steps filled.\n\n$(tail -30 "$LOG")"
