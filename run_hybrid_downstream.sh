#!/bin/bash
set -euo pipefail
cd /path/to/project

# Tool paths
CONDA_BIN="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
QUAST="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/quast"
BOWTIE2_BUILD="$CONDA_BIN/bowtie2-build"
BOWTIE2="$CONDA_BIN/bowtie2"
SAMTOOLS="$CONDA_BIN/samtools"
METABAT2="$CONDA_BIN/metabat2"
JGI_DEPTH="$CONDA_BIN/jgi_summarize_bam_contig_depths"
DAS_TOOL="$CONDA_BIN/../share/das_tool-1.1.7-0/DAS_Tool"
THREADS=32
LOG="hybrid_downstream.log"

# Add binning tools to PATH so DAS_Tool can find pullseq etc.
export PATH="$CONDA_BIN:$PATH"

notify() { bash notify.sh "$1" "$2"; }
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_hybrid_${lr_platform}"
        contigs="results/assembly/${label}/contigs.fa"

        if [ ! -f "$contigs" ]; then
            log "SKIP $label: no contigs"
            continue
        fi

        # QUAST
        if [ ! -d "results/assembly/${label}/quast" ]; then
            log "  QUAST $label"
            "$QUAST" "$contigs" -o "results/assembly/${label}/quast" --min-contig 1000 2>> "$LOG" || true
        fi

        # Prokka
        if [ ! -f "results/prokka/${label}/${label}.txt" ]; then
            log "  Prokka $label"
            conda run -n prokka prokka --outdir "results/prokka/${label}" --prefix "$label" \
                --metagenome --cpus "$THREADS" --force --centre X --compliant "$contigs" 2>&1 | tee -a "$LOG" || true
        fi

        # geNomad
        if [ ! -f "results/genomad_assemblies/${label}/contigs_summary/contigs_plasmid_summary.tsv" ]; then
            log "  geNomad $label"
            genomad end-to-end --threads "$THREADS" "$contigs" "results/genomad_assemblies/${label}" ~/DB/genomad_db 2>&1 | tee -a "$LOG" || true
        fi

        # AMRFinderPlus on plasmid contigs
        fna="results/genomad_assemblies/${label}/contigs_summary/contigs_plasmid.fna"
        out="results/amrfinder_plasmids/${label}_plasmid_amr.tsv"
        if [ -f "$fna" ] && [ ! -f "$out" ]; then
            log "  AMRFinderPlus $label"
            conda run -n radar-amr amrfinder -n "$fna" --threads "$THREADS" --plus -o "$out" 2>&1 | tee -a "$LOG" || true
        fi

        # Binning
        bindir="results/binning/${label}"
        if [ ! -d "$bindir/dastool/dastool_DASTool_bins" ]; then
            log "  Binning $label..."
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

            log "  Binning $label done."
        fi

        log "  Downstream $label complete."
    done
done

log "=== ALL HYBRID DOWNSTREAM COMPLETE ==="
notify "[shotgun] Hybrid downstream DONE" "QUAST, Prokka, geNomad, AMRFinder, Binning all complete.\n\n$(tail -20 "$LOG")"
