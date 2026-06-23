#!/bin/bash
set -euo pipefail
cd /path/to/project

OPERAMS="/path/to/project/.tools/OPERA-MS/OPERA-MS.pl"
CONDA_BIN="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
THREADS=32
LOG="operams_assembly.log"

notify() { bash notify.sh "$1" "$2"; }
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_operams_${lr_platform}"
        outdir="results/assembly/${label}"
        r1="results/hostremoval/${sample}_illumina_1.fastq.gz"
        r2="results/hostremoval/${sample}_illumina_2.fastq.gz"
        lr="results/hostremoval/${sample}_${lr_platform}.fastq.gz"

        if [ -f "$outdir/contigs.fa" ]; then
            log "SKIP $label: contigs.fa already exists"
            continue
        fi

        log "=== Starting OPERA-MS assembly: $label ==="
        mkdir -p "$outdir"

        # OPERA-MS requires uncompressed long reads
        lr_unzip="${outdir}/${sample}_${lr_platform}.fastq"
        if [ ! -f "$lr_unzip" ]; then
            log "  Decompressing long reads..."
            zcat "$lr" > "$lr_unzip"
        fi

        # Use existing MEGAHIT assembly as backbone
        megahit_contigs="results/assembly/${sample}_illumina_megahit/contigs.fa"

        if ! perl "$OPERAMS" \
            --contig-file "$megahit_contigs" \
            --short-read1 "$r1" \
            --short-read2 "$r2" \
            --long-read "$lr_unzip" \
            --out-dir "$outdir" \
            --num-processors "$THREADS" \
            --no-ref-clustering \
            --no-polishing 2>&1 | tee -a "$LOG"; then
            # Check if contigs exist despite error (polishing may fail after assembly succeeds)
            if [ ! -f "$outdir/contigs.fasta" ]; then
                log "ERROR: OPERA-MS failed on $label (no contigs produced)"
                notify "[shotgun] OPERA-MS FAILED on $label" "Assembly failed.\n\nLast 20 lines:\n$(tail -20 "$LOG")"
                continue
            else
                log "WARNING: OPERA-MS had errors on $label but contigs.fasta exists (likely polishing failure). Proceeding."
            fi
        fi

        # Link final contigs
        if [ -f "$outdir/contigs.polished.fasta" ]; then
            ln -sf contigs.polished.fasta "$outdir/contigs.fa"
        elif [ -f "$outdir/contigs.fasta" ]; then
            ln -sf contigs.fasta "$outdir/contigs.fa"
        fi

        # Clean up decompressed long reads
        rm -f "$lr_unzip"

        log "$label assembly done: $(grep -c '>' "$outdir/contigs.fa") contigs"
    done
done

log "=== All OPERA-MS assemblies complete ==="

# ============================================================
# Downstream: QUAST, Prokka, geNomad, AMRFinderPlus
# ============================================================
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_operams_${lr_platform}"
        contigs="results/assembly/${label}/contigs.fa"

        if [ ! -f "$contigs" ]; then
            log "SKIP downstream for $label: no contigs"
            continue
        fi

        # QUAST
        if [ ! -d "results/assembly/${label}/quast" ]; then
            log "  QUAST $label"
            /path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin/quast "$contigs" -o "results/assembly/${label}/quast" --min-contig 1000 2>> "$LOG" || true
        fi

        # Prokka
        if [ ! -f "results/prokka/${label}/${label}.txt" ]; then
            log "  Prokka $label"
            conda run -n prokka prokka --outdir "results/prokka/${label}" --prefix "$label" \
                --metagenome --cpus "$THREADS" --force "$contigs" 2>&1 | tee -a "$LOG" || true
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

            # Build bowtie2 index and map
            bowtie2-build "$contigs" "$bindir/contigs_idx" --threads "$THREADS" 2>> "$LOG"
            bowtie2 -x "$bindir/contigs_idx" \
                -1 "results/hostremoval/${sample}_illumina_1.fastq.gz" \
                -2 "results/hostremoval/${sample}_illumina_2.fastq.gz" \
                --threads "$THREADS" 2>> "$LOG" | \
                samtools sort -@ "$THREADS" -o "$bindir/mapped.sorted.bam" 2>> "$LOG"
            samtools index "$bindir/mapped.sorted.bam" 2>> "$LOG"

            # Depth
            jgi_summarize_bam_contig_depths --outputDepth "$bindir/depth.txt" \
                "$bindir/mapped.sorted.bam" 2>> "$LOG"

            # MetaBat2
            mkdir -p "$bindir/metabat2"
            metabat2 -i "$contigs" -a "$bindir/depth.txt" \
                -o "$bindir/metabat2/bin" \
                -t "$THREADS" 2>> "$LOG"

            # DAS Tool
            mkdir -p "$bindir/dastool"
            for binfile in "$bindir/metabat2"/bin.*.fa; do
                binname=$(basename "$binfile" .fa)
                grep ">" "$binfile" | sed "s/>//" | awk -v b="$binname" '{print $1"\t"b}'
            done > "$bindir/dastool/metabat2.tsv"

            DAS_Tool -i "$bindir/dastool/metabat2.tsv" -l metabat2 \
                -c "$contigs" -o "$bindir/dastool/dastool" \
                --threads "$THREADS" --write_bins \
                --search_engine diamond 2>> "$LOG"

            log "  Binning $label done."
        fi

        log "  Downstream $label complete."
    done
done

log "=== ALL OPERA-MS PIPELINE COMPLETE ==="
notify "[shotgun] OPERA-MS ALL DONE" "All OPERA-MS assemblies and downstream analysis complete.\n\nSummary:\n$(tail -30 "$LOG")"
