#!/bin/bash
set -euo pipefail

SPADES="/path/to/project/.snakemake/conda/404e4f494c453694ff39e08d156367fd_/bin/metaspades.py"
SEQKIT="seqkit"
THREADS=32
MIN_CONTIG=1000
LOG="hybrid_assembly.log"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

for sample in C P DF; do
    for lr_platform in ont pacbio; do

        if [ "$lr_platform" = "ont" ]; then
            lr_flag="--nanopore"
            label="${sample}_hybrid_ont"
        else
            lr_flag="--pacbio"
            label="${sample}_hybrid_pacbio"
        fi

        outdir="results/assembly/${label}"
        r1="results/hostremoval/${sample}_illumina_1.fastq.gz"
        r2="results/hostremoval/${sample}_illumina_2.fastq.gz"
        lr="results/hostremoval/${sample}_${lr_platform}.fastq.gz"

        if [ -f "$outdir/contigs.fa" ]; then
            log "SKIP $label: contigs.fa already exists"
            continue
        fi

        log "=== Starting hybrid assembly: $label ==="
        log "  Illumina: $r1 $r2"
        log "  Long reads ($lr_platform): $lr"

        mkdir -p "$outdir"

        "$SPADES" \
            -1 "$r1" -2 "$r2" \
            $lr_flag "$lr" \
            -o "$outdir" \
            -t "$THREADS" \
            -m 500 \
            2>&1 | tee -a "$LOG"

        # Filter by min contig length
        if [ -f "$outdir/scaffolds.fasta" ]; then
            "$SEQKIT" seq -m "$MIN_CONTIG" "$outdir/scaffolds.fasta" > "$outdir/contigs.fa" 2>> "$LOG"
            log "$label assembly done: $(grep -c '>' "$outdir/contigs.fa") contigs"
        else
            log "ERROR: $label scaffolds.fasta not found"
        fi
    done
done

log "=== All hybrid assemblies complete ==="

# ============================================================
# Run QUAST on hybrid assemblies
# ============================================================
log "Running QUAST on hybrid assemblies..."
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_hybrid_${lr_platform}"
        contigs="results/assembly/${label}/contigs.fa"
        quast_dir="results/assembly/${label}/quast"
        if [ -f "$contigs" ] && [ ! -d "$quast_dir" ]; then
            log "  QUAST $label"
            quast "$contigs" -o "$quast_dir" --min-contig 1000 2>> "$LOG"
        fi
    done
done

# ============================================================
# Run Prokka on hybrid assemblies
# ============================================================
log "Running Prokka on hybrid assemblies..."
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_hybrid_${lr_platform}"
        contigs="results/assembly/${label}/contigs.fa"
        outdir="results/prokka/${label}"
        if [ -f "$contigs" ] && [ ! -f "$outdir/${label}.txt" ]; then
            log "  Prokka $label"
            conda run -n prokka prokka --outdir "$outdir" --prefix "$label" \
                --metagenome --cpus "$THREADS" --force "$contigs" 2>&1 | tee -a "$LOG"
        fi
    done
done

# ============================================================
# Run geNomad on hybrid assemblies
# ============================================================
log "Running geNomad on hybrid assemblies..."
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_hybrid_${lr_platform}"
        contigs="results/assembly/${label}/contigs.fa"
        outdir="results/genomad_assemblies/${label}"
        if [ -f "$contigs" ] && [ ! -f "$outdir/contigs_summary/contigs_plasmid_summary.tsv" ]; then
            log "  geNomad $label"
            genomad end-to-end --threads "$THREADS" "$contigs" "$outdir" ~/DB/genomad_db 2>&1 | tee -a "$LOG"
        fi
    done
done

# ============================================================
# Run AMRFinderPlus on hybrid plasmid contigs
# ============================================================
log "Running AMRFinderPlus on hybrid plasmid contigs..."
mkdir -p results/amrfinder_plasmids
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_hybrid_${lr_platform}"
        fna="results/genomad_assemblies/${label}/contigs_summary/contigs_plasmid.fna"
        out="results/amrfinder_plasmids/${label}_plasmid_amr.tsv"
        if [ -f "$fna" ] && [ ! -f "$out" ]; then
            log "  AMRFinderPlus $label"
            conda run -n radar-amr amrfinder -n "$fna" --threads "$THREADS" --plus -o "$out" 2>&1 | tee -a "$LOG"
        fi
    done
done

# ============================================================
# Run binning pipeline on hybrid assemblies
# ============================================================
log "Running binning on hybrid assemblies..."
for sample in C P DF; do
    for lr_platform in ont pacbio; do
        label="${sample}_hybrid_${lr_platform}"
        contigs="results/assembly/${label}/contigs.fa"
        bindir="results/binning/${label}"

        if [ ! -f "$contigs" ]; then
            log "  SKIP $label: no contigs"
            continue
        fi
        if [ -d "$bindir/dastool/dastool_DASTool_bins" ]; then
            log "  SKIP $label: binning already done"
            continue
        fi

        mkdir -p "$bindir"
        log "  Mapping reads for $label..."

        # Build bowtie2 index
        bowtie2-build "$contigs" "$bindir/contigs_idx" --threads "$THREADS" 2>> "$LOG"

        # Map Illumina reads
        bowtie2 -x "$bindir/contigs_idx" \
            -1 "results/hostremoval/${sample}_illumina_1.fastq.gz" \
            -2 "results/hostremoval/${sample}_illumina_2.fastq.gz" \
            --threads "$THREADS" 2>> "$LOG" | \
            samtools sort -@ "$THREADS" -o "$bindir/mapped.sorted.bam" 2>> "$LOG"
        samtools index "$bindir/mapped.sorted.bam" 2>> "$LOG"

        # Get depth
        jgi_summarize_bam_contig_depths --outputDepth "$bindir/depth.txt" \
            "$bindir/mapped.sorted.bam" 2>> "$LOG"

        # MetaBat2
        log "  MetaBat2 $label..."
        mkdir -p "$bindir/metabat2"
        metabat2 -i "$contigs" -a "$bindir/depth.txt" \
            -o "$bindir/metabat2/bin" \
            -t "$THREADS" 2>> "$LOG"

        # SemiBin2 (if available)
        if command -v SemiBin2 &>/dev/null; then
            log "  SemiBin2 $label..."
            mkdir -p "$bindir/semibin2"
            SemiBin2 single_easy_bin \
                -i "$contigs" -b "$bindir/mapped.sorted.bam" \
                -o "$bindir/semibin2" \
                --threads "$THREADS" 2>> "$LOG" || true
        fi

        # DAS Tool
        log "  DAS Tool $label..."
        mkdir -p "$bindir/dastool"

        # Generate contig2bin files
        for binfile in "$bindir/metabat2"/bin.*.fa; do
            binname=$(basename "$binfile" .fa)
            grep ">" "$binfile" | sed "s/>//" | awk -v b="$binname" '{print $1"\t"b}'
        done > "$bindir/dastool/metabat2.tsv"

        DAS_INPUT="$bindir/dastool/metabat2.tsv"
        DAS_LABELS="metabat2"

        if [ -d "$bindir/semibin2/output_bins" ]; then
            for binfile in "$bindir/semibin2/output_bins"/*.fa; do
                binname=$(basename "$binfile" .fa)
                grep ">" "$binfile" | sed "s/>//" | awk -v b="$binname" '{print $1"\t"b}'
            done > "$bindir/dastool/semibin2.tsv"
            DAS_INPUT="$DAS_INPUT,$bindir/dastool/semibin2.tsv"
            DAS_LABELS="$DAS_LABELS,semibin2"
        fi

        DAS_Tool -i "$DAS_INPUT" -l "$DAS_LABELS" \
            -c "$contigs" -o "$bindir/dastool/dastool" \
            --threads "$THREADS" --write_bins \
            --search_engine diamond 2>> "$LOG"

        log "  Binning $label done."
    done
done

log "=== ALL HYBRID PIPELINE COMPLETE ==="
