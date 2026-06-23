#!/bin/bash
set -euo pipefail
cd /path/to/project

# =============================================================================
# Master pipeline: Shotgun metagenomics platform comparison
# Runs everything from QC to resistome annotation for 3 samples × 7 strategies
# =============================================================================

# ---- Tool paths ----
CONDA_QC="/path/to/project/.snakemake/conda/6937df94127de1d018059ef9f7092c32_/bin"
CONDA_BINNING="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
CONDA_CHECKM2="/path/to/project/.snakemake/conda/81be49cdd1c72b099e01430288bc44d3_/bin"
SPADES="/path/to/project/.snakemake/conda/404e4f494c453694ff39e08d156367fd_/bin/metaspades.py"
OPERAMS="/path/to/project/.tools/OPERA-MS/OPERA-MS.pl"
QUAST="$CONDA_CHECKM2/quast"
CHECKM2="$CONDA_CHECKM2/checkm2"
BOWTIE2_BUILD="$CONDA_BINNING/bowtie2-build"
BOWTIE2="$CONDA_BINNING/bowtie2"
SAMTOOLS="$CONDA_BINNING/samtools"
METABAT2="$CONDA_BINNING/metabat2"
JGI_DEPTH="$CONDA_BINNING/jgi_summarize_bam_contig_depths"
DAS_TOOL="$CONDA_BINNING/../share/das_tool-1.1.7-0/DAS_Tool"

# ---- Databases ----
KRAKEN2_DB="db/kraken2"
CHECKM2_DB="$HOME/DB/checkm2/CheckM2_database/uniref100.KO.1.dmnd"
GENOMAD_DB="$HOME/DB/genomad_db"
GTDBTK_DB="$HOME/DB/gtdbtk"

# ---- Config ----
SAMPLES=(C P DF)
THREADS=32
LOG="run_all.log"

# Add binning tools to PATH so DAS_Tool can find pullseq etc.
export PATH="$CONDA_BIN:$PATH"

# Host references (adjust paths as needed)
declare -A HOST_REF
HOST_REF[C]="db/host/cattle/genome.fa"
HOST_REF[P]="db/host/pig/genome.fa"
HOST_REF[DF]="db/host/human/genome.fa"

notify() { bash notify.sh "$1" "$2" 2>/dev/null || true; }
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

# =============================================================================
# 1. QC / Trimming
# =============================================================================
log "===== STEP 1: QC ====="
for sample in "${SAMPLES[@]}"; do
    # Illumina (fastp)
    if [ ! -f "results/qc/${sample}_illumina_1.fastq.gz" ]; then
        log "  QC ${sample} Illumina"
        mkdir -p results/qc
        fastp \
            -i "raw/${sample}_illumina_1.fastq.gz" \
            -I "raw/${sample}_illumina_2.fastq.gz" \
            -o "results/qc/${sample}_illumina_1.fastq.gz" \
            -O "results/qc/${sample}_illumina_2.fastq.gz" \
            -j "results/qc/${sample}_illumina_fastp.json" \
            -h "results/qc/${sample}_illumina_fastp.html" \
            --thread "$THREADS" 2>> "$LOG"
    fi

    # ONT (NanoFilt + Porechop)
    if [ ! -f "results/qc/${sample}_ont.fastq.gz" ]; then
        log "  QC ${sample} ONT"
        porechop -i "raw/${sample}_ont.fastq.gz" -o "results/qc/${sample}_ont_chopped.fastq.gz" -t "$THREADS" 2>> "$LOG"
        gunzip -c "results/qc/${sample}_ont_chopped.fastq.gz" | \
            NanoFilt -q 10 -l 500 | gzip > "results/qc/${sample}_ont.fastq.gz" 2>> "$LOG"
        rm -f "results/qc/${sample}_ont_chopped.fastq.gz"
    fi

    # PacBio HiFi (no trimming needed, just copy/link)
    if [ ! -f "results/qc/${sample}_pacbio.fastq.gz" ]; then
        log "  QC ${sample} PacBio (link)"
        ln -sf "$(readlink -f raw/${sample}_pacbio.fastq.gz)" "results/qc/${sample}_pacbio.fastq.gz"
    fi
done
log "  QC complete."

# =============================================================================
# 2. Host removal
# =============================================================================
log "===== STEP 2: Host removal ====="
for sample in "${SAMPLES[@]}"; do
    ref="${HOST_REF[$sample]}"

    # Build index if needed
    if [ ! -f "${ref}.1.bt2" ]; then
        "$BOWTIE2_BUILD" "$ref" "$ref" --threads "$THREADS" 2>> "$LOG"
    fi

    # Illumina
    if [ ! -f "results/hostremoval/${sample}_illumina_1.fastq.gz" ]; then
        log "  Host removal ${sample} Illumina"
        mkdir -p results/hostremoval
        "$BOWTIE2" -x "$ref" \
            -1 "results/qc/${sample}_illumina_1.fastq.gz" \
            -2 "results/qc/${sample}_illumina_2.fastq.gz" \
            --un-conc-gz "results/hostremoval/${sample}_illumina_%.fastq.gz" \
            --threads "$THREADS" -S /dev/null 2>> "$LOG"
        mv "results/hostremoval/${sample}_illumina_1.fastq.gz" "results/hostremoval/${sample}_illumina_1.fastq.gz" 2>/dev/null || true
        mv "results/hostremoval/${sample}_illumina_2.fastq.gz" "results/hostremoval/${sample}_illumina_2.fastq.gz" 2>/dev/null || true
    fi

    # Long reads (ONT, PacBio)
    for platform in ont pacbio; do
        if [ ! -f "results/hostremoval/${sample}_${platform}.fastq.gz" ]; then
            log "  Host removal ${sample} ${platform}"
            minimap2 -ax map-ont "$ref" "results/qc/${sample}_${platform}.fastq.gz" -t "$THREADS" 2>> "$LOG" | \
                "$SAMTOOLS" view -b -f 4 - 2>> "$LOG" | \
                "$SAMTOOLS" fastq - 2>> "$LOG" | gzip > "results/hostremoval/${sample}_${platform}.fastq.gz"
        fi
    done
done
log "  Host removal complete."

# =============================================================================
# 3. Assembly (7 strategies per sample)
# =============================================================================
log "===== STEP 3: Assembly ====="
for sample in "${SAMPLES[@]}"; do
    r1="results/hostremoval/${sample}_illumina_1.fastq.gz"
    r2="results/hostremoval/${sample}_illumina_2.fastq.gz"
    lr_ont="results/hostremoval/${sample}_ont.fastq.gz"
    lr_pb="results/hostremoval/${sample}_pacbio.fastq.gz"

    # 3a. Illumina - MEGAHIT
    outdir="results/assembly/${sample}_illumina_megahit"
    if [ ! -f "$outdir/contigs.fa" ]; then
        log "  Assembly ${sample} MEGAHIT"
        rm -rf "$outdir"
        megahit -1 "$r1" -2 "$r2" -o "$outdir" --min-contig-len 1000 -t "$THREADS" 2>> "$LOG"
        mv "$outdir/final.contigs.fa" "$outdir/contigs.fa"
    fi

    # 3b. ONT - metaFlye
    outdir="results/assembly/${sample}_ont"
    if [ ! -f "$outdir/contigs.fa" ]; then
        log "  Assembly ${sample} metaFlye"
        flye --nano-hq "$lr_ont" -o "$outdir" -t "$THREADS" --min-overlap 1000 --meta 2>> "$LOG"
        mv "$outdir/assembly.fasta" "$outdir/contigs.fa"
    fi

    # 3c. PacBio - hifiasm-meta
    outdir="results/assembly/${sample}_pacbio"
    if [ ! -f "$outdir/contigs.fa" ]; then
        log "  Assembly ${sample} hifiasm-meta"
        HIFIASM=".snakemake/hifiasm-meta/hifiasm_meta"
        mkdir -p "$outdir"
        "$HIFIASM" -t "$THREADS" -o "$outdir/asm" "$lr_pb" 2>> "$LOG"
        gfatools gfa2fa "$outdir/asm.p_ctg.gfa" > "$outdir/contigs.fa" 2>> "$LOG"
    fi

    # 3d. Hybrid metaSPAdes + ONT
    outdir="results/assembly/${sample}_hybrid_ont"
    if [ ! -f "$outdir/contigs.fa" ]; then
        log "  Assembly ${sample} metaSPAdes hybrid ONT"
        "$SPADES" -1 "$r1" -2 "$r2" --nanopore "$lr_ont" -o "$outdir" -t "$THREADS" -m 500 2>> "$LOG"
        seqkit seq -m 1000 "$outdir/scaffolds.fasta" > "$outdir/contigs.fa" 2>> "$LOG"
    fi

    # 3e. Hybrid metaSPAdes + PacBio
    outdir="results/assembly/${sample}_hybrid_pacbio"
    if [ ! -f "$outdir/contigs.fa" ]; then
        log "  Assembly ${sample} metaSPAdes hybrid PacBio"
        "$SPADES" -1 "$r1" -2 "$r2" --pacbio "$lr_pb" -o "$outdir" -t "$THREADS" -m 500 2>> "$LOG"
        seqkit seq -m 1000 "$outdir/scaffolds.fasta" > "$outdir/contigs.fa" 2>> "$LOG"
    fi

    # 3f. Hybrid OPERA-MS + ONT
    outdir="results/assembly/${sample}_operams_ont"
    if [ ! -f "$outdir/contigs.fa" ]; then
        log "  Assembly ${sample} OPERA-MS ONT"
        mkdir -p "$outdir"
        lr_unzip="$outdir/${sample}_ont.fastq"
        [ ! -f "$lr_unzip" ] && zcat "$lr_ont" > "$lr_unzip"
        perl "$OPERAMS" \
            --contig-file "results/assembly/${sample}_illumina_megahit/contigs.fa" \
            --short-read1 "$r1" --short-read2 "$r2" \
            --long-read "$lr_unzip" \
            --out-dir "$outdir" --num-processors "$THREADS" \
            --no-ref-clustering --no-polishing 2>> "$LOG" || true
        [ -f "$outdir/contigs.fasta" ] && ln -sf contigs.fasta "$outdir/contigs.fa"
        rm -f "$lr_unzip"
    fi

    # 3g. Hybrid OPERA-MS + PacBio
    outdir="results/assembly/${sample}_operams_pacbio"
    if [ ! -f "$outdir/contigs.fa" ]; then
        log "  Assembly ${sample} OPERA-MS PacBio"
        mkdir -p "$outdir"
        lr_unzip="$outdir/${sample}_pacbio.fastq"
        [ ! -f "$lr_unzip" ] && zcat "$lr_pb" > "$lr_unzip"
        perl "$OPERAMS" \
            --contig-file "results/assembly/${sample}_illumina_megahit/contigs.fa" \
            --short-read1 "$r1" --short-read2 "$r2" \
            --long-read "$lr_unzip" \
            --out-dir "$outdir" --num-processors "$THREADS" \
            --no-ref-clustering --no-polishing 2>> "$LOG" || true
        [ -f "$outdir/contigs.fasta" ] && ln -sf contigs.fasta "$outdir/contigs.fa"
        rm -f "$lr_unzip"
    fi
done
log "  Assembly complete."

# =============================================================================
# 4. QUAST
# =============================================================================
log "===== STEP 4: QUAST ====="
for sample in "${SAMPLES[@]}"; do
    for strategy in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        contigs="results/assembly/${sample}_${strategy}/contigs.fa"
        quast_dir="results/assembly/${sample}_${strategy}/quast"
        if [ -f "$contigs" ] && [ ! -d "$quast_dir" ]; then
            log "  QUAST ${sample}_${strategy}"
            "$QUAST" "$contigs" -o "$quast_dir" --min-contig 1000 2>> "$LOG" || true
        fi
    done
done
log "  QUAST complete."

# =============================================================================
# 5. Taxonomy (read-based, 3 platforms only)
# =============================================================================
log "===== STEP 5: Taxonomy (Kraken2/Bracken) ====="
for sample in "${SAMPLES[@]}"; do
    # Illumina
    if [ ! -f "results/taxonomy/kraken2/${sample}_illumina.kreport" ]; then
        log "  Kraken2 ${sample} Illumina"
        mkdir -p results/taxonomy/kraken2 results/taxonomy/bracken
        kraken2 --db "$KRAKEN2_DB" \
            --paired "results/hostremoval/${sample}_illumina_1.fastq.gz" "results/hostremoval/${sample}_illumina_2.fastq.gz" \
            --threads "$THREADS" --confidence 0.1 --minimum-hit-groups 3 \
            --report "results/taxonomy/kraken2/${sample}_illumina.kreport" \
            --output "results/taxonomy/kraken2/${sample}_illumina.kraken2" \
            --gzip-compressed 2>> "$LOG"
    fi

    # Long reads
    for platform in ont pacbio; do
        if [ ! -f "results/taxonomy/kraken2/${sample}_${platform}.kreport" ]; then
            log "  Kraken2 ${sample} ${platform}"
            kraken2 --db "$KRAKEN2_DB" \
                "results/hostremoval/${sample}_${platform}.fastq.gz" \
                --threads "$THREADS" --confidence 0.1 --minimum-hit-groups 3 \
                --report "results/taxonomy/kraken2/${sample}_${platform}.kreport" \
                --output "results/taxonomy/kraken2/${sample}_${platform}.kraken2" \
                --gzip-compressed 2>> "$LOG"
        fi
    done

    # Bracken
    for platform in illumina ont pacbio; do
        if [ ! -f "results/taxonomy/bracken/${sample}_${platform}.bracken" ]; then
            log "  Bracken ${sample} ${platform}"
            bracken -d "$KRAKEN2_DB" \
                -i "results/taxonomy/kraken2/${sample}_${platform}.kreport" \
                -o "results/taxonomy/bracken/${sample}_${platform}.bracken" \
                -w "results/taxonomy/bracken/${sample}_${platform}.breport" \
                -r 150 -l S -t 10 2>> "$LOG"
        fi
    done
done
log "  Taxonomy complete."

# =============================================================================
# 6. Prokka (all 21 assemblies)
# =============================================================================
log "===== STEP 6: Prokka ====="
for sample in "${SAMPLES[@]}"; do
    for strategy in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        label="${sample}_${strategy}"
        contigs="results/assembly/${label}/contigs.fa"
        if [ -f "$contigs" ] && [ ! -f "results/prokka/${label}/${label}.txt" ]; then
            log "  Prokka ${label}"
            conda run -n prokka prokka --outdir "results/prokka/${label}" --prefix "$label" \
                --metagenome --cpus "$THREADS" --force --centre X --compliant "$contigs" 2>&1 | tee -a "$LOG" || true
        fi
    done
done
log "  Prokka complete."

# =============================================================================
# 7. geNomad (all 21 assemblies)
# =============================================================================
log "===== STEP 7: geNomad ====="
for sample in "${SAMPLES[@]}"; do
    for strategy in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        label="${sample}_${strategy}"
        contigs="results/assembly/${label}/contigs.fa"
        genomad_dir="results/genomad_assemblies/${label}"
        if [ -f "$contigs" ] && [ ! -f "$genomad_dir/contigs_summary/contigs_plasmid_summary.tsv" ]; then
            log "  geNomad ${label}"
            genomad end-to-end --threads "$THREADS" "$contigs" "$genomad_dir" "$GENOMAD_DB" 2>&1 | tee -a "$LOG" || true
        fi
    done
done
log "  geNomad complete."

# =============================================================================
# 8. AMRFinderPlus on plasmid contigs
# =============================================================================
log "===== STEP 8: AMRFinderPlus (plasmid contigs) ====="
mkdir -p results/amrfinder_plasmids
for sample in "${SAMPLES[@]}"; do
    for strategy in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        label="${sample}_${strategy}"
        fna="results/genomad_assemblies/${label}/contigs_summary/contigs_plasmid.fna"
        out="results/amrfinder_plasmids/${label}_plasmid_amr.tsv"
        if [ -f "$fna" ] && [ ! -f "$out" ]; then
            log "  AMRFinderPlus ${label}"
            conda run -n radar-amr amrfinder -n "$fna" --threads "$THREADS" --plus -o "$out" 2>&1 | tee -a "$LOG" || true
        fi
    done
done
log "  AMRFinderPlus complete."

# =============================================================================
# 9. Binning (MetaBat2 + DAS Tool, all 21 assemblies)
# =============================================================================
log "===== STEP 9: Binning ====="
for sample in "${SAMPLES[@]}"; do
    for strategy in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        label="${sample}_${strategy}"
        contigs="results/assembly/${label}/contigs.fa"
        bindir="results/binning/${label}"

        if [ ! -f "$contigs" ]; then continue; fi
        if [ -d "$bindir/dastool/dastool_DASTool_bins" ]; then continue; fi

        log "  Binning ${label}"
        mkdir -p "$bindir"

        "$BOWTIE2_BUILD" "$contigs" "$bindir/contigs_idx" --threads "$THREADS" 2>> "$LOG"
        "$BOWTIE2" -x "$bindir/contigs_idx" \
            -1 "results/hostremoval/${sample}_illumina_1.fastq.gz" \
            -2 "results/hostremoval/${sample}_illumina_2.fastq.gz" \
            --threads "$THREADS" 2>> "$LOG" | \
            "$SAMTOOLS" sort -@ "$THREADS" -o "$bindir/mapped.sorted.bam" 2>> "$LOG"
        "$SAMTOOLS" index "$bindir/mapped.sorted.bam" 2>> "$LOG"

        "$JGI_DEPTH" --outputDepth "$bindir/depth.txt" "$bindir/mapped.sorted.bam" 2>> "$LOG"

        mkdir -p "$bindir/metabat2"
        "$METABAT2" -i "$contigs" -a "$bindir/depth.txt" -o "$bindir/metabat2/bin" -t "$THREADS" 2>> "$LOG" || true

        mkdir -p "$bindir/dastool"
        for binfile in "$bindir/metabat2"/bin.*.fa; do
            binname=$(basename "$binfile" .fa)
            grep ">" "$binfile" | sed "s/>//" | awk -v b="$binname" '{print $1"\t"b}'
        done > "$bindir/dastool/metabat2.tsv"

        "$DAS_TOOL" -i "$bindir/dastool/metabat2.tsv" -l metabat2 \
            -c "$contigs" -o "$bindir/dastool/dastool" \
            --threads "$THREADS" --write_bins \
            --search_engine diamond 2>> "$LOG" || true

        log "  Binning ${label} done."
    done
done
log "  Binning complete."

# =============================================================================
# 10. CheckM2 (all bins)
# =============================================================================
log "===== STEP 10: CheckM2 ====="
for sample in "${SAMPLES[@]}"; do
    for strategy in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        label="${sample}_${strategy}"
        bindir="results/binning/${label}/dastool/dastool_DASTool_bins"
        outdir="results/binning/${label}/checkm2"

        if [ ! -d "$bindir" ]; then continue; fi
        if [ -f "$outdir/quality_report.tsv" ]; then continue; fi

        log "  CheckM2 ${label}"
        rm -rf "$outdir"
        "$CHECKM2" predict \
            --input "$bindir" \
            --output-directory "$outdir" \
            --threads "$THREADS" \
            --database_path "$CHECKM2_DB" \
            -x fa 2>&1 | tee -a "$LOG" || true
    done
done
log "  CheckM2 complete."

# =============================================================================
# 11. GTDB-Tk (all bins)
# =============================================================================
log "===== STEP 11: GTDB-Tk ====="
export GTDBTK_DATA_PATH="$GTDBTK_DB"
for sample in "${SAMPLES[@]}"; do
    for strategy in illumina_megahit ont pacbio hybrid_ont hybrid_pacbio operams_ont operams_pacbio; do
        label="${sample}_${strategy}"
        bindir="results/binning/${label}/dastool/dastool_DASTool_bins"
        outdir="results/binning/${label}/gtdbtk"

        if [ ! -d "$bindir" ]; then continue; fi
        if [ -f "$outdir/gtdbtk.bac120.summary.tsv" ] || [ -f "$outdir/classify/gtdbtk.bac120.summary.tsv" ]; then continue; fi

        log "  GTDB-Tk ${label}"
        GTDBTK_DATA_PATH="$GTDBTK_DB" conda run -n radar-gtdbtk \
            gtdbtk classify_wf \
            --genome_dir "$bindir" \
            --out_dir "$outdir" \
            --cpus "$THREADS" \
            --extension fa 2>&1 | tee -a "$LOG" || true
    done
done
log "  GTDB-Tk complete."

# =============================================================================
# DONE
# =============================================================================
log "=========================================="
log "===== ALL PIPELINE STEPS COMPLETE ========"
log "=========================================="
notify "[shotgun] FULL PIPELINE COMPLETE" "All 11 steps finished.\n\n$(tail -30 "$LOG")"
