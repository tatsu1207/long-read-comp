# =============================================================================
# Assembly Module: Platform-specific metagenome assembly
# =============================================================================


# ---- Illumina: MEGAHIT -------------------------------------------------------

rule megahit:
    """Assemble Illumina reads with MEGAHIT."""
    input:
        r1="results/hostremoval/{sample}_illumina_1.fastq.gz",
        r2="results/hostremoval/{sample}_illumina_2.fastq.gz",
    output:
        contigs="results/assembly/{sample}_illumina_megahit/contigs.fa",
    params:
        outdir="results/assembly/{sample}_illumina_megahit",
        min_contig=config["assembly"]["megahit"]["min_contig_len"],
        extra=config["assembly"]["megahit"]["extra"],
    threads: config["threads"]["megahit"]
    conda:
        "../envs/assembly_short.yaml"
    log:
        "logs/assembly/{sample}_illumina_megahit.log",
    shell:
        """
        rm -rf {params.outdir}
        megahit -1 {input.r1} -2 {input.r2} \
            -o {params.outdir} \
            --min-contig-len {params.min_contig} \
            -t {threads} \
            {params.extra} 2> {log}
        mv {params.outdir}/final.contigs.fa {output.contigs}
        """


# ---- Illumina: metaSPAdes ----------------------------------------------------

rule metaspades:
    """Assemble Illumina reads with metaSPAdes."""
    input:
        r1="results/hostremoval/{sample}_illumina_1.fastq.gz",
        r2="results/hostremoval/{sample}_illumina_2.fastq.gz",
    output:
        contigs="results/assembly/{sample}_illumina_metaspades/contigs.fa",
    params:
        outdir="results/assembly/{sample}_illumina_metaspades",
        extra=config["assembly"]["metaspades"]["extra"],
        min_contig=config["assembly"]["metaspades"]["min_contig_len"],
    threads: config["threads"]["metaspades"]
    conda:
        "../envs/assembly_short.yaml"
    log:
        "logs/assembly/{sample}_illumina_metaspades.log",
    shell:
        """
        metaspades.py -1 {input.r1} -2 {input.r2} \
            -o {params.outdir} \
            -t {threads} \
            {params.extra} 2> {log}

        # Filter by min contig length
        seqkit seq -m {params.min_contig} {params.outdir}/scaffolds.fasta > {output.contigs} 2>> {log}
        """


# ---- PacBio HiFi: hifiasm-meta -----------------------------------------------

rule hifiasm_meta:
    """Assemble PacBio HiFi reads with hifiasm-meta."""
    input:
        "results/hostremoval/{sample}_pacbio.fastq.gz",
    output:
        contigs="results/assembly/{sample}_pacbio/contigs.fa",
    params:
        prefix="results/assembly/{sample}_pacbio/asm",
        extra=config["assembly"]["hifiasm_meta"]["extra"],
    threads: config["threads"]["hifiasm_meta"]
    conda:
        "../envs/assembly_hifi.yaml"
    log:
        "logs/assembly/{sample}_pacbio_hifiasm.log",
    shell:
        """
        # Build hifiasm-meta from source if not already present
        HIFIASM_META_BIN=".snakemake/hifiasm-meta/hifiasm_meta"
        if [ ! -f "$HIFIASM_META_BIN" ]; then
            git clone https://github.com/xfengnefx/hifiasm-meta.git .snakemake/hifiasm-meta 2>> {log}
            cd .snakemake/hifiasm-meta && make -j{threads} 2>> ../../{log} && cd ../..
        fi

        mkdir -p results/assembly/{wildcards.sample}_pacbio
        $HIFIASM_META_BIN -t {threads} \
            -o {params.prefix} \
            {params.extra} \
            {input} 2> {log}

        # Convert GFA to FASTA (primary contigs)
        gfatools gfa2fa {params.prefix}.p_ctg.gfa > {output.contigs} 2>> {log}
        """


# ---- ONT: metaFlye -----------------------------------------------------------

rule metaflye:
    """Assemble ONT reads with Flye in meta mode."""
    input:
        "results/hostremoval/{sample}_ont.fastq.gz",
    output:
        contigs="results/assembly/{sample}_ont/contigs.fa",
    params:
        outdir="results/assembly/{sample}_ont",
        min_contig=config["assembly"]["metaflye"]["min_contig_len"],
        extra=config["assembly"]["metaflye"]["extra"],
    threads: config["threads"]["metaflye"]
    conda:
        "../envs/assembly_ont.yaml"
    log:
        "logs/assembly/{sample}_ont_metaflye.log",
    shell:
        """
        flye --nano-hq {input} \
            -o {params.outdir} \
            -t {threads} \
            --min-overlap 1000 \
            --meta 2> {log}
        mv {params.outdir}/assembly.fasta {output.contigs}
        """


# ---- Assembly QC: QUAST ------------------------------------------------------

rule quast:
    """Run QUAST on all assemblies."""
    input:
        "results/assembly/{sample}_{asmid}/contigs.fa",
    output:
        directory("results/assembly/{sample}_{asmid}/quast"),
    conda:
        "../envs/magqc.yaml"
    log:
        "logs/assembly/{sample}_{asmid}_quast.log",
    shell:
        """
        quast {input} -o {output} --min-contig 1000 2> {log}
        """


rule quast_summary:
    """Collect all QUAST reports into a single summary."""
    input:
        expand(
            "results/assembly/{sample}_{asmid}/quast",
            sample=config["samples"],
            asmid=["illumina_megahit", "illumina_metaspades", "pacbio", "ont"],
        ),
    output:
        "results/assembly/quast_summary.tsv",
    shell:
        """
        echo -e "assembly\tcontigs\ttotal_length\tlargest_contig\tGC\tN50\tL50" > {output}
        for d in {input}; do
            name=$(echo "$d" | sed 's|results/assembly/||; s|/quast||')
            if [ -f "$d/report.tsv" ]; then
                contigs=$(grep "^# contigs (>= 0 bp)" "$d/report.tsv" | cut -f2)
                total=$(grep "^Total length (>= 0 bp)" "$d/report.tsv" | cut -f2)
                largest=$(grep "^Largest contig" "$d/report.tsv" | cut -f2)
                gc=$(grep "^GC (%)" "$d/report.tsv" | cut -f2)
                n50=$(grep "^N50" "$d/report.tsv" | cut -f2)
                l50=$(grep "^L50" "$d/report.tsv" | cut -f2)
                echo -e "$name\t$contigs\t$total\t$largest\t$gc\t$n50\t$l50" >> {output}
            fi
        done
        """
