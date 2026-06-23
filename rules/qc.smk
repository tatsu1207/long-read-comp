# =============================================================================
# QC Module: Platform-specific quality control
# =============================================================================


rule fastp_illumina:
    """Trim adapters, filter quality, deduplicate Illumina PE reads."""
    input:
        r1=lambda wc: config["samples"][wc.sample]["illumina"]["r1"],
        r2=lambda wc: config["samples"][wc.sample]["illumina"]["r2"],
    output:
        r1="results/qc/{sample}_illumina_1.fastq.gz",
        r2="results/qc/{sample}_illumina_2.fastq.gz",
        html="results/qc/{sample}_illumina_fastp.html",
        json="results/qc/{sample}_illumina_fastp.json",
    params:
        qual=config["qc"]["fastp"]["qualified_quality_phred"],
        minlen=config["qc"]["fastp"]["length_required"],
        dedup="--dedup" if config["qc"]["fastp"]["dedup"] else "",
    threads: config["threads"]["fastp"]
    conda:
        "../envs/qc.yaml"
    log:
        "logs/qc/{sample}_illumina_fastp.log",
    shell:
        """
        fastp \
            -i {input.r1} -I {input.r2} \
            -o {output.r1} -O {output.r2} \
            --html {output.html} --json {output.json} \
            --qualified_quality_phred {params.qual} \
            --length_required {params.minlen} \
            {params.dedup} \
            --thread {threads} \
            2> {log}
        """


rule chopper_ont:
    """Quality and length filter ONT reads."""
    input:
        lambda wc: config["samples"][wc.sample]["ont"],
    output:
        "results/qc/{sample}_ont.fastq.gz",
    params:
        minq=config["qc"]["chopper"]["min_quality"],
        minlen=config["qc"]["chopper"]["min_length"],
    threads: config["threads"]["fastp"]
    conda:
        "../envs/qc.yaml"
    log:
        "logs/qc/{sample}_ont_chopper.log",
    shell:
        """
        gunzip -c {input} | \
        chopper -q {params.minq} -l {params.minlen} --threads {threads} 2> {log} | \
        gzip > {output}
        """


rule nanoplot_ont:
    """Generate QC report for ONT reads (pre-filter)."""
    input:
        lambda wc: config["samples"][wc.sample]["ont"],
    output:
        directory("results/qc/nanoplot/{sample}_ont"),
    threads: config["threads"]["fastp"]
    conda:
        "../envs/qc.yaml"
    log:
        "logs/qc/{sample}_ont_nanoplot.log",
    shell:
        """
        NanoPlot --fastq {input} -o {output} \
            --threads {threads} --no_supplementary 2> {log} || \
        (mkdir -p {output} && echo "NanoPlot failed, using seqkit stats fallback" > {output}/README.txt && \
         seqkit stats -a -T {input} > {output}/seqkit_stats.tsv 2>> {log})
        """


rule seqkit_stats_pacbio:
    """Compute read stats for PacBio HiFi reads (no filtering needed)."""
    input:
        lambda wc: config["samples"][wc.sample]["pacbio"],
    output:
        stats="results/qc/{sample}_pacbio_stats.tsv",
        reads="results/qc/{sample}_pacbio.fastq.gz",
    params:
        minlen=config["qc"]["pacbio"]["min_length"],
    conda:
        "../envs/qc.yaml"
    log:
        "logs/qc/{sample}_pacbio_seqkit.log",
    shell:
        """
        seqkit stats -a -T {input} > {output.stats} 2> {log}
        seqkit seq -m {params.minlen} {input} -o {output.reads} 2>> {log}
        """


rule multiqc:
    """Aggregate all QC reports."""
    input:
        expand("results/qc/{sample}_illumina_fastp.json", sample=config["samples"]),
        expand("results/qc/nanoplot/{sample}_ont", sample=config["samples"]),
        expand("results/qc/{sample}_pacbio_stats.tsv", sample=config["samples"]),
    output:
        "results/qc/multiqc_report.html",
    conda:
        "../envs/qc.yaml"
    log:
        "logs/qc/multiqc.log",
    shell:
        """
        multiqc results/qc/ -o results/qc/ --force 2> {log}
        """
