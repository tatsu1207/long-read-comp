# =============================================================================
# Host Removal Module: Remove host-derived reads
# =============================================================================


def get_host_genome(sample):
    host = config["samples"][sample]["host"]
    return f"db/host_genomes/{host}.fna"


# ---- Host genome preparation ------------------------------------------------

rule download_host_genome:
    """Download host reference genome from NCBI."""
    output:
        "db/host_genomes/{host}.fna",
    params:
        url=lambda wc: config["host_genomes"][wc.host]["url"],
    log:
        "logs/hostremoval/download_{host}.log",
    shell:
        """
        wget -q -O - {params.url} 2> {log} | gunzip -c > {output}
        """


rule bowtie2_index:
    """Build bowtie2 index for host genome."""
    input:
        "db/host_genomes/{host}.fna",
    output:
        multiext("db/host_genomes/{host}", ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"),
    threads: config["threads"]["bowtie2"]
    conda:
        "../envs/hostremoval.yaml"
    log:
        "logs/hostremoval/bowtie2_index_{host}.log",
    shell:
        """
        bowtie2-build --threads {threads} {input} db/host_genomes/{wildcards.host} 2> {log}
        """


rule minimap2_index:
    """Build minimap2 index for host genome."""
    input:
        "db/host_genomes/{host}.fna",
    output:
        "db/host_genomes/{host}.mmi",
    threads: config["threads"]["minimap2"]
    conda:
        "../envs/hostremoval.yaml"
    log:
        "logs/hostremoval/minimap2_index_{host}.log",
    shell:
        """
        minimap2 -t {threads} -d {output} {input} 2> {log}
        """


# ---- Host removal per platform ----------------------------------------------

rule hostremoval_illumina:
    """Remove host reads from Illumina PE using bowtie2."""
    input:
        r1="results/qc/{sample}_illumina_1.fastq.gz",
        r2="results/qc/{sample}_illumina_2.fastq.gz",
        idx=lambda wc: multiext(
            f"db/host_genomes/{config['samples'][wc.sample]['host']}",
            ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2",
        ),
    output:
        r1="results/hostremoval/{sample}_illumina_1.fastq.gz",
        r2="results/hostremoval/{sample}_illumina_2.fastq.gz",
        stats="results/hostremoval/{sample}_illumina_host_stats.txt",
    params:
        idx=lambda wc: f"db/host_genomes/{config['samples'][wc.sample]['host']}",
    threads: config["threads"]["bowtie2"]
    conda:
        "../envs/hostremoval.yaml"
    log:
        "logs/hostremoval/{sample}_illumina.log",
    shell:
        """
        bowtie2 -x {params.idx} \
            -1 {input.r1} -2 {input.r2} \
            --very-sensitive \
            --threads {threads} \
            --un-conc-gz results/hostremoval/{wildcards.sample}_illumina_%.fastq.gz \
            -S /dev/null 2> {log}

        # Rename bowtie2's unconc output (uses % placeholder → _1, _2)
        mv results/hostremoval/{wildcards.sample}_illumina_1.fastq.gz \
           results/hostremoval/{wildcards.sample}_illumina_1.fastq.gz.tmp
        mv results/hostremoval/{wildcards.sample}_illumina_2.fastq.gz \
           results/hostremoval/{wildcards.sample}_illumina_2.fastq.gz.tmp
        mv results/hostremoval/{wildcards.sample}_illumina_1.fastq.gz.tmp {output.r1}
        mv results/hostremoval/{wildcards.sample}_illumina_2.fastq.gz.tmp {output.r2}

        # Parse mapping stats
        grep "overall alignment rate" {log} > {output.stats}
        """


rule hostremoval_pacbio:
    """Remove host reads from PacBio HiFi using minimap2."""
    input:
        reads="results/qc/{sample}_pacbio.fastq.gz",
        idx=lambda wc: f"db/host_genomes/{config['samples'][wc.sample]['host']}.mmi",
    output:
        reads="results/hostremoval/{sample}_pacbio.fastq.gz",
        stats="results/hostremoval/{sample}_pacbio_host_stats.txt",
    threads: config["threads"]["minimap2"]
    conda:
        "../envs/hostremoval.yaml"
    log:
        "logs/hostremoval/{sample}_pacbio.log",
    shell:
        """
        minimap2 -ax map-hifi -t {threads} {input.idx} {input.reads} 2> {log} | \
        samtools view -b -f 4 -@ {threads} | \
        samtools fastq -@ {threads} - | \
        gzip > {output.reads}

        # Stats
        samtools flagstat <(minimap2 -ax map-hifi -t {threads} {input.idx} {input.reads} 2>/dev/null | \
            samtools view -b -@ {threads}) > {output.stats} 2>> {log} || \
        echo "Stats from primary alignment in log" > {output.stats}
        """


rule hostremoval_ont:
    """Remove host reads from ONT using minimap2."""
    input:
        reads="results/qc/{sample}_ont.fastq.gz",
        idx=lambda wc: f"db/host_genomes/{config['samples'][wc.sample]['host']}.mmi",
    output:
        reads="results/hostremoval/{sample}_ont.fastq.gz",
        stats="results/hostremoval/{sample}_ont_host_stats.txt",
    threads: config["threads"]["minimap2"]
    conda:
        "../envs/hostremoval.yaml"
    log:
        "logs/hostremoval/{sample}_ont.log",
    shell:
        """
        minimap2 -ax map-ont -t {threads} {input.idx} {input.reads} 2> {log} | \
        samtools view -b -f 4 -@ {threads} | \
        samtools fastq -@ {threads} - | \
        gzip > {output.reads}

        # Stats
        samtools flagstat <(minimap2 -ax map-ont -t {threads} {input.idx} {input.reads} 2>/dev/null | \
            samtools view -b -@ {threads}) > {output.stats} 2>> {log} || \
        echo "Stats from primary alignment in log" > {output.stats}
        """
