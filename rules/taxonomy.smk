# =============================================================================
# Taxonomy Module: Kraken2+Bracken and MetaPhlAn4
# =============================================================================

PLATFORMS = ["illumina", "pacbio", "ont"]


def get_clean_reads(wc):
    """Return host-removed reads for a given sample and platform."""
    if wc.platform == "illumina":
        return {
            "r1": f"results/hostremoval/{wc.sample}_illumina_1.fastq.gz",
            "r2": f"results/hostremoval/{wc.sample}_illumina_2.fastq.gz",
        }
    else:
        return {"reads": f"results/hostremoval/{wc.sample}_{wc.platform}.fastq.gz"}


# ---- Database download -------------------------------------------------------

rule download_kraken2_db:
    """Download pre-built Kraken2 standard database."""
    output:
        directory(config["databases"]["kraken2"]),
    log:
        "logs/taxonomy/download_kraken2.log",
    shell:
        """
        mkdir -p {output}
        wget -q -O {output}/k2_standard.tar.gz \
            "https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20240904.tar.gz" 2> {log}
        tar xzf {output}/k2_standard.tar.gz -C {output} 2>> {log}
        rm -f {output}/k2_standard.tar.gz
        """


rule download_metaphlan_db:
    """Download MetaPhlAn4 database."""
    output:
        directory(config["databases"]["metaphlan"]),
    conda:
        "../envs/metaphlan.yaml"
    log:
        "logs/taxonomy/download_metaphlan.log",
    shell:
        """
        metaphlan --install --bowtie2db {output} 2> {log}
        """


# ---- Kraken2 + Bracken -------------------------------------------------------

rule kraken2_illumina:
    """Run Kraken2 on Illumina paired-end reads."""
    input:
        r1="results/hostremoval/{sample}_illumina_1.fastq.gz",
        r2="results/hostremoval/{sample}_illumina_2.fastq.gz",
        db=config["databases"]["kraken2"],
    output:
        report="results/taxonomy/kraken2/{sample}_illumina.kreport",
        output="results/taxonomy/kraken2/{sample}_illumina.kraken2",
    params:
        confidence=config["taxonomy"]["kraken2"]["confidence"],
        min_hit=config["taxonomy"]["kraken2"]["min_hit_groups"],
    threads: config["threads"]["kraken2"]
    conda:
        "../envs/kraken2.yaml"
    log:
        "logs/taxonomy/{sample}_illumina_kraken2.log",
    shell:
        """
        kraken2 --db {input.db} \
            --paired {input.r1} {input.r2} \
            --threads {threads} \
            --confidence {params.confidence} \
            --minimum-hit-groups {params.min_hit} \
            --report {output.report} \
            --output {output.output} \
            --gzip-compressed 2> {log}
        """


rule kraken2_longread:
    """Run Kraken2 on long reads (PacBio or ONT)."""
    input:
        reads="results/hostremoval/{sample}_{platform}.fastq.gz",
        db=config["databases"]["kraken2"],
    output:
        report="results/taxonomy/kraken2/{sample}_{platform}.kreport",
        output="results/taxonomy/kraken2/{sample}_{platform}.kraken2",
    params:
        confidence=config["taxonomy"]["kraken2"]["confidence"],
        min_hit=config["taxonomy"]["kraken2"]["min_hit_groups"],
    threads: config["threads"]["kraken2"]
    wildcard_constraints:
        platform="pacbio|ont",
    conda:
        "../envs/kraken2.yaml"
    log:
        "logs/taxonomy/{sample}_{platform}_kraken2.log",
    shell:
        """
        kraken2 --db {input.db} \
            {input.reads} \
            --threads {threads} \
            --confidence {params.confidence} \
            --minimum-hit-groups {params.min_hit} \
            --report {output.report} \
            --output {output.output} \
            --gzip-compressed 2> {log}
        """


rule bracken:
    """Estimate species abundance from Kraken2 reports."""
    input:
        report="results/taxonomy/kraken2/{sample}_{platform}.kreport",
        db=config["databases"]["kraken2"],
    output:
        report="results/taxonomy/bracken/{sample}_{platform}.bracken",
        kreport="results/taxonomy/bracken/{sample}_{platform}.breport",
    params:
        readlen=config["taxonomy"]["bracken"]["read_length"],
        threshold=config["taxonomy"]["bracken"]["threshold"],
        level=config["taxonomy"]["bracken"]["level"],
    conda:
        "../envs/kraken2.yaml"
    log:
        "logs/taxonomy/{sample}_{platform}_bracken.log",
    shell:
        """
        bracken -d {input.db} \
            -i {input.report} \
            -o {output.report} \
            -w {output.kreport} \
            -r {params.readlen} \
            -l {params.level} \
            -t {params.threshold} 2> {log}
        """


# ---- MetaPhlAn4 -------------------------------------------------------------

rule metaphlan_illumina:
    """Run MetaPhlAn4 on Illumina paired-end reads."""
    input:
        r1="results/hostremoval/{sample}_illumina_1.fastq.gz",
        r2="results/hostremoval/{sample}_illumina_2.fastq.gz",
        db=config["databases"]["metaphlan"],
    output:
        profile="results/taxonomy/metaphlan/{sample}_illumina.txt",
        bowtie2="results/taxonomy/metaphlan/{sample}_illumina.bowtie2.bz2",
    threads: config["threads"]["metaphlan"]
    conda:
        "../envs/metaphlan.yaml"
    log:
        "logs/taxonomy/{sample}_illumina_metaphlan.log",
    shell:
        """
        metaphlan {input.r1},{input.r2} \
            --input_type fastq \
            --bowtie2db {input.db} \
            --bowtie2out {output.bowtie2} \
            --nproc {threads} \
            -o {output.profile} 2> {log}
        """


rule metaphlan_longread:
    """Run MetaPhlAn4 on long reads (PacBio or ONT)."""
    input:
        reads="results/hostremoval/{sample}_{platform}.fastq.gz",
        db=config["databases"]["metaphlan"],
    output:
        profile="results/taxonomy/metaphlan/{sample}_{platform}.txt",
        bowtie2="results/taxonomy/metaphlan/{sample}_{platform}.bowtie2.bz2",
    threads: config["threads"]["metaphlan"]
    wildcard_constraints:
        platform="pacbio|ont",
    conda:
        "../envs/metaphlan.yaml"
    log:
        "logs/taxonomy/{sample}_{platform}_metaphlan.log",
    shell:
        """
        metaphlan {input.reads} \
            --input_type fastq \
            --bowtie2db {input.db} \
            --bowtie2out {output.bowtie2} \
            --nproc {threads} \
            -o {output.profile} 2> {log}
        """


# ---- Merge tables ------------------------------------------------------------

rule merge_metaphlan:
    """Merge all MetaPhlAn profiles into a single table."""
    input:
        expand(
            "results/taxonomy/metaphlan/{sample}_{platform}.txt",
            sample=config["samples"],
            platform=PLATFORMS,
        ),
    output:
        "results/taxonomy/metaphlan/merged_abundance.tsv",
    conda:
        "../envs/metaphlan.yaml"
    log:
        "logs/taxonomy/merge_metaphlan.log",
    shell:
        """
        merge_metaphlan_tables.py {input} > {output} 2> {log}
        """


rule merge_bracken:
    """Merge all Bracken reports into a single table."""
    input:
        expand(
            "results/taxonomy/bracken/{sample}_{platform}.bracken",
            sample=config["samples"],
            platform=PLATFORMS,
        ),
    output:
        "results/taxonomy/bracken/merged_abundance.tsv",
    conda:
        "../envs/comparison.yaml"
    log:
        "logs/taxonomy/merge_bracken.log",
    shell:
        """
        python -c "
import pandas as pd
import sys

files = '{input}'.split()
dfs = []
for f in files:
    name = f.split('/')[-1].replace('.bracken', '')
    df = pd.read_csv(f, sep='\t')
    df = df[['name', 'taxonomy_id', 'taxonomy_lvl', 'new_est_reads', 'fraction_total_reads']]
    df = df.rename(columns={{'new_est_reads': name + '_reads', 'fraction_total_reads': name + '_frac'}})
    dfs.append(df)

merged = dfs[0]
for df in dfs[1:]:
    merged = merged.merge(df, on=['name', 'taxonomy_id', 'taxonomy_lvl'], how='outer')
merged.fillna(0).to_csv('{output}', sep='\t', index=False)
" 2> {log}
        """
