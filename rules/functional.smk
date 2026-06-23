# =============================================================================
# Functional Profiling Module: HUMAnN3 and AMR detection
# =============================================================================

PLATFORMS = ["illumina", "pacbio", "ont"]


# ---- Database download -------------------------------------------------------

rule download_humann_dbs:
    """Download HUMAnN3 databases (ChocoPhlAn + UniRef90)."""
    output:
        nuc=directory(config["databases"]["humann_nucleotide"]),
        prot=directory(config["databases"]["humann_protein"]),
    conda:
        "../envs/humann.yaml"
    log:
        "logs/functional/download_humann.log",
    shell:
        """
        humann_databases --download chocophlan full db/humann3/chocophlan --update-config yes 2> {log}
        humann_databases --download uniref uniref90_diamond db/humann3/uniref --update-config yes 2>> {log}
        """


rule download_amrfinder_db:
    """Download AMRFinderPlus database."""
    output:
        directory(config["databases"]["amrfinderplus"]),
    conda:
        "../envs/amr.yaml"
    log:
        "logs/functional/download_amrfinder.log",
    shell:
        """
        amrfinder_update -d {output} 2> {log}
        """


# ---- HUMAnN3 ----------------------------------------------------------------

rule humann_illumina:
    """Run HUMAnN3 on Illumina reads (uses MetaPhlAn internally)."""
    input:
        r1="results/hostremoval/{sample}_illumina_1.fastq.gz",
        r2="results/hostremoval/{sample}_illumina_2.fastq.gz",
        metaphlan_db=config["databases"]["metaphlan"],
        nuc_db=config["databases"]["humann_nucleotide"],
        prot_db=config["databases"]["humann_protein"],
    output:
        genefamilies="results/functional/humann/{sample}_illumina_genefamilies.tsv",
        pathabundance="results/functional/humann/{sample}_illumina_pathabundance.tsv",
        pathcoverage="results/functional/humann/{sample}_illumina_pathcoverage.tsv",
    params:
        outdir="results/functional/humann",
        concat="results/functional/humann/{sample}_illumina_concat.fastq.gz",
    threads: config["threads"]["humann"]
    conda:
        "../envs/humann.yaml"
    log:
        "logs/functional/{sample}_illumina_humann.log",
    shell:
        """
        # HUMAnN3 needs single interleaved/concatenated input
        cat {input.r1} {input.r2} > {params.concat}

        humann --input {params.concat} \
            --output {params.outdir} \
            --output-basename {wildcards.sample}_illumina \
            --nucleotide-database {input.nuc_db} \
            --protein-database {input.prot_db} \
            --metaphlan-options "--bowtie2db {input.metaphlan_db}" \
            --threads {threads} 2> {log}

        rm -f {params.concat}
        """


rule humann_longread:
    """Run HUMAnN3 on long reads."""
    input:
        reads="results/hostremoval/{sample}_{platform}.fastq.gz",
        metaphlan_db=config["databases"]["metaphlan"],
        nuc_db=config["databases"]["humann_nucleotide"],
        prot_db=config["databases"]["humann_protein"],
    output:
        genefamilies="results/functional/humann/{sample}_{platform}_genefamilies.tsv",
        pathabundance="results/functional/humann/{sample}_{platform}_pathabundance.tsv",
        pathcoverage="results/functional/humann/{sample}_{platform}_pathcoverage.tsv",
    params:
        outdir="results/functional/humann",
    threads: config["threads"]["humann"]
    wildcard_constraints:
        platform="pacbio|ont",
    conda:
        "../envs/humann.yaml"
    log:
        "logs/functional/{sample}_{platform}_humann.log",
    shell:
        """
        humann --input {input.reads} \
            --output {params.outdir} \
            --output-basename {wildcards.sample}_{wildcards.platform} \
            --nucleotide-database {input.nuc_db} \
            --protein-database {input.prot_db} \
            --metaphlan-options "--bowtie2db {input.metaphlan_db}" \
            --threads {threads} 2> {log}
        """


rule humann_normalize:
    """Normalize HUMAnN3 gene family and pathway abundance tables."""
    input:
        genefamilies="results/functional/humann/{sample}_{platform}_genefamilies.tsv",
        pathabundance="results/functional/humann/{sample}_{platform}_pathabundance.tsv",
    output:
        genefamilies_cpm="results/functional/humann/{sample}_{platform}_genefamilies_cpm.tsv",
        pathabundance_relab="results/functional/humann/{sample}_{platform}_pathabundance_relab.tsv",
    conda:
        "../envs/humann.yaml"
    log:
        "logs/functional/{sample}_{platform}_humann_norm.log",
    shell:
        """
        humann_renorm_table --input {input.genefamilies} \
            --output {output.genefamilies_cpm} --units cpm 2> {log}
        humann_renorm_table --input {input.pathabundance} \
            --output {output.pathabundance_relab} --units relab 2>> {log}
        """


rule humann_join_tables:
    """Join all HUMAnN3 outputs into merged tables."""
    input:
        gf=expand(
            "results/functional/humann/{sample}_{platform}_genefamilies_cpm.tsv",
            sample=config["samples"], platform=PLATFORMS,
        ),
        pa=expand(
            "results/functional/humann/{sample}_{platform}_pathabundance_relab.tsv",
            sample=config["samples"], platform=PLATFORMS,
        ),
    output:
        gf="results/functional/humann/merged_genefamilies_cpm.tsv",
        pa="results/functional/humann/merged_pathabundance_relab.tsv",
    conda:
        "../envs/humann.yaml"
    log:
        "logs/functional/humann_join.log",
    shell:
        """
        humann_join_tables -i results/functional/humann/ \
            --file_name genefamilies_cpm -o {output.gf} 2> {log}
        humann_join_tables -i results/functional/humann/ \
            --file_name pathabundance_relab -o {output.pa} 2>> {log}
        """


# ---- AMR detection -----------------------------------------------------------

# Map platform to assembly directory name
AMR_ASSEMBLY_MAP = {
    "illumina": "illumina_megahit",
    "pacbio": "pacbio",
    "ont": "ont",
}


rule abricate:
    """Detect AMR genes using ABRicate on assemblies."""
    input:
        lambda wc: f"results/assembly/{wc.sample}_{AMR_ASSEMBLY_MAP[wc.platform]}/contigs.fa",
    output:
        "results/functional/amr/abricate/{sample}_{platform}.tsv",
    conda:
        "../envs/amr.yaml"
    log:
        "logs/functional/{sample}_{platform}_abricate.log",
    shell:
        """
        abricate --db ncbi {input} > {output} 2> {log}
        """


rule amrfinderplus:
    """Detect AMR genes using AMRFinderPlus on assemblies."""
    input:
        contigs=lambda wc: f"results/assembly/{wc.sample}_{AMR_ASSEMBLY_MAP[wc.platform]}/contigs.fa",
        db=config["databases"]["amrfinderplus"],
    output:
        "results/functional/amr/amrfinder/{sample}_{platform}.tsv",
    threads: config["threads"]["fastp"]
    conda:
        "../envs/amr.yaml"
    log:
        "logs/functional/{sample}_{platform}_amrfinder.log",
    shell:
        """
        amrfinder -n {input.contigs} \
            -d {input.db}/latest \
            --threads {threads} \
            -o {output} 2> {log}
        """


rule merge_amr:
    """Merge all AMR results."""
    input:
        abricate=expand(
            "results/functional/amr/abricate/{sample}_{platform}.tsv",
            sample=config["samples"], platform=PLATFORMS,
        ),
        amrfinder=expand(
            "results/functional/amr/amrfinder/{sample}_{platform}.tsv",
            sample=config["samples"], platform=PLATFORMS,
        ),
    output:
        abricate="results/functional/amr/abricate_merged.tsv",
        amrfinder="results/functional/amr/amrfinder_merged.tsv",
    conda:
        "../envs/amr.yaml"
    log:
        "logs/functional/merge_amr.log",
    shell:
        """
        abricate --summary {input.abricate} > {output.abricate} 2> {log}
        head -1 {input.amrfinder[0]} > {output.amrfinder}
        for f in {input.amrfinder}; do
            tail -n +2 "$f" >> {output.amrfinder}
        done 2>> {log}
        """
