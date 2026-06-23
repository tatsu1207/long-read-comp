# =============================================================================
# Shotgun Metagenomics Multi-Platform Comparison Pipeline
# Master Snakefile
# =============================================================================

configfile: "config.yaml"

SAMPLES = list(config["samples"].keys())
PLATFORMS = ["illumina", "pacbio", "ont"]
ILLUMINA_ASSEMBLERS = ["illumina_megahit", "illumina_metaspades"]
ALL_ASSEMBLY_IDS = ILLUMINA_ASSEMBLERS + ["pacbio", "ont"]


# Include rule modules
include: "rules/qc.smk"
include: "rules/hostremoval.smk"
include: "rules/taxonomy.smk"
include: "rules/functional.smk"
include: "rules/assembly.smk"
include: "rules/binning.smk"
include: "rules/comparison.smk"


# =============================================================================
# Target rules
# =============================================================================

rule all:
    """Run the complete pipeline."""
    input:
        # QC
        "results/qc/multiqc_report.html",
        # Taxonomy
        "results/taxonomy/bracken/merged_abundance.tsv",
        "results/taxonomy/metaphlan/merged_abundance.tsv",
        # Functional
        "results/functional/humann/merged_genefamilies_cpm.tsv",
        "results/functional/humann/merged_pathabundance_relab.tsv",
        "results/functional/amr/abricate_merged.tsv",
        "results/functional/amr/amrfinder_merged.tsv",
        # Assembly
        "results/assembly/quast_summary.tsv",
        # Binning / MAGs
        expand(
            "results/binning/{sample}_{platform}/checkm2/quality_report.tsv",
            sample=SAMPLES, platform=PLATFORMS,
        ),
        expand(
            "results/binning/{sample}_{platform}/gtdbtk",
            sample=SAMPLES, platform=PLATFORMS,
        ),
        "results/binning/drep",
        # Comparison
        "results/comparison/summary",


rule download_dbs:
    """Download all required databases."""
    input:
        config["databases"]["kraken2"],
        config["databases"]["metaphlan"],
        config["databases"]["humann_nucleotide"],
        config["databases"]["humann_protein"],
        config["databases"]["gtdbtk"],
        config["databases"]["amrfinderplus"],
        "db/checkm2/uniref100.KO.1.dmnd",
        expand("db/host_genomes/{host}.fna", host=["cow", "pig", "human"]),


rule qc_only:
    """Run only the QC module."""
    input:
        "results/qc/multiqc_report.html",


rule taxonomy_only:
    """Run only QC + host removal + taxonomy."""
    input:
        "results/taxonomy/bracken/merged_abundance.tsv",
        "results/taxonomy/metaphlan/merged_abundance.tsv",


rule assembly_only:
    """Run only QC + host removal + assembly + QUAST."""
    input:
        "results/assembly/quast_summary.tsv",


rule functional_only:
    """Run only QC + host removal + functional profiling."""
    input:
        "results/functional/humann/merged_genefamilies_cpm.tsv",
        "results/functional/amr/abricate_merged.tsv",


rule binning_only:
    """Run only QC + host removal + assembly + binning."""
    input:
        expand(
            "results/binning/{sample}_{platform}/checkm2/quality_report.tsv",
            sample=SAMPLES, platform=PLATFORMS,
        ),
        "results/binning/drep",
