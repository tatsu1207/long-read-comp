# =============================================================================
# Comparison Module: Cross-platform and cross-pipeline comparison
# =============================================================================

PLATFORMS = ["illumina", "pacbio", "ont"]


rule compare_taxonomy:
    """Compare taxonomic profiles across platforms and tools."""
    input:
        bracken=expand(
            "results/taxonomy/bracken/{sample}_{platform}.bracken",
            sample=config["samples"], platform=PLATFORMS,
        ),
        metaphlan=expand(
            "results/taxonomy/metaphlan/{sample}_{platform}.txt",
            sample=config["samples"], platform=PLATFORMS,
        ),
        bracken_merged="results/taxonomy/bracken/merged_abundance.tsv",
        metaphlan_merged="results/taxonomy/metaphlan/merged_abundance.tsv",
    output:
        dir=directory("results/comparison/taxonomy"),
    params:
        formats=config["figures"]["format"],
        dpi=config["figures"]["dpi"],
        samples=list(config["samples"].keys()),
    conda:
        "../envs/comparison.yaml"
    log:
        "logs/comparison/taxonomy.log",
    script:
        "../scripts/compare_taxonomy.py"


rule compare_assembly:
    """Compare assembly statistics across platforms and assemblers."""
    input:
        quast_summary="results/assembly/quast_summary.tsv",
        quast_dirs=expand(
            "results/assembly/{sample}_{asmid}/quast",
            sample=config["samples"],
            asmid=["illumina_megahit", "illumina_metaspades", "pacbio", "ont"],
        ),
    output:
        dir=directory("results/comparison/assembly"),
    params:
        formats=config["figures"]["format"],
        dpi=config["figures"]["dpi"],
    conda:
        "../envs/comparison.yaml"
    log:
        "logs/comparison/assembly.log",
    script:
        "../scripts/compare_assembly.py"


rule compare_mags:
    """Compare MAG recovery across platforms."""
    input:
        checkm=expand(
            "results/binning/{sample}_{platform}/checkm2/quality_report.tsv",
            sample=config["samples"], platform=PLATFORMS,
        ),
        gtdbtk=expand(
            "results/binning/{sample}_{platform}/gtdbtk",
            sample=config["samples"], platform=PLATFORMS,
        ),
        drep="results/binning/drep",
    output:
        dir=directory("results/comparison/mags"),
    params:
        formats=config["figures"]["format"],
        dpi=config["figures"]["dpi"],
        samples=list(config["samples"].keys()),
    conda:
        "../envs/comparison.yaml"
    log:
        "logs/comparison/mags.log",
    script:
        "../scripts/compare_mags.py"


rule summary_report:
    """Generate final summary report with all comparisons."""
    input:
        taxonomy="results/comparison/taxonomy",
        assembly="results/comparison/assembly",
        mags="results/comparison/mags",
        amr_abricate="results/functional/amr/abricate_merged.tsv",
        amr_amrfinder="results/functional/amr/amrfinder_merged.tsv",
        humann_gf="results/functional/humann/merged_genefamilies_cpm.tsv",
        humann_pa="results/functional/humann/merged_pathabundance_relab.tsv",
    output:
        dir=directory("results/comparison/summary"),
    params:
        formats=config["figures"]["format"],
        dpi=config["figures"]["dpi"],
        samples=list(config["samples"].keys()),
    conda:
        "../envs/comparison.yaml"
    log:
        "logs/comparison/summary.log",
    script:
        "../scripts/summary_report.py"
