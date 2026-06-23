# =============================================================================
# MAG Binning Module: MetaBAT2, SemiBin2, DAS Tool, CheckM2, GTDB-Tk, dRep
# =============================================================================

# Assembly IDs to bin (use MEGAHIT for Illumina as primary)
ASSEMBLY_IDS = {
    "illumina": "illumina_megahit",
    "pacbio": "pacbio",
    "ont": "ont",
}


def get_assembly(wc):
    asmid = ASSEMBLY_IDS[wc.platform]
    return f"results/assembly/{wc.sample}_{asmid}/contigs.fa"


def get_clean_reads_for_mapping(wc):
    if wc.platform == "illumina":
        return {
            "r1": f"results/hostremoval/{wc.sample}_illumina_1.fastq.gz",
            "r2": f"results/hostremoval/{wc.sample}_illumina_2.fastq.gz",
        }
    return {"reads": f"results/hostremoval/{wc.sample}_{wc.platform}.fastq.gz"}


# ---- Map reads back to assembly for depth ------------------------------------

rule map_reads_illumina:
    """Map Illumina reads to assembly for depth estimation."""
    input:
        contigs="results/assembly/{sample}_illumina_megahit/contigs.fa",
        r1="results/hostremoval/{sample}_illumina_1.fastq.gz",
        r2="results/hostremoval/{sample}_illumina_2.fastq.gz",
    output:
        bam="results/binning/{sample}_illumina/mapped.sorted.bam",
        bai="results/binning/{sample}_illumina/mapped.sorted.bam.bai",
    threads: config["threads"]["bowtie2"]
    conda:
        "../envs/binning.yaml"
    log:
        "logs/binning/{sample}_illumina_mapping.log",
    shell:
        """
        mkdir -p results/binning/{wildcards.sample}_illumina
        bowtie2-build {input.contigs} results/binning/{wildcards.sample}_illumina/contigs_idx \
            --threads {threads} 2> {log}
        bowtie2 -x results/binning/{wildcards.sample}_illumina/contigs_idx \
            -1 {input.r1} -2 {input.r2} \
            --threads {threads} --very-sensitive-local 2>> {log} | \
        samtools sort -@ {threads} -o {output.bam}
        samtools index -@ {threads} {output.bam}
        """


rule map_reads_longread:
    """Map long reads to assembly for depth estimation."""
    input:
        contigs=lambda wc: get_assembly(wc),
        reads="results/hostremoval/{sample}_{platform}.fastq.gz",
    output:
        bam="results/binning/{sample}_{platform}/mapped.sorted.bam",
        bai="results/binning/{sample}_{platform}/mapped.sorted.bam.bai",
    params:
        preset=lambda wc: "map-hifi" if wc.platform == "pacbio" else "map-ont",
    threads: config["threads"]["minimap2"]
    wildcard_constraints:
        platform="pacbio|ont",
    conda:
        "../envs/binning.yaml"
    log:
        "logs/binning/{sample}_{platform}_mapping.log",
    shell:
        """
        mkdir -p results/binning/{wildcards.sample}_{wildcards.platform}
        minimap2 -ax {params.preset} -t {threads} {input.contigs} {input.reads} 2> {log} | \
        samtools sort -@ {threads} -o {output.bam}
        samtools index -@ {threads} {output.bam}
        """


# ---- MetaBAT2 ----------------------------------------------------------------

rule metabat2_depth:
    """Calculate contig depth for MetaBAT2."""
    input:
        bam="results/binning/{sample}_{platform}/mapped.sorted.bam",
    output:
        "results/binning/{sample}_{platform}/depth.txt",
    conda:
        "../envs/binning.yaml"
    log:
        "logs/binning/{sample}_{platform}_depth.log",
    shell:
        """
        jgi_summarize_bam_contig_depths --outputDepth {output} {input.bam} 2> {log}
        """


rule metabat2:
    """Bin contigs with MetaBAT2."""
    input:
        contigs=lambda wc: get_assembly(wc),
        depth="results/binning/{sample}_{platform}/depth.txt",
    output:
        directory("results/binning/{sample}_{platform}/metabat2"),
    params:
        min_contig=config["binning"]["metabat2"]["min_contig_len"],
    threads: config["threads"]["metabat2"]
    conda:
        "../envs/binning.yaml"
    log:
        "logs/binning/{sample}_{platform}_metabat2.log",
    shell:
        """
        mkdir -p {output}
        metabat2 -i {input.contigs} \
            -a {input.depth} \
            -o {output}/bin \
            -m {params.min_contig} \
            -t {threads} 2> {log}
        # Ensure at least one file exists for downstream
        touch {output}/.done
        """


# ---- SemiBin2 ----------------------------------------------------------------

rule semibin2:
    """Bin contigs with SemiBin2."""
    input:
        contigs=lambda wc: get_assembly(wc),
        bam="results/binning/{sample}_{platform}/mapped.sorted.bam",
    output:
        directory("results/binning/{sample}_{platform}/semibin2"),
    params:
        env=config["binning"]["semibin2"]["environment"],
    threads: config["threads"]["semibin2"]
    conda:
        "../envs/binning.yaml"
    log:
        "logs/binning/{sample}_{platform}_semibin2.log",
    shell:
        """
        SemiBin2 single_easy_bin \
            -i {input.contigs} \
            -b {input.bam} \
            -o {output} \
            --environment {params.env} \
            -t {threads} 2> {log}
        """


# ---- DAS Tool (merge binners) -----------------------------------------------

rule dastool:
    """Merge MetaBAT2 and SemiBin2 bins with DAS Tool."""
    input:
        contigs=lambda wc: get_assembly(wc),
        metabat2="results/binning/{sample}_{platform}/metabat2",
        semibin2="results/binning/{sample}_{platform}/semibin2",
    output:
        directory("results/binning/{sample}_{platform}/dastool"),
    params:
        score=config["binning"]["dastool"]["score_threshold"],
    threads: config["threads"]["metabat2"]
    conda:
        "../envs/binning.yaml"
    log:
        "logs/binning/{sample}_{platform}_dastool.log",
    shell:
        """
        mkdir -p {output}

        # Convert bins to scaffold-to-bin format
        Fasta_to_Contig2Bin.sh -i {input.metabat2} -e fa > {output}/metabat2.tsv 2> {log}
        Fasta_to_Contig2Bin.sh -i {input.semibin2}/output_bins -e fa > {output}/semibin2.tsv 2>> {log}

        DAS_Tool -i {output}/metabat2.tsv,{output}/semibin2.tsv \
            -l MetaBAT2,SemiBin2 \
            -c {input.contigs} \
            -o {output}/dastool \
            --score_threshold {params.score} \
            -t {threads} \
            --write_bins 2>> {log}
        """


# ---- CheckM2 -----------------------------------------------------------------

rule download_checkm2_db:
    """Download CheckM2 DIAMOND database."""
    output:
        "db/checkm2/uniref100.KO.1.dmnd",
    conda:
        "../envs/magqc.yaml"
    log:
        "logs/binning/download_checkm2.log",
    shell:
        """
        checkm2 database --download --path db/checkm2 2> {log}
        """


rule checkm2:
    """Assess MAG quality with CheckM2."""
    input:
        bins="results/binning/{sample}_{platform}/dastool",
        db="db/checkm2/uniref100.KO.1.dmnd",
    output:
        "results/binning/{sample}_{platform}/checkm2/quality_report.tsv",
    threads: config["threads"]["checkm2"]
    conda:
        "../envs/magqc.yaml"
    log:
        "logs/binning/{sample}_{platform}_checkm2.log",
    shell:
        """
        checkm2 predict \
            --input {input.bins}/dastool_DASTool_bins/ \
            --output-directory results/binning/{wildcards.sample}_{wildcards.platform}/checkm2 \
            --database_path {input.db} \
            -x fa \
            --threads {threads} \
            --force 2> {log}
        """


# ---- GTDB-Tk -----------------------------------------------------------------

rule download_gtdbtk_db:
    """Download GTDB-Tk database."""
    output:
        directory(config["databases"]["gtdbtk"]),
    conda:
        "../envs/magqc.yaml"
    log:
        "logs/binning/download_gtdbtk.log",
    shell:
        """
        mkdir -p {output}
        wget -q -O {output}/gtdbtk_data.tar.gz \
            "https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz" 2> {log}
        tar xzf {output}/gtdbtk_data.tar.gz -C {output} --strip-components=1
        rm {output}/gtdbtk_data.tar.gz
        """


rule gtdbtk:
    """Classify MAGs with GTDB-Tk."""
    input:
        bins="results/binning/{sample}_{platform}/dastool",
        db=config["databases"]["gtdbtk"],
    output:
        directory("results/binning/{sample}_{platform}/gtdbtk"),
    threads: config["threads"]["gtdbtk"]
    conda:
        "../envs/magqc.yaml"
    log:
        "logs/binning/{sample}_{platform}_gtdbtk.log",
    shell:
        """
        export GTDBTK_DATA_PATH={input.db}
        gtdbtk classify_wf \
            --genome_dir {input.bins}/dastool_DASTool_bins/ \
            --out_dir {output} \
            --extension fa \
            --skip_ani_screen \
            --cpus {threads} 2> {log}
        """


# ---- dRep (cross-platform MAG comparison) ------------------------------------

rule collect_mags:
    """Collect all high-quality MAGs for dRep comparison."""
    input:
        checkm=expand(
            "results/binning/{sample}_{platform}/checkm2/quality_report.tsv",
            sample=config["samples"],
            platform=["illumina", "pacbio", "ont"],
        ),
        bins=expand(
            "results/binning/{sample}_{platform}/dastool",
            sample=config["samples"],
            platform=["illumina", "pacbio", "ont"],
        ),
    output:
        mag_dir=directory("results/binning/all_mags"),
        genome_info="results/binning/all_mags/genome_info.csv",
    params:
        comp=config["binning"]["drep"]["completeness"],
        cont=config["binning"]["drep"]["contamination"],
    shell:
        """
        mkdir -p {output.mag_dir}
        echo "genome,completeness,contamination" > {output.genome_info}

        for checkm_file in {input.checkm}; do
            bin_dir=$(dirname $(dirname $checkm_file))/dastool/dastool_DASTool_bins
            sample_platform=$(echo $checkm_file | sed 's|results/binning/||; s|/checkm2/quality_report.tsv||')

            if [ -d "$bin_dir" ]; then
                tail -n +2 "$checkm_file" | while IFS=$'\t' read -r name comp cont rest; do
                    if (( $(echo "$comp >= {params.comp}" | bc -l) )) && \
                       (( $(echo "$cont <= {params.cont}" | bc -l) )); then
                        cp "$bin_dir/$name.fa" "{output.mag_dir}/${{sample_platform}}_$name.fa"
                        echo "${{sample_platform}}_$name.fa,$comp,$cont" >> {output.genome_info}
                    fi
                done
            fi
        done
        """


rule drep:
    """Dereplicate MAGs across all platforms with dRep."""
    input:
        mag_dir="results/binning/all_mags",
        genome_info="results/binning/all_mags/genome_info.csv",
    output:
        directory("results/binning/drep"),
    params:
        comp=config["binning"]["drep"]["completeness"],
        cont=config["binning"]["drep"]["contamination"],
        ani=config["binning"]["drep"]["ani"],
    threads: config["threads"]["checkm2"]
    conda:
        "../envs/magqc.yaml"
    log:
        "logs/binning/drep.log",
    shell:
        """
        dRep dereplicate {output} \
            -g {input.mag_dir}/*.fa \
            --genomeInfo {input.genome_info} \
            -comp {params.comp} \
            -con {params.cont} \
            -sa {params.ani} \
            -p {threads} \
            --skip_plots 2> {log}
        """
