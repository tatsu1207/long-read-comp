# Long-read sequencing reveals putatively mobilizable resistance genes and MDR plasmids underestimated by short-read metagenomics

Custom analysis scripts for the multi-platform metagenomics comparison described in:

> Jeon D, Unno T. Long-read sequencing reveals putatively mobilizable resistance genes and multi-drug resistance plasmids underestimated by short-read metagenomics. *Journal of Microbiology* (submitted).

## Overview

This repository contains the Snakemake pipeline and analysis scripts used to compare Illumina, Oxford Nanopore (ONT), and PacBio HiFi sequencing platforms across cattle, pig, and human gut metagenomes using seven assembly strategies.

## Repository structure

```
Snakefile              # Main Snakemake workflow
config.yaml            # Pipeline configuration (samples, parameters, databases)
rules/                 # Snakemake rule modules
  qc.smk              #   Quality control (fastp, Chopper, NanoPlot)
  hostremoval.smk      #   Host read removal (Bowtie2, minimap2)
  taxonomy.smk         #   Taxonomic profiling (Kraken2/Bracken, MetaPhlAn)
  functional.smk       #   Functional profiling (HUMAnN3, AMRFinderPlus)
  assembly.smk         #   Assembly (MEGAHIT, metaSPAdes, metaFlye, hifiasm-meta)
  binning.smk          #   MAG binning (MetaBat2, SemiBin2, DAS Tool, CheckM2)
  comparison.smk       #   Cross-platform comparison and summary
envs/                  # Conda environment YAML files
scripts/               # Analysis and validation scripts
  compare_taxonomy.py  #   Taxonomic profile comparison
  compare_assembly.py  #   Assembly statistics comparison
  compare_mags.py      #   MAG recovery comparison
  summary_report.py    #   Final summary report generation
  downsample_analysis.sh  # Downsampling analysis
  run_genomad_only.sh     # geNomad contig classification
  run_human_validation*.sh # External validation with Chen et al. 2022
  validation_analysis.sh  # Validation summary
  semibin2_longread_test.sh # SemiBin2 vs MetaBat2 comparison
  gtdbtk_semibin2.sh      # GTDB-Tk on SemiBin2 bins
generate_figures.py    # Main figure generation
*_length_hist.py       # Read/contig length distribution plots
run_*.sh               # Standalone pipeline execution scripts
```

## Data availability

Raw sequencing reads are available at NCBI SRA under BioProject [PRJNA1445377](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1445377).

## Dependencies

The pipeline uses Snakemake with conda environments. Key tools include:

- **QC**: fastp, Chopper (NanoPack), NanoPlot, seqkit
- **Assembly**: MEGAHIT, metaSPAdes, metaFlye, hifiasm-meta, OPERA-MS
- **Taxonomy**: Kraken2, Bracken, MetaPhlAn 4
- **Mobilome/Resistome**: geNomad, AMRFinderPlus, Prokka
- **Binning**: MetaBat2, SemiBin2, DAS Tool, CheckM2, GTDB-Tk
- **Visualization**: Python (matplotlib, seaborn, scipy, pandas)

## Usage

1. Edit `config.yaml` to set sample paths and database locations.
2. Run the full pipeline:
   ```bash
   snakemake --use-conda -j 64
   ```
3. Standalone scripts (hybrid assembly, geNomad, validation) can be run independently — see individual script headers for usage.

## Citation

If you use this code, please cite the associated manuscript (reference to be updated upon publication).

## License

MIT
