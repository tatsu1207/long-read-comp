#!/bin/bash
# Validation analysis: download public paired Illumina+ONT gut metagenomes
# and compare plasmid recovery across platforms.
#
# Human: Sheridan et al. 2024 (PRJEB47625) - 3 samples
# Cattle: Stewart et al. 2019 (PRJEB21624) - 2 samples
#
# Pipeline: download -> subsample (normalize depth) -> assemble -> geNomad -> compare

set -euo pipefail
THREADS=64
BASEDIR="/path/to/project/results/validation"
GENOMAD_DB="/path/to/databases/genomad_db"
FLYE="/path/to/project/.snakemake/conda/e9f6a87f602cda2ab87b67c44c70c42f_/bin/flye"
MINIMAP2_DIR="/path/to/project/.snakemake/conda/fc518582bcb573526a8412e4af7737d7_/bin"
export PATH="${MINIMAP2_DIR}:${PATH}"

# Target depths for normalization (matching our study)
TARGET_ILLUMINA_GB=8  # ~8 Gb like our samples
TARGET_ONT_GB=8       # ~8 Gb (moderate, between our human and cattle/pig)

#####################################################################
# STEP 1: Download
#####################################################################
echo "$(date) === Step 1: Downloading datasets ==="

cd ${BASEDIR}/downloads

# Human samples (Sheridan et al. 2024)
for acc in ERR6797444 ERR6797445 ERR6797446 ERR12203906 ERR12203907 ERR12203908; do
    if [ ! -f ${acc}*.fastq.gz ] && [ ! -f ${acc}.fastq.gz ] && [ ! -f ${acc}_1.fastq.gz ]; then
        echo "$(date) Downloading ${acc}..."
        fasterq-dump --threads ${THREADS} --split-3 ${acc} -O . 2>&1 | tail -1
        # Compress
        pigz -p ${THREADS} ${acc}*.fastq 2>/dev/null || gzip ${acc}*.fastq 2>/dev/null || true
    else
        echo "${acc} already downloaded, skipping"
    fi
done

# Cattle samples (Stewart et al. 2019)
# Sample 1: ERR2027899 (Illumina) + ERR4334939,ERR4334940,ERR4334941 (ONT MinION)
# Sample 2: ERR2282092 (Illumina) + ERR7997010 (ONT PromethION)
for acc in ERR2027899 ERR4334939 ERR4334940 ERR4334941 ERR2282092 ERR7997010; do
    if [ ! -f ${acc}*.fastq.gz ] && [ ! -f ${acc}.fastq.gz ] && [ ! -f ${acc}_1.fastq.gz ]; then
        echo "$(date) Downloading ${acc}..."
        fasterq-dump --threads ${THREADS} --split-3 ${acc} -O . 2>&1 | tail -1
        pigz -p ${THREADS} ${acc}*.fastq 2>/dev/null || gzip ${acc}*.fastq 2>/dev/null || true
    else
        echo "${acc} already downloaded, skipping"
    fi
done

# Merge cattle ONT MinION runs for sample 1
if [ ! -f cattle1_ont_merged.fastq.gz ]; then
    echo "$(date) Merging cattle sample 1 ONT runs..."
    cat ERR4334939.fastq.gz ERR4334940.fastq.gz ERR4334941.fastq.gz > cattle1_ont_merged.fastq.gz
fi

#####################################################################
# STEP 2: Subsample to normalize depth
#####################################################################
echo "$(date) === Step 2: Subsampling to normalize depth ==="

cd ${BASEDIR}

# Function to get total bases in a fastq.gz
get_bases() {
    seqtk size "$1" 2>/dev/null | awk '{print $2}'
}

# Function to subsample to target Gb
subsample_to_target() {
    local input=$1
    local output=$2
    local target_gb=$3
    local target_bases=$((target_gb * 1000000000))

    if [ -f "$output" ]; then
        echo "  $output exists, skipping"
        return
    fi

    local total_bases=$(get_bases "$input")
    if [ -z "$total_bases" ] || [ "$total_bases" -eq 0 ]; then
        echo "  WARNING: cannot determine size of $input, copying as-is"
        cp "$input" "$output"
        return
    fi

    local fraction=$(python3 -c "print(min(1.0, ${target_bases}/${total_bases}))")
    if python3 -c "exit(0 if ${fraction} >= 1.0 else 1)"; then
        echo "  $input already <= ${target_gb} Gb ($(python3 -c "print(f'{${total_bases}/1e9:.1f}')") Gb), copying"
        cp "$input" "$output"
    else
        echo "  Subsampling $input ($(python3 -c "print(f'{${total_bases}/1e9:.1f}')") Gb) to ${target_gb} Gb (fraction=${fraction})..."
        seqtk sample -s42 "$input" "$fraction" | gzip > "$output"
    fi
}

# For paired-end Illumina, subsample both reads with same seed
subsample_pe_to_target() {
    local input1=$1
    local input2=$2
    local output1=$3
    local output2=$4
    local target_gb=$5
    local target_bases=$((target_gb * 1000000000))

    if [ -f "$output1" ] && [ -f "$output2" ]; then
        echo "  PE outputs exist, skipping"
        return
    fi

    local total_bases1=$(get_bases "$input1")
    local total_bases2=$(get_bases "$input2")
    local total_bases=$((total_bases1 + total_bases2))

    local fraction=$(python3 -c "print(min(1.0, ${target_bases}/${total_bases}))")
    if python3 -c "exit(0 if ${fraction} >= 1.0 else 1)"; then
        echo "  PE data already <= ${target_gb} Gb, copying"
        cp "$input1" "$output1"
        cp "$input2" "$output2"
    else
        echo "  Subsampling PE ($(python3 -c "print(f'{${total_bases}/1e9:.1f}')") Gb) to ${target_gb} Gb (fraction=${fraction})..."
        seqtk sample -s42 "$input1" "$fraction" | gzip > "$output1"
        seqtk sample -s42 "$input2" "$fraction" | gzip > "$output2"
    fi
}

DL=${BASEDIR}/downloads

# Human samples
echo "Human PF-1 Illumina..."
subsample_pe_to_target ${DL}/ERR6797444_1.fastq.gz ${DL}/ERR6797444_2.fastq.gz \
    ${BASEDIR}/human/H1_illumina_1.fastq.gz ${BASEDIR}/human/H1_illumina_2.fastq.gz ${TARGET_ILLUMINA_GB}
echo "Human PF-1 ONT..."
subsample_to_target ${DL}/ERR12203906.fastq.gz ${BASEDIR}/human/H1_ont.fastq.gz ${TARGET_ONT_GB}

echo "Human PF-2 Illumina..."
subsample_pe_to_target ${DL}/ERR6797445_1.fastq.gz ${DL}/ERR6797445_2.fastq.gz \
    ${BASEDIR}/human/H2_illumina_1.fastq.gz ${BASEDIR}/human/H2_illumina_2.fastq.gz ${TARGET_ILLUMINA_GB}
echo "Human PF-2 ONT..."
subsample_to_target ${DL}/ERR12203907.fastq.gz ${BASEDIR}/human/H2_ont.fastq.gz ${TARGET_ONT_GB}

echo "Human PF-3 Illumina..."
subsample_pe_to_target ${DL}/ERR6797446_1.fastq.gz ${DL}/ERR6797446_2.fastq.gz \
    ${BASEDIR}/human/H3_illumina_1.fastq.gz ${BASEDIR}/human/H3_illumina_2.fastq.gz ${TARGET_ILLUMINA_GB}
echo "Human PF-3 ONT..."
subsample_to_target ${DL}/ERR12203908.fastq.gz ${BASEDIR}/human/H3_ont.fastq.gz ${TARGET_ONT_GB}

# Cattle samples
echo "Cattle sample 1 Illumina..."
subsample_pe_to_target ${DL}/ERR2027899_1.fastq.gz ${DL}/ERR2027899_2.fastq.gz \
    ${BASEDIR}/cattle/C1_illumina_1.fastq.gz ${BASEDIR}/cattle/C1_illumina_2.fastq.gz ${TARGET_ILLUMINA_GB}
echo "Cattle sample 1 ONT..."
subsample_to_target ${DL}/cattle1_ont_merged.fastq.gz ${BASEDIR}/cattle/C1_ont.fastq.gz ${TARGET_ONT_GB}

echo "Cattle sample 2 Illumina..."
subsample_pe_to_target ${DL}/ERR2282092_1.fastq.gz ${DL}/ERR2282092_2.fastq.gz \
    ${BASEDIR}/cattle/C2_illumina_1.fastq.gz ${BASEDIR}/cattle/C2_illumina_2.fastq.gz ${TARGET_ILLUMINA_GB}
echo "Cattle sample 2 ONT..."
subsample_to_target ${DL}/ERR7997010.fastq.gz ${BASEDIR}/cattle/C2_ont.fastq.gz ${TARGET_ONT_GB}

#####################################################################
# STEP 3: Assembly
#####################################################################
echo "$(date) === Step 3: Assembly ==="

# MEGAHIT for Illumina
for sample in H1 H2 H3; do
    outdir="${BASEDIR}/human/assemblies/${sample}_illumina"
    if [ ! -f ${outdir}/contigs.fa ]; then
        echo "$(date) Assembling ${sample} Illumina with MEGAHIT..."
        megahit -1 ${BASEDIR}/human/${sample}_illumina_1.fastq.gz \
                -2 ${BASEDIR}/human/${sample}_illumina_2.fastq.gz \
                -o ${outdir} -t ${THREADS} --min-contig-len 1000 2> ${outdir}.log
        mv ${outdir}/final.contigs.fa ${outdir}/contigs.fa
    else echo "${sample}_illumina assembly exists, skipping"; fi
done

for sample in C1 C2; do
    outdir="${BASEDIR}/cattle/assemblies/${sample}_illumina"
    if [ ! -f ${outdir}/contigs.fa ]; then
        echo "$(date) Assembling ${sample} Illumina with MEGAHIT..."
        megahit -1 ${BASEDIR}/cattle/${sample}_illumina_1.fastq.gz \
                -2 ${BASEDIR}/cattle/${sample}_illumina_2.fastq.gz \
                -o ${outdir} -t ${THREADS} --min-contig-len 1000 2> ${outdir}.log
        mv ${outdir}/final.contigs.fa ${outdir}/contigs.fa
    else echo "${sample}_illumina assembly exists, skipping"; fi
done

# metaFlye for ONT
for sample in H1 H2 H3; do
    outdir="${BASEDIR}/human/assemblies/${sample}_ont"
    if [ ! -f ${outdir}/contigs.fa ]; then
        echo "$(date) Assembling ${sample} ONT with metaFlye..."
        mkdir -p ${outdir}
        ${FLYE} --nano-raw ${BASEDIR}/human/${sample}_ont.fastq.gz \
            --out-dir ${outdir} --meta --threads ${THREADS} \
            2> ${outdir}/flye.log
        cp ${outdir}/assembly.fasta ${outdir}/contigs.fa
    else echo "${sample}_ont assembly exists, skipping"; fi
done

for sample in C1 C2; do
    outdir="${BASEDIR}/cattle/assemblies/${sample}_ont"
    if [ ! -f ${outdir}/contigs.fa ]; then
        echo "$(date) Assembling ${sample} ONT with metaFlye..."
        mkdir -p ${outdir}
        ${FLYE} --nano-raw ${BASEDIR}/cattle/${sample}_ont.fastq.gz \
            --out-dir ${outdir} --meta --threads ${THREADS} \
            2> ${outdir}/flye.log
        cp ${outdir}/assembly.fasta ${outdir}/contigs.fa
    else echo "${sample}_ont assembly exists, skipping"; fi
done

#####################################################################
# STEP 4: geNomad
#####################################################################
echo "$(date) === Step 4: geNomad ==="

for host in human cattle; do
    for asmdir in ${BASEDIR}/${host}/assemblies/*/; do
        sample=$(basename ${asmdir})
        if [ ! -f ${asmdir}/genomad/contigs_summary/contigs_plasmid_summary.tsv ]; then
            if [ -f ${asmdir}/contigs.fa ]; then
                echo "$(date) Running geNomad on ${host}/${sample}..."
                genomad end-to-end \
                    ${asmdir}/contigs.fa \
                    ${asmdir}/genomad \
                    ${GENOMAD_DB} \
                    --threads 32 \
                    2> ${asmdir}/genomad.log
            fi
        else echo "geNomad for ${host}/${sample} exists, skipping"; fi
    done
done

#####################################################################
# STEP 5: Summary
#####################################################################
echo "$(date) === Step 5: Summary ==="

python3 -c "
import pandas as pd
import os

basedir = '${BASEDIR}'

print('=' * 80)
print('VALIDATION ANALYSIS: Plasmid recovery across platforms (public datasets)')
print('=' * 80)
print()

results = []
for host in ['human', 'cattle']:
    asmbase = f'{basedir}/{host}/assemblies'
    if not os.path.exists(asmbase):
        continue
    for sample_dir in sorted(os.listdir(asmbase)):
        pfile = f'{asmbase}/{sample_dir}/genomad/contigs_summary/contigs_plasmid_summary.tsv'
        parts = sample_dir.rsplit('_', 1)
        sample_id = parts[0]
        platform = parts[1] if len(parts) > 1 else 'unknown'

        if os.path.exists(pfile):
            df = pd.read_csv(pfile, sep='\t')
            n_plasmids = len(df)
            total_mb = df['length'].sum() / 1e6
            median_len = df['length'].median()
        else:
            n_plasmids = 0
            total_mb = 0
            median_len = 0

        results.append({
            'Host': host.capitalize(),
            'Sample': sample_id,
            'Platform': platform.upper(),
            'Plasmid_contigs': n_plasmids,
            'Total_Mb': total_mb,
            'Median_length': median_len
        })

df_res = pd.DataFrame(results)
if len(df_res) > 0:
    # Print per-sample comparison
    for host in ['Human', 'Cattle']:
        print(f'--- {host} ---')
        sub = df_res[df_res['Host'] == host]
        for sample in sorted(sub['Sample'].unique()):
            ss = sub[sub['Sample'] == sample]
            print(f'  {sample}:')
            for _, row in ss.iterrows():
                print(f'    {row[\"Platform\"]:<12} {row[\"Plasmid_contigs\"]:>6} contigs  {row[\"Total_Mb\"]:>8.1f} Mb  median {row[\"Median_length\"]:>8.0f} bp')
        print()

    # Summary: ONT/Illumina ratio
    print('--- Platform ratio (ONT / Illumina) ---')
    for host in ['Human', 'Cattle']:
        sub = df_res[df_res['Host'] == host]
        for sample in sorted(sub['Sample'].unique()):
            ill = sub[(sub['Sample'] == sample) & (sub['Platform'] == 'ILLUMINA')]
            ont = sub[(sub['Sample'] == sample) & (sub['Platform'] == 'ONT')]
            if len(ill) > 0 and len(ont) > 0:
                ill_mb = ill.iloc[0]['Total_Mb']
                ont_mb = ont.iloc[0]['Total_Mb']
                ratio = ont_mb / ill_mb if ill_mb > 0 else float('inf')
                print(f'  {host} {sample}: ONT={ont_mb:.1f} Mb / Illumina={ill_mb:.1f} Mb = {ratio:.1f}x')
    print()

    # Compare with our study
    print('--- Comparison with our study ---')
    print('  Our data:')
    print('    Cattle:  ONT=15.6 Mb / Illumina=2.9 Mb = 5.4x')
    print('    Pig:     ONT=17.9 Mb / Illumina=3.2 Mb = 5.6x')
    print('    Human:   ONT=12.8 Mb / Illumina=12.5 Mb = 1.0x')
else:
    print('No results found.')
"

echo "$(date) === Done ==="

# Email notification
