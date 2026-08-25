#!/bin/bash
#
# step2_assembly.sh
# Metagenomic assembly for water buffalo gut microbiome
#
# Modes:
#   single      - Single-sample assembly (MEGAHIT / IDBA-UD / metaSPAdes)
#   coassembly  - Co-assembly of multiple samples (MEGAHIT)
#   unmapped    - Re-assembly of reads unmapped to MAGs (MEGAHIT)
#
# Usage:
#   bash step2_assembly.sh single <SampleID>
#   bash step2_assembly.sh coassembly <sample_list.txt> <group_name>
#   bash step2_assembly.sh unmapped <sample_list.txt> <group_name>

set -euo pipefail

echo "Job Start at $(date)"

# --- tool paths ---
megahit=~/bin/megahit
idba_ud=~/bin/idba-1.1.3/bin/idba_ud
fq2fa=~/bin/idba-1.1.3/bin/fq2fa
metaspades=~/bin/SPAdes-3.15.4/bin/metaspades.py
bwa=~/bin/bwa
samtools=~/bin/samtools

# --- Parameters ---
threads=40
min_contig=500

# --- dirs ---
CleanData=$(realpath ./01_CleanData)

#===============================================================================
# Parse mode
#===============================================================================
mode=${1:?"Usage: bash $0 <single|coassembly|unmapped> ..."}

#===============================================================================
# Mode: single-sample assembly
#===============================================================================
if [ "${mode}" = "single" ]; then

sampleID=${2:?"Usage: bash $0 single <SampleID>"}
R1=${CleanData}/${sampleID}_final_R1.fastq.gz
R2=${CleanData}/${sampleID}_final_R2.fastq.gz

echo "Processing sample: ${sampleID}"
echo "  R1: ${R1}"
echo "  R2: ${R2}"

# ---  1.1 MEGAHIT --- 
echo "Running MEGAHIT ..."
mkdir -p ./02_Assembly_megahit/${sampleID}

${megahit} -1 ${R1} -2 ${R2} \
    -t ${threads} --k-min 24 --k-max 141 --k-step 10 \
    --min-contig-len ${min_contig} \
    -o 02_Assembly_megahit/${sampleID}
    
# --- 1.2 IDBA-UD --- 
echo "Running IDBA-UD ..."
mkdir -p ./02_Assembly_idba_ud/${sampleID}

# IDBA-UD needs a single merged FASTA input (uncompressed)
merged=02_Assembly_idba_ud/${sampleID}/${sampleID}.merged.fa
${fq2fa} --merge --filter ${R1} ${R2} ${merged}

${idba_ud} -r ${merged} \
    -o 02_Assembly_idba_ud/${sampleID} \
    --min_contig ${min_contig} --mink 21 --step 10 --maxk 124 \
    --num_threads ${threads}

# --- 1.3 metaSPAdes --- 
echo "Running metaSPAdes ..."
mkdir -p ./02_Assembly_metaSPAdes/${sampleID}

${metaspades} --meta \
    -1 ${R1} -2 ${R2} \
    -o 02_Assembly_metaSPAdes/${sampleID} \
    -t ${threads} \
    -k 21,31,41,51,61,71,81,91,101,111,121

echo "========================================"
echo "Single-sample assembly complete: ${sampleID}"
echo "  MEGAHIT:    02_Assembly_megahit/${sampleID}/final.contigs.fa"
echo "  IDBA-UD:    02_Assembly_idba_ud/${sampleID}/contig.fa"
echo "  metaSPAdes: 02_Assembly_metaSPAdes/${sampleID}/contigs.fasta"
echo "========================================"

#===============================================================================
# Mode: co-assembly (MEGAHIT, pool multiple samples)
#===============================================================================
elif [ "${mode}" = "coassembly" ]; then

sample_list=${2:?"Usage: bash $0 coassembly <sample_list.txt> <group_name>"}
group=${3:?"Usage: bash $0 coassembly <sample_list.txt> <group_name>"}

echo "Co-assembly group: ${group}"
echo "Samples:"
cat ${sample_list} | sed 's/^/  /'

echo "Running MEGAHIT co-assembly ..."
mkdir -p ./02_Assembly_coassembly/${group}

# build MEGAHIT input: -1 R1 -2 R2 for each PE sample, -r for SE
input_args=""
while read sid; do
    [ -z "${sid}" ] && continue
    if [ -f "${CleanData}/${sid}_final_R2.fastq.gz" ]; then
        input_args="${input_args} -1 ${CleanData}/${sid}_final_R1.fastq.gz -2 ${CleanData}/${sid}_final_R2.fastq.gz"
    else
        input_args="${input_args} -r ${CleanData}/${sid}_final_R1.fastq.gz"
    fi
done < ${sample_list}

${megahit} ${input_args} \
    -t ${threads} --k-min 24 --k-max 141 --k-step 10 \
    --min-contig-len ${min_contig} \
    -o 02_Assembly_coassembly/${group}

echo "========================================"
echo "Co-assembly complete: ${group}"
echo "  Output: 02_Assembly_coassembly/${group}/final.contigs.fa"
echo "========================================"

#===============================================================================
# Mode: unmapped reads re-assembly (MEGAHIT)
#===============================================================================
elif [ "${mode}" = "unmapped" ]; then

sample_list=${2:?"Usage: bash $0 unmapped <sample_list.txt> <group_name>"}
group=${3:?"Usage: bash $0 unmapped <sample_list.txt> <group_name>"}

echo "===== Unmapped reads re-assembly (iterative) ====="
echo "Group: ${group}"

MAGs_dir=./05_Bin_refinement/${group}/drep_output/dereplicated_genomes
OutDir=./02_Unmapped_reads/${group}
mkdir -p ${OutDir}/bwa_index
mkdir -p ${OutDir}/01bwa

# --- 3.1 merge all MAGs into one reference ---
cat ${MAGs_dir}/*.fa ${MAGs_dir}/*.fasta 2>/dev/null > ${OutDir}/MAGs.fasta
echo "Merged MAGs reference: $(grep -c '>' ${OutDir}/MAGs.fasta) contigs"

# --- 3.2 index MAGs ---
${bwa} index -a bwtsw -p ${OutDir}/bwa_index/MAGs.db ${OutDir}/MAGs.fasta

# --- 3.3 map each sample's reads (paired + unpaired) to MAGs ---
while read sid; do
    [ -z "${sid}" ] && continue
    echo "  Mapping ${sid} ..."

    R1=${CleanData}/${sid}_final_R1.fastq.gz
    R2=${CleanData}/${sid}_final_R2.fastq.gz
    U1=${CleanData}/${sid}.unpaired_R1.fastq.gz
    U2=${CleanData}/${sid}.unpaired_R2.fastq.gz

    # paired
    ${bwa} mem -t 20 -a ${OutDir}/bwa_index/MAGs.db ${R1} ${R2} \
        | ${samtools} sort -o ${OutDir}/01bwa/${sid}_sorted_paired.bam

    # unpaired1 (if exists)
    [ -f "${U1}" ] && ${bwa} mem -t 8 -a ${OutDir}/bwa_index/MAGs.db ${U1} \
        | ${samtools} sort -o ${OutDir}/01bwa/${sid}_sorted_unpaired1.bam

    # unpaired2 (if exists)
    [ -f "${U2}" ] && ${bwa} mem -t 8 -a ${OutDir}/bwa_index/MAGs.db ${U2} \
        | ${samtools} sort -o ${OutDir}/01bwa/${sid}_sorted_unpaired2.bam

    # merge
    ${samtools} merge -f ${OutDir}/01bwa/${sid}_merged_sorted.bam \
        ${OutDir}/01bwa/${sid}_sorted_*.bam

    # 3.4 extract unmapped reads (flag 4 = read unmapped) and convert to FASTQ
    ${samtools} view -b -f 4 -F 256 ${OutDir}/01bwa/${sid}_merged_sorted.bam \
        > ${OutDir}/01bwa/${sid}_unmapped.bam

    # sort by read name for paired-end fastq output
    ${samtools} sort -n ${OutDir}/01bwa/${sid}_unmapped.bam \
        | ${samtools} fastq -1 ${OutDir}/${sid}_unmapped_R1.fastq.gz \
                            -2 ${OutDir}/${sid}_unmapped_R2.fastq.gz \
                            -s ${OutDir}/${sid}_unmapped_single.fastq.gz -

    echo "  ${sid}: unmapped reads written to ${OutDir}/"

done < ${sample_list}

# --- 3.5 co-assemble all unmapped reads ---
echo "Re-assembling unmapped reads with MEGAHIT ..."
mkdir -p ./02_Assembly_unmapped/${group}

unmapped_args=""
while read sid; do
    [ -z "${sid}" ] && continue
    if [ -f "${OutDir}/${sid}_unmapped_R2.fastq.gz" ]; then
        unmapped_args="${unmapped_args} -1 ${OutDir}/${sid}_unmapped_R1.fastq.gz -2 ${OutDir}/${sid}_unmapped_R2.fastq.gz"
    else
        unmapped_args="${unmapped_args} -r ${OutDir}/${sid}_unmapped_R1.fastq.gz"
    fi
    [ -f "${OutDir}/${sid}_unmapped_single.fastq.gz" ] && \
        unmapped_args="${unmapped_args} -r ${OutDir}/${sid}_unmapped_single.fastq.gz"
done < ${sample_list}

${megahit} ${unmapped_args} \
    -t ${threads} --k-min 24 --k-max 141 --k-step 10 \
    --min-contig-len ${min_contig} \
    -o 02_Assembly_unmapped/${group}

echo "Job finished at: $(date)"
