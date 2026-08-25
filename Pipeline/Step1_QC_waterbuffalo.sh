#!/usr/bin/env bash
#
# step1_QC_waterbuffalo.sh
# Usage: bash step1_QC_waterbuffalo.sh <SampleID>
#
# Input:  00_RawData/${SampleID}_1.raw.fq.gz
#         00_RawData/${SampleID}_2.raw.fq.gz
#         *_ref_genome.fna (host reference genomes in project root)
# Output: 01_CleanData/${SampleID}_final_R1.fastq.gz
#         01_CleanData/${SampleID}_final_R2.fastq.gz

echo "Job Start at $(date)"

mkdir -p 00_RawData 01_CleanData

# --- tool paths ---
bedtools=~/bin/bedtools
bwa=~/bin/bwa
fastqc=~/bin/fastqc
multiqc=~/bin/multiqc
samtools=~/bin/samtools
trimmomatic=~/biosoft/Trimmomatic-0.39/trimmomatic-0.39.jar

# --- scripts (relative to project root, converted to absolute path below) ---
remove_host=./scripts/remove_host.py

# --- reference & dirs ---
adapters=~/biosoft/Trimmomatic-0.39/adapters/all.fa

mkdir -p host_ref
cat *_ref_genome.fna > host_ref/host_ref.fasta
HostRef=$(realpath ./host_ref/host_ref.fasta)
RawData=$(realpath ./00_RawData)
CleanData=$(realpath ./01_CleanData)
remove_host=$(realpath ${remove_host})

SampleID=${1:?"Usage: bash $0 <SampleID>"}
echo "Processing sample: ${SampleID}"

cd "${CleanData}"

# --- Step1 — Auto-detect Phred encoding (Phred33 / Phred64) --- 

echo "Detecting Phred encoding ..."

R1=${RawData}/${SampleID}_1.raw.fq.gz

if [[ $(file "${R1}") == *gzip* ]]; then
    read_cmd="zless ${R1}"
else
    read_cmd="less ${R1}"
fi

phred_score=$(${read_cmd} | head -n 1000 | awk '{if(NR%4==0) printf("%s",$0);}' \
    | od -A n -t u1 -v \
    | awk 'BEGIN{min=100;max=0;} \
        {for(i=1;i<=NF;i++){if($i>max)max=$i;if($i<min)min=$i;}} \
        END{if(max<=126&&min<59) print "33"; \
            else if(max>73&&min>=64) print "64"; \
            else if(min>=59&&min<64&&max>73) print "Solexa64"; \
            else print "Unknown";}')

echo "Phred encoding detected: ${phred_score}"

if [ "${phred_score}" = "64" ]; then
    phred_flag="-phred64"
    tophred33="TOPHRED33"
else
    phred_flag="-phred33"
    tophred33=""
fi

# --- Step2 — Trimmomatic: adapter trimming + quality filtering ---

echo "Trimmomatic: quality filtering ..."

java -jar ${trimmomatic} PE -threads 30 ${phred_flag} \
    ${RawData}/${SampleID}_1.raw.fq.gz \
    ${RawData}/${SampleID}_2.raw.fq.gz \
    ${SampleID}.clean_R1.fastq.gz \
    ${SampleID}.unpaired_R1.fastq.gz \
    ${SampleID}.clean_R2.fastq.gz \
    ${SampleID}.unpaired_R2.fastq.gz \
    ILLUMINACLIP:${adapters}:2:30:10 \
    SLIDINGWINDOW:4:15 MINLEN:75 ${tophred33}


# --- Step3 — Host depletion (BWA + samtools + bedtools) ---
echo "Host depletion ..."

# index host reference (skip if exists)
if [ ! -f ${HostRef}.bwt ]; then
    ${bwa} index ${HostRef}
fi

# align to host, extract read IDs that hit the host
${bwa} mem -t 40 -M ${HostRef} \
    ${SampleID}.clean_R1.fastq.gz \
    ${SampleID}.clean_R2.fastq.gz \
    | awk '$3!="*" && $1 !~ /^@/' | cut -f 1,3 > ${SampleID}.host.temp

python3 ${remove_host} \
    ${SampleID}.host.temp \
    ${SampleID}.clean_R1.fastq.gz \
    ${SampleID}.clean_R2.fastq.gz \
    ${SampleID}_final_R1.fastq.gz \
    ${SampleID}_final_R2.fastq.gz \
    ${SampleID}.host.info

# --- Step4 — FastQC final report ---
echo "FastQC: final report ..."

${fastqc} -t 8 -o ./ \
    ${SampleID}_final_R1.fastq.gz \
    ${SampleID}_final_R2.fastq.gz

# --- cleanup intermediates (optional, uncomment to enable) ---
# rm -f ${SampleID}.clean_R1.fastq.gz ${SampleID}.clean_R2.fastq.gz
# rm -f ${SampleID}.unpaired_R1.fastq.gz ${SampleID}.unpaired_R2.fastq.gz
# rm -f ${SampleID}.host.temp

${multiqc} .

cd ../

echo "Job finished at: $(date)"
