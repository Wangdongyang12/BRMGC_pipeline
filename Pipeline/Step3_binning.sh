#!/bin/bash
#
# Multi-tool binning pipeline


echo "Job Start at $(date)"

#===============================================================================
# Common tools
#===============================================================================

bwa=~/bin/bwa
samtools=~/bin/samtools

threads=40
min_contig=1000
CleanData=./01_CleanData

#===============================================================================
# Standard binning tools
#===============================================================================

metabat2=~/bin/metabat2
jgi_summarize=~/bin/jgi_summarize_bam_contig_depths
run_MaxBin=~/bin/run_MaxBin.pl
concoct=~/bin/concoct
cut_up_fasta=~/bin/cut_up_fasta.py
concoct_coverage=~/bin/concoct_coverage_table.py
merge_cutup=~/bin/merge_cutup_clustering.py
extract_fasta_bins=~/bin/extract_fasta_bins.py
vamb=~/bin/vamb
concatenate=~/vamb-master/src/concatenate.py
SemiBin=~/bin/SemiBin
vamb_minfasta=200000

#===============================================================================
# LSA configuration (fill in the ** values before running)
#===============================================================================

LSA_dir=~/biosoft/LatentStrainAnalysis-master
LSA_rawreads=${LSA_dir}/rawread
LSA_num_samples=**

LSA_p_merge=**
LSA_p_hash=150
LSA_p_mergehash=100
LSA_p_fractions=80
LSA_p_kmer=80
LSA_p_cluster=100
LSA_p_partition=150

LSA_kmer_size=33
LSA_kmer_stride=31
LSA_cluster_threshold=**

# array sizes (filled by create_jobs.py output at runtime)
LSA_HashReads_jobs=**
LSA_MergeHash_jobs=**
LSA_CombineFractions_jobs=**
LSA_KmerCorpus_jobs=**
LSA_KmerClusterParts_jobs=**
LSA_KmerClusterMerge_jobs=**
LSA_ReadPartitions_jobs=**
LSA_MergeIntermediatePartitions_jobs=**

#===============================================================================
# Parse mode
#===============================================================================

mode=${1:?"Usage: bash $0 <standard|lsa> ..."}

#===============================================================================
# Mode: standard binning (5 tools)
#===============================================================================

if [ "${mode}" = "standard" ]; then

contigs=${2:?"Usage: bash $0 standard <contigs.fa> <SampleID>"}
sampleID=${3:?"Usage: bash $0 standard <contigs.fa> <SampleID>"}

contigs_abs=$(realpath ${contigs})
OutDir=./04_Binning/${sampleID}
mkdir -p ${OutDir}

R1=${CleanData}/${sampleID}_final_R1.fastq.gz
R2=${CleanData}/${sampleID}_final_R2.fastq.gz
U1=${CleanData}/${sampleID}.unpaired_R1.fastq.gz
U2=${CleanData}/${sampleID}.unpaired_R2.fastq.gz

echo "Contigs: ${contigs_abs}"
echo "Sample:  ${sampleID}"
echo "Output:  ${OutDir}"

cd ${OutDir}

# --- Step1: Read mapping ---

echo "Step1: Mapping reads to contigs ..."
mkdir -p 01bwa bwa_index

${bwa} index -a bwtsw -p ./bwa_index/${sampleID}.db ${contigs_abs}

${bwa} mem -t ${threads} -a ./bwa_index/${sampleID}.db ../../${R1} ../../${R2} \
    | ${samtools} sort -o ./01bwa/${sampleID}_sorted_paired.bam

[ -f "../../${U1}" ] && ${bwa} mem -t 8 -a ./bwa_index/${sampleID}.db ../../${U1} \
    | ${samtools} sort -o ./01bwa/${sampleID}_sorted_unpaired1.bam
[ -f "../../${U2}" ] && ${bwa} mem -t 8 -a ./bwa_index/${sampleID}.db ../../${U2} \
    | ${samtools} sort -o ./01bwa/${sampleID}_sorted_unpaired2.bam

${samtools} merge -@ ${threads} -f ./01bwa/${sampleID}_merged_sorted.bam ./01bwa/${sampleID}_sorted_*.bam
${samtools} index ./01bwa/${sampleID}_merged_sorted.bam
bam_abs=$(realpath ./01bwa/${sampleID}_merged_sorted.bam)

# --- Step2: Coverage depth ---

echo "Step2: Generating coverage depth ..."
${jgi_summarize} --outputDepth ./${sampleID}.depth ${bam_abs}
cut -f 1,3 ./${sampleID}.depth | sed -e '1d' > ./${sampleID}_maxbin2.depth

# --- Step3: MetaBAT2 ---

echo "Step3: MetaBAT2 ..."
mkdir -p metabat2
cd metabat2
${metabat2} -t ${threads} --inFile ${contigs_abs} --abdFile ../${sampleID}.depth \
    --outFile ./${sampleID}_metabat2 --minContig ${min_contig}
cd ..

# --- Step4: MaxBin2 ---

echo "Step4: MaxBin2 ..."
mkdir -p maxbin2 maxbin2_temp
cd maxbin2
${run_MaxBin} -contig ${contigs_abs} -abund ../${sampleID}_maxbin2.depth \
    -out ${sampleID}_maxbin2 -min_contig_length ${min_contig} -thread ${threads}
mv ${sampleID}_maxbin2.depth *.log *.marker *.tar.gz *.noclass *.summary *.tooshort *.seed ../maxbin2_temp/ 2>/dev/null || true
cd ..

# --- Step5: CONCOCT ---

echo "Step5: CONCOCT ..."
mkdir -p concoct concoct_temp
cd concoct
${cut_up_fasta} -c 10000 -o 0 --merge_last -b contigs_10K.bed ${contigs_abs} > contigs_10K.fa
${concoct_coverage} contigs_10K.bed ${bam_abs} > coverage_table.tsv
${concoct} --composition_file contigs_10K.fa --coverage_file coverage_table.tsv \
    -b concoct_output/ --threads ${threads} --read_length 150 --length_threshold ${min_contig}
${merge_cutup} concoct_output/clustering_gt1000.csv > concoct_output/clustering_merged.csv
mkdir -p concoct_output/fasta_bins
${extract_fasta_bins} ${contigs_abs} concoct_output/clustering_merged.csv --output_path concoct_output/fasta_bins
mv contigs_10K.bed contigs_10K.fa coverage_table.tsv ../concoct_temp/ 2>/dev/null || true
mv concoct_output/fasta_bins/* ./ 2>/dev/null || true
mv concoct_output ../concoct_temp/ 2>/dev/null || true
cd ..

# --- Step6: VAMB (GPU) ---

echo "Step6: VAMB ..."
mkdir -p vamb
cd vamb

python ${concatenate} --keepnames ./${sampleID}_vamb_contigs.fa.gz ${contigs_abs}
gunzip ${sampleID}_vamb_contigs.fa.gz
${bwa} index -p ${sampleID}_bwa_db ${sampleID}_vamb_contigs.fa

${bwa} mem -t ${threads} -a ${sampleID}_bwa_db ../../../${R1} ../../../${R2} \
    | ${samtools} sort -o ./${sampleID}_sorted_paired.bam
[ -f "../../../${U1}" ] && ${bwa} mem -t ${threads} -a ${sampleID}_bwa_db ../../../${U1} \
    | ${samtools} sort -o ./${sampleID}_sorted_unpaired1.bam
[ -f "../../../${U2}" ] && ${bwa} mem -t ${threads} -a ${sampleID}_bwa_db ../../../${U2} \
    | ${samtools} sort -o ./${sampleID}_sorted_unpaired2.bam

${samtools} merge -@ ${threads} ${sampleID}_sorted_merge.bam ${sampleID}_sorted_*.bam
${samtools} index ${sampleID}_sorted_merge.bam

${vamb} -o C --outdir ./${sampleID}_vamb_out --fasta ./${sampleID}_vamb_contigs.fa \
    --bamfiles ${sampleID}_sorted_merge.bam --minfasta ${vamb_minfasta} --cuda
cd ..

# --- Step7: SemiBin ---

echo "Step7: SemiBin ..."
mkdir -p semibin
cd semibin

${SemiBin} generate_sequence_features_single -i ${contigs_abs} -b ${bam_abs} -o ./semibin_output
${SemiBin} generate_cannot_links -i ${contigs_abs} -o ./semibin_output
${SemiBin} train -i ${contigs_abs} --data ./semibin_output/data.csv \
    --data-split ./semibin_output/data_split.csv -c ./semibin_output/cannot/cannot.txt \
    -o ./semibin_output --mode single
${SemiBin} bin -i ${contigs_abs} --model ./semibin_output/model.h5 \
    --data ./semibin_output/data.csv -o ./semibin_output
cd ..

cd ../..

echo "========================================"
echo "Standard binning complete: ${sampleID}"
echo "  MetaBAT2 / MaxBin2 / CONCOCT / VAMB / SemiBin"
echo "  Output: ${OutDir}/"
echo "========================================"

#===============================================================================
# Mode: LSA binning
#===============================================================================

elif [ "${mode}" = "lsa" ]; then

echo "===== LSA (Latent Strain Analysis) binning ====="

# Enable conda in non-interactive shell
eval "$(conda shell.bash hook)"
conda activate LSApy27
cd ${LSA_dir}
mkdir -p logs original_reads hashed_reads cluster_vectors read_partitions Logs tmp

# --- Step1: Setup directories ---

echo "Step1: Setup directories ..."
python LSFScripts/setupDirs.py -i ${LSA_rawreads}/ -n ${LSA_num_samples}

# --- Step2: Merge raw reads + normalize headers ---

echo "Step2: Merge raw reads ..."
parallel -j ${LSA_p_merge} --xapply \
    python LSFScripts/array_merge.py -r {1} -i ${LSA_rawreads}/ -o original_reads/ \
    ::: $(seq 1 ${LSA_num_samples})

# normalize read headers to /1 /2 format (Illumina: "@ID 1:N:..." → "@ID/1")
for f in original_reads/*.fastq; do
    sed -i 's/ \([12]\):.*/\/\1/g' ${f}
done
# if headers contain spaces after read ID, use instead:
# sed -i 's/\.\([0-9]*\)\s\([0-9]*\)/\.\1/g' original_reads/*.fastq

# --- Step3: Create k-mer hash ---

echo "Step3: Create k-mer hash ..."
python LSA/create_hash.py -i ./original_reads/ -o ./hashed_reads/ \
    -k ${LSA_kmer_size} -s ${LSA_kmer_stride}

# --- Step4: Hash FASTQ reads ---

echo "Step4: Hash FASTQ reads ..."
python LSFScripts/create_jobs.py -j HashReads -i ./
parallel -j ${LSA_p_hash} --xapply \
    python LSA/hash_fastq_reads.py -r {1} -i ./original_reads/ -o ./hashed_reads/ \
    > logs/hash_fastq_reads.log 2>&1 \
    ::: $(seq 1 ${LSA_HashReads_jobs})

# --- Step5: Merge hashed files ---

echo "Step5: Merge hash files ..."
python LSFScripts/create_jobs.py -j MergeHash -i ./
parallel -j ${LSA_p_mergehash} --xapply \
    python LSA/merge_hashq_files.py -r {1} -i ./hashed_reads/ -o ./hashed_reads/ \
    > logs/merge_hashq_files.log 2>&1 \
    ::: $(seq 1 ${LSA_MergeHash_jobs})

python LSFScripts/create_jobs.py -j CombineFractions -i ./
parallel -j ${LSA_p_fractions} --xapply \
    python LSA/merge_hashq_fractions.py -r {1} -i ./hashed_reads/ -o ./hashed_reads/ \
    > logs/merge_hashq_fractions.log \
    ::: $(seq 1 ${LSA_CombineFractions_jobs})

# --- Step6: TF-IDF and k-mer corpus ---

echo "Step6: TF-IDF and k-mer corpus ..."
python LSFScripts/create_jobs.py -j GlobalWeights -i ./
python LSA/tfidf_corpus.py -i ./hashed_reads/ -o ./cluster_vectors/

python LSFScripts/create_jobs.py -j KmerCorpus -i ./
parallel -j ${LSA_p_kmer} --xapply \
    python LSA/kmer_corpus.py -r {1} -i ./hashed_reads/ -o ./cluster_vectors/ \
    > logs/kmer_corpus.log \
    ::: $(seq 1 ${LSA_KmerCorpus_jobs})

# --- Step7: K-mer clustering and read partitioning ---

echo "Step7: K-mer clustering (threshold=${LSA_cluster_threshold}) ..."
python LSFScripts/create_jobs.py -j KmerClusterIndex -i ./
python LSA/kmer_cluster_index.py -i ./hashed_reads/ -o ./cluster_vectors/ -t ${LSA_cluster_threshold}

python LSFScripts/create_jobs.py -j KmerClusterParts -i ./
parallel -j ${LSA_p_cluster} --xapply \
    python LSA/kmer_cluster_part.py -r {1} -i ./hashed_reads/ -o ./cluster_vectors/ -t ${LSA_cluster_threshold} \
    ::: $(seq 1 ${LSA_KmerClusterParts_jobs})

parallel -j ${LSA_p_cluster} --xapply \
    python LSA/kmer_cluster_merge.py -r {1} -i ./cluster_vectors/ -o ./cluster_vectors/ \
    > logs/kmer_cluster_merge.log \
    ::: $(seq 1 ${LSA_KmerClusterMerge_jobs})

python LSFScripts/create_jobs.py -j KmerClusterCols -i ./
python LSA/kmer_cluster_cols.py -i ./hashed_reads/ -o ./cluster_vectors/

python LSFScripts/create_jobs.py -j ReadPartitions -i ./
parallel -j ${LSA_p_partition} --xapply \
    python LSA/write_partition_parts.py -r {1} -i ./hashed_reads/ -o ./cluster_vectors/ \
    -t ${LSA_dir}/tmp \
    ::: $(seq 1 ${LSA_ReadPartitions_jobs})

python LSFScripts/create_jobs.py -j MergeIntermediatePartitions -i ./
parallel -j ${LSA_p_partition} --xapply \
    python LSA/merge_partition_parts.py -r {1} -i ./cluster_vectors/ -o ./read_partitions/ \
    ::: $(seq 1 ${LSA_MergeIntermediatePartitions_jobs})

echo "Job finished at: $(date)"
