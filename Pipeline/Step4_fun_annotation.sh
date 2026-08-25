#!/bin/bash
#
# step3_bin_refinement_annotation.sh
# Bin refinement, dereplication, QC, and functional annotation
#
# Steps:
#   1. metaWRAP bin_refinement (merge MaxBin2/CONCOCT/MetaBAT2...)
#   2. CheckM2 quality assessment
#   3. dRep dereplication
#   4. Prodigal protein prediction
#   5. GTDB-Tk taxonomic classification
#   6. PhyloPhlAn phylogenetic tree
#   7. eggNOG-mapper functional annotation
#   8. KofamScan KEGG annotation
#   9. run_dbcan CAZyme annotation
#
# Usage: bash step3_bin_refinement_annotation.sh <SampleID>
#

set -euo pipefail

echo "Job Start at $(date)"

#===============================================================================
# Tool paths
#===============================================================================

metawrap=~/bin/metawrap
checkm2=~/bin/checkm2
drep=~/bin/dRep
gtdbtk=~/bin/gtdbtk
prodigal=~/bin/prodigal
phylophlan=~/bin/phylophlan
emapper=~/bin/emapper.py
kofamscan=~/biosoft/kofam_scan-1.3.0/exec_annotation
run_dbcan=~/bin/run_dbcan

#===============================================================================
# Database paths
#===============================================================================

eggnog_db=~/db/eggnogv5.0.2
kofam_profiles=~/db/kofam20240829/profiles
kofam_ko_list=~/db/kofam20240829/ko_list
dbcan_db=~/db/run_dbcanv4_20240826/db

#===============================================================================
# Parameters
#===============================================================================

threads=60
min_completeness=50
max_contamination=10

BinDir=./04_Binning
OutDir=./05_Bin_refinement

sampleID=${1:?"Usage: bash $0 <SampleID>"}

maxbin2_dir=${BinDir}/${sampleID}/maxbin2
concoct_dir=${BinDir}/${sampleID}/concoct
metabat2_dir=${BinDir}/${sampleID}/metabat2

mkdir -p ${OutDir}/${sampleID}
cd ${OutDir}/${sampleID}

echo "Sample: ${sampleID}"
echo "Input:  ${BinDir}/${sampleID}/"
echo "Output: ${OutDir}/${sampleID}/"

# --- Step1: metaWRAP bin_refinement ---

echo "Step1: metaWRAP bin_refinement ..."

${metawrap} bin_refinement \
    -o ./bin_refinement \
    -t ${threads} \
    -A ${maxbin2_dir} \
    -B ${concoct_dir} \
    -C ${metabat2_dir} \ ## or vamb or semibin
    -c ${min_completeness} \
    -x ${max_contamination}

refined_bins=./bin_refinement/metawrap_50_10_bins
echo "Refined bins: ${refined_bins}/"

# --- Step2: CheckM2 ---

echo "Step2: CheckM2 ..."

${checkm2} predict \
    --input ${refined_bins} \
    --output-directory ./checkm2 \
    -t ${threads} \
    --force

echo "CheckM2 report: ./checkm2/quality_report.tsv"

# --- Step3: dRep dereplication ---

echo "Step3: dRep dereplication ..."

${drep} dereplicate ./drep_output \
    -g ${refined_bins}/*.fa \
    --checkM_method checkm2 \
    -p ${threads} \
    -comp ${min_completeness} \
    -con ${max_contamination} \
    --S_algorithm fastANI -sa 0.99 -nc 0.30

drep_bins=./drep_output/dereplicated_genomes
echo "Dereplicated bins: ${drep_bins}/"

# --- Step4: Prodigal ---

echo "Step4: Prodigal protein prediction ..."

mkdir -p ./prodigal/faa ./prodigal/ffn

for bin in ${drep_bins}/*.fa; do
    name=$(basename ${bin} .fa)
    ${prodigal} -i ${bin} \
        -a ./prodigal/faa/${name}.faa \
        -d ./prodigal/ffn/${name}.ffn \
        -o ./prodigal/ffn/${name}.gff \
        -p single -f gff
done

protein_dir=./prodigal/faa
echo "Proteins: ${protein_dir}/"

# --- Step5: GTDB-Tk ---

echo "Step5: GTDB-Tk classification ..."

${gtdbtk} classify_wf \
    --genome_dir ${drep_bins} \
    --out_dir ./gtdbtk \
    --cpus ${threads} \
    --extension fa --place_species --prefix tax 

echo "GTDB-Tk results: ./gtdbtk/"

# --- Step6: PhyloPhlAn ---

echo "Step6: PhyloPhlAn phylogenetic tree ..."

${phylophlan} \
    -i ${protein_dir} \
    -d phylophlan \
    --diversity high \
    -o ./phylophlan_output \
    --nproc ${threads} \
    --fast --verbose

echo "PhyloPhlAn output: ./phylophlan_output/"

# --- Step7: eggNOG-mapper ---

echo "Step7: eggNOG-mapper ..."

mkdir -p ./eggnog_mapper ./tmp

all_proteins=./tmp/${sampleID}_all_proteins.faa
cat ${protein_dir}/*.faa > ${all_proteins}
echo "Total proteins: $(grep -c '>' ${all_proteins})"

${emapper} \
    --data_dir ${eggnog_db} \
    -i ${all_proteins} \
    --cpu ${threads} \
    -m diamond \
    --override \
    --output_dir ./eggnog_mapper \
    -o ${sampleID} \
    --temp_dir ./tmp

echo "eggNOG-mapper done: ./eggnog_mapper/"

# --- Step8: KofamScan ---

echo "Step8: KofamScan ..."

mkdir -p ./kofam

for id in ${protein_dir}/*.faa; do
    name=$(basename ${id} .faa)
    echo "  ${name} ..."
    ${kofamscan} ${id} \
        -o ./kofam/${name}_kegg.txt \
        -p ${kofam_profiles} \
        -k ${kofam_ko_list} \
        --cpu ${threads} \
        --tmp-dir ./tmp/${name}_tmp
done

echo "KofamScan done: ./kofam/"

# --- Step9: run_dbcan ---

echo "Step9: run_dbcan ..."

mkdir -p ./dbcan
cd ./dbcan

num=1
for id in ../${protein_dir}/*.faa; do
    name=$(basename ${id} .faa)
    echo -e "\033[43;32m  [${num}] ${name} starting \033[0m"

    ${run_dbcan} ${id} protein \
        -c ${name}.gff \
        --out_dir ${name}_dbcan \
        --db_dir ${dbcan_db} \
        --dia_cpu ${threads} \
        --hmm_cpu ${threads} \
        --dbcan_thread ${threads} \
        --tf_cpu ${threads} \
        --stp_cpu ${threads} \
        --cgc_substrate \
        --verbose

    echo -e "\033[41;32m  [${num}] ${name} finished \033[0m"
    num=$((num + 1))
done


echo "Job finished at: $(date)"
