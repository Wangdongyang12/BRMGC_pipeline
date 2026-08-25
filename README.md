# BRMGC_pipeline

This directory contains scripts related to the manuscript "Synergistic enzyme systems from uncultured Paludibacteraceae drive plant biomass degradation in the buffalo rumen".

Before running, you must ensure that all required softwares and databases are installed successfully.

![image-20260826015712085]([(https://github.com/Wangdongyang12/BRMGC_pipeline/blob/main/Figure/image-20260826015712085.png)])
![Image text](https://github.com/Wangdongyang12/analysisanalysis/blob/main/R/%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE%202024-10-17%20095319.png)
![Image text](https://github.com/Wangdongyang12/BRMGC_pipeline/blob/main/Figure/image-20260826015712085.png)
---

## INSTALLATION

Create two directories `bin` and `Database` in user home directory.

```bash
mkdir -p ~/bin ~/Database
```

### Software installation

The installation method refer to the manual of each software. The name, version and availability of the software are as follows:

| Software | Version | Availability |
|----------|---------|--------------|
| Trimmomatic | v0.39 | http://www.usadellab.org/cms/?page=trimmomatic |
| FastQC | v0.11.9 | https://www.bioinformatics.babraham.ac.uk/projects/fastqc/ |
| MultiQC | v1.14 | https://github.com/ewels/MultiQC |
| BWA | v0.7.17-r1188 | https://github.com/lh3/bwa |
| SAMtools | v1.17 | https://github.com/samtools/samtools/releases/ |
| BEDTools | v2.30.0 | https://bedtools.readthedocs.io/en/latest/ |
| MEGAHIT | v1.2.9 | https://github.com/voutcn/megahit |
| IDBA-UD | v1.1.3 | https://github.com/loneknightpy/idba |
| metaSPAdes | v3.15.4 | https://github.com/ablab/spades |
| MetaBAT2 | v2.15 | https://bitbucket.org/berkeleylab/metabat/src/master/ |
| MaxBin2 | v2.2.7 | https://sourceforge.net/projects/maxbin2/ |
| CONCOCT | v1.1.0 | https://github.com/BinPro/CONCOCT |
| VAMB | v3.0.3 | https://github.com/RasmussenLab/vamb |
| SemiBin | v1.5.1 | https://github.com/BigDataBiology/SemiBin |
| Latent Strain Analysis (LSA) | master | https://github.com/rujinzhou/LatentStrainAnalysis |
| metaWRAP | v1.3.2 | https://github.com/bxlab/metaWRAP |
| CheckM2 | v1.0.1 | https://github.com/chklovski/CheckM2 |
| dRep | v3.4.0 | https://github.com/MrOlm/drep |
| Prodigal | v2.6.3 | https://github.com/hyattpd/Prodigal |
| GTDB-Tk | v2.1.1 | https://github.com/Ecogenomics/GTDBTk |
| PhyloPhlAn | v3.0.51 | https://github.com/biobakery/phylophlan |
| eggNOG-mapper | v2.1.12 | https://github.com/eggnogdb/eggnog-mapper |
| KofamScan | v1.3.0 | https://github.com/takaram/kofam_scan |
| run_dbcan | v4.0.0 | https://github.com/linnabrown/run_dbcan |

**Note:** Make all needed command of software available in the `~/bin` directory or in system environment variables. The version is only the version used in the paper and does not have to be the same. Some softwares are included in other software, so you don't have to install it repeatedly. For example, BWA, SAMtools and MEGAHIT are included in metaWRAP.

### Database installation

All databases are stored in the `~/Database` directory.

The name, description and availability of the database are as follows:

| Database | Description | Availability |
|----------|-------------|--------------|
| Trimmomatic adapters | Illumina adapter sequences for read trimming | included in Trimmomatic package |
| eggNOG | EggNOG orthology and functional annotation | http://eggnog5.embl.de/#/app/downloads |
| KEGG (Kofam) | KEGG Orthology HMM profiles for KofamScan | https://www.genome.jp/ftp/db/kofam/ |
| dbCAN | CAZymes annotation | http://bcb.unl.edu/dbCAN2/download/ |
| GTDB-Tk | Taxonomic assignments of MAGs | https://gtdb.ecogenomic.org/downloads |
| PhyloPhlAn | Phylogenetic analysis of MAGs | https://github.com/biobakery/phylophlan/wiki |
| CheckM2 | CheckM2 reference database for genome quality assessment | https://github.com/chklovski/CheckM2 |

---

## OVERVIEW OF PIPELINE

The scripts of metagenomic analysis are placed in the root directory. There are four main steps in the pipeline, covering quality control, assembly, binning, and functional annotation of metagenome-assembled genomes.

### Step 1: Quality control and host depletion

**Script:** `step1_QC_waterbuffalo.sh`

**Usage:**
```bash
bash step1_QC_waterbuffalo.sh <SampleID>
```

### Step 2: Metagenomic assembly

**Script:** `step2_assembly.sh`

Three assembly modes are supported:

#### Mode 1: Single-sample assembly

#### Mode 2: Co-assembly (MEGAHIT)

#### Mode 3: Unmapped reads re-assembly

### Step 3: Binning

**Script:** `step3_binning.sh`

Two binning modes are supported.

#### Mode 1: Standard binning (5 tools)

#### Mode 2: LSA (Latent Strain Analysis) binning

### Step 4: Bin refinement and functional annotation

**Script:** `step4_fun_annotation.sh`

**Usage:**

```bash
bash step4_fun_annotation.sh <SampleID>
```

This step refines bins from multiple tools, assesses quality, dereplicates, and performs comprehensive functional and taxonomic annotation.

## Notes

- All scripts assume software binaries are available in `~/bin/` or in the system `PATH`. Modify the tool path variables at the top of each script according to your environment.
- Thread counts are set in each script (`threads=40` or `60`); adjust based on your available computational resources.
- The LSA binning mode (`step3_binning.sh lsa`) requires advanced configuration and is optional; the standard mode with 5 binning tools is sufficient for most studies.
- Host reference genome(s) should be placed in the project root with the suffix `_ref_genome.fna` before running Step 1.
