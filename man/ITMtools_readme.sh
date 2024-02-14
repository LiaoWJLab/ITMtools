# ITMtools Data Processing Tutorial
# Here is a detailed tutorial on how to use ITMtools to process data. In this tutorial, we will demonstrate how to execute each step and provide corresponding command examples.


# Here is a more comprehensive guide on setting up the analysis environment based on the commands required:

# Step 1: Install Conda
## If you haven't installed Conda yet, follow these steps:
# 1.Visit the Miniconda official website: Miniconda Installation
# 2.Download the Miniconda installer for your operating system (Linux).
# 3.Open a terminal and execute the following command to install Miniconda (assuming the downloaded installer filename is Miniconda3-latest-Linux-x86_64.sh):

# bash
bash Miniconda3-latest-Linux-x86_64.sh

# 4.Follow the prompts to install. During the installation, you'll need to accept the license agreement, choose the installation path, etc.


# Step 2: Create Conda Environment and Install Packages
# Once Conda is installed, you can create a new environment and install the required packages. Here are example commands for creating the environment and installing packages:
# Create a new Conda environment
conda create -n rna python=3.8
# Activate the environment
conda activate rna
# Install required packages using conda or manually
conda install -c bioconda fastp bowtie2 kraken2 bracken krona


# Get ITMtools pipeline
git clone https://github.com/LiaoWJLab/ITMtools

# Step 3: Prepare Kraken2 Database
# Download the Kraken2 database. You can download it from NCBI or the Kraken official website (https://benlangmead.github.io/aws-indexes/k2).

cd /path/to/db_ku
wget https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_16gb_20231009.tar.gz
tar zxvf k2_pluspfp_16gb_20231009.tar.gz

# Step 4: Prepare bowtie2 Database
# Download the bowtie2 database. You can download it from bowtie2 official website (https://benlangmead.github.io/aws-indexes/bowtie).

cd /path/to/db_bowtie2
wget https://genome-idx.s3.amazonaws.com/bt/GRCh38_noalt_as.zip
unzip GRCh38_noalt_as.zip

# Unpack the downloaded database to a suitable location, and remember the path to this location.


############################################################
# Step 1: FASTQ Quality Control
# Perform quality control on the raw FASTQ files using step1_fastq_qc.py script.

bash
conda activate rna

# Set paths
path1_fastq="/home/data/project/PRJEB25780/01-fastq" \
path2_fastp="/home/data/project/PRJEB25780/02-fastp" \
path_itmtools="/home/data/project/biosoft/ITMtools"

# Execute QC
python $path_itmtools/step1_fastq_qc.py \
    --path1_fastq $path1_fastq \
    --path2_fastp $path2_fastp


# Step 2: Remove Host Reads
# Remove host reads using step2_remove_host_reads.py script.

# Set paths
path2_fastp="/home/data/project/PRJEB25780/02-fastp" \
path3_hr="/home/data/project/PRJEB25780/03-hr" \
path_itmtools="/home/data/project/biosoft/ITMtools" \
db_bowtie2="/home/data/project/biosoft/humanGenomic/bowtie2/GRCh38_noalt_as"

# Execute host read removal
python $path_itmtools/step2_remove_host_reads.py \
    --path2_fastp $path2_fastp \
    --path3_hr $path3_hr \
    --db_bowtie2 $db_bowtie2 \
    --num_threads 8


# Step 3: Kraken2 Classification
# Perform Kraken2 classification using step3_kraken2.py script.

# Set paths
path3_hr="/home/data/project/PRJEB25780/03-hr" \
db_ku="/home/data/project/biosoft/db/k2ppf/" \
path4_ku1="/home/data/project/PRJEB25780/04-ku"

# Execute Kraken2 classification
python $path_itmtools/step3_kraken2.py \
    --path3_hr $path3_hr \
    --db_ku $db_ku \
    --path4_ku1 $path4_ku1 \
    --num_threads 8 \
    --batch_size 3


# Step 4: Extract Microbiome Reads
# Extract microbiome reads from host-removed sequences using step4_extract_microbiome_reads.py script.


# Set paths
path3_hr="/home/data/project/PRJEB25780/03-hr" \
path4_ku1="/home/data/project/PRJEB25780/04-ku" \
path5_mr="/home/data/project/PRJEB25780/05-mr" \
path_itmtools="/home/data/project/biosoft/ITMtools"

# Execute extraction
python $path_itmtools/step4_extract_microbiome_reads.py \
    --path3_hr $path3_hr \
    --path4_ku1 $path4_ku1 \
    --path5_mr $path5_mr \
    --itm_path $path_itmtools \
    --batch_size 3


# Step 5: Post-process Kraken2 Classification Results
# Post-process Kraken2 classification results using step5_kraken2_bvf.py script.

# Set paths
path5_mr="/home/data/project/PRJEB25780/05-mr" \
path6_ku2="/home/data/project/PRJEB25780/06-ku2" \
path7_bracken="/home/data/project/PRJEB25780/07-bracken" \
db_ku="/home/data/project/biosoft/db/k2ppf/" \
path_itmtools="/home/data/project/biosoft/ITMtools"

# Execute post-processing
python $path_itmtools/step5_kraken2_bvf.py \
    --path5_mr $path5_mr \
    --path6_ku2 $path6_ku2 \
    --path7_bracken $path7_bracken \
    --db_ku $db_ku \
    --itm_path $path_itmtools \
    --num_threads 8 \
    --batch_size 3



# Step 6: Merge Count to MPA Format
# Merge Kraken2 classification counts to MPA format using step6_merge_count2mpa.py script.


# Set paths
path6_ku2="/home/data/project/PRJEB25780/06-ku2" \
path8_mpa="/home/data/project/PRJEB25780/08-merge_data" \
path_itmtools="/home/data/project/biosoft/ITMtools"

# Execute merging
python $path_itmtools/step6_merge_count2mpa.py \
    --path6_ku2 $path6_ku2 \
    --path8_mpa $path8_mpa \
    --itm_path $path_itmtools


# Step 7: Get Data Size and Save to CSV
# Finally, get the data size and save it to a CSV file using get_data_summary.py script.

# Set paths
path2_fastp="/home/data/project/PRJEB25780/02-fastp" \
path3_hr="/home/data/project/PRJEB25780/03-hr" \
path5_mr="/home/data/project/PRJEB25780/05-mr" \
path6_ku2="/home/data/project/PRJEB25780/06-ku2" \
path8_mpa="/home/data/project/PRJEB25780/08-merge_data" \
path_itmtools="/home/data/project/biosoft/ITMtools"

# Execute size calculation and save to CSV
python $path_itmtools/get_data_summary.py \
    --path2_fastp $path2_fastp \
    --path3_hr $path3_hr \
    --path5_mr $path5_mr \
    --path6_ku2 $path6_ku2 \
    --out_dir $path8_mpa


##############################################################################

# Set paths
bash
conda activate rna
path1_fastq="/home/data/project/PRJEB25780/01-fastq" \
path2_fastp="/home/data/project/PRJEB25780/02-fastp" \
path3_hr="/home/data/project/PRJEB25780/03-hr" \
path4_ku1="/home/data/project/PRJEB25780/04-ku" \
path5_mr="/home/data/project/PRJEB25780/05-mr" \
path6_ku2="/home/data/project/PRJEB25780/06-ku2" \
path7_bracken="/home/data/project/PRJEB25780/07-bracken" \
path8_mpa="/home/data/project/PRJEB25780/08-merge_data" \
path_itmtools="/home/data/project/biosoft/ITMtools"
db_ku="/home/data/project/biosoft/db/k2ppf/" \
db_bowtie2="/home/data/project/biosoft/humanGenomic/bowtie2/GRCh38_noalt_as"


# 针对某个特定的样本进行，需要指定sample_id
python $path_itmtools/ITMtools_single_sample2.py \
    --sample_id "ERR2497987" \
    --path1_fastq $path1_fastq \
    --path2_fastp $path2_fastp \
    --num_threads 32 \
    --path3_hr $path3_hr \
    --path4_ku1 $path4_ku1 \
    --path5_mr $path5_mr \
    --path6_ku2 $path6_ku2 \
    --path7_bracken $path7_bracken \
    --db_bowtie2 $db_bowtie2 \
    --db_ku $db_ku \
    --itm_path $path_itmtools \
    --force  # 如果设置了会强制执行所有步骤


# 每个样本执行完5个步骤后再进入下一个样本
python $path_itmtools/ITMtools_multiple_samples2.py \
    --path1_fastq $path1_fastq \
    --path2_fastp $path2_fastp \
    --num_threads 32 \
    --path3_hr $path3_hr \
    --path4_ku1 $path4_ku1 \
    --path5_mr $path5_mr \
    --path6_ku2 $path6_ku2 \
    --path7_bracken $path7_bracken \
    --db_bowtie2 $db_bowtie2 \
    --db_ku $db_ku \
    --itm_path $path_itmtools \

# 每个步骤的每个样本执行完再进入下一个批次
python $path_itmtools/ITMtools_multiple_samples2.py \
    --path1_fastq $path1_fastq \
    --path2_fastp $path2_fastp \
    --num_threads 32 \
    --path3_hr $path3_hr \
    --path4_ku1 $path4_ku1 \
    --path5_mr $path5_mr \
    --path6_ku2 $path6_ku2 \
    --path7_bracken $path7_bracken \
    --db_bowtie2 $db_bowtie2 \
    --db_ku $db_ku \
    --itm_path $path_itmtools \
    --batch

# Set paths
path6_ku2="/home/data/project/PRJEB25780/06-ku2" \
path8_mpa="/home/data/project/PRJEB25780/08-merge_data" \
path_itmtools="/home/data/project/biosoft/ITMtools"

# Execute merging
python $path_itmtools/step6_merge_count2mpa.py \
    --path6_ku2 $path6_ku2 \
    --path8_mpa $path8_mpa \
    --itm_path $path_itmtools


# Get Data Size and Save to CSV
# Finally, get the data size and save it to a CSV file using get_data_summary.py script.

# Set paths
path2_fastp="/home/data/project/PRJEB25780/02-fastp" \
path3_hr="/home/data/project/PRJEB25780/03-hr" \
path5_mr="/home/data/project/PRJEB25780/05-mr" \
path6_ku2="/home/data/project/PRJEB25780/06-ku2" \
path8_mpa="/home/data/project/PRJEB25780/08-merge_data" \
path_itmtools="/home/data/project/biosoft/ITMtools"

# Execute size calculation and save to CSV
python $path_itmtools/get_data_summary.py \
    --path2_fastp $path2_fastp \
    --path3_hr $path3_hr \
    --path5_mr $path5_mr \
    --path6_ku2 $path6_ku2 \
    --out_dir $path8_mpa
