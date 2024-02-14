
<!-- README.md is generated from README.Rmd. Please edit that file -->

# ITMtools

# ITMtools Data Processing Tutorial
# Here is a detailed tutorial on how to use ITMtools to process data. In this tutorial, we will demonstrate how to execute each step and provide corresponding command examples.

# Here is a more comprehensive guide on setting up the analysis environment based on the commands required:

# Step 1: Install Conda
# If you haven't installed Conda yet, follow these steps:
# 1.Visit the Miniconda official website: Miniconda Installation
# 2.Download the Miniconda installer for your operating system (Linux).
# 3.Open a terminal and execute the following command to install Miniconda (assuming the downloaded installer filename is Miniconda3-latest-Linux-x86_64.sh):

```bash
bash Miniconda3-latest-Linux-x86_64.sh
```
# Step 2: Create Conda Environment and Install Packages
# Once Conda is installed, you can create a new environment and install the required packages. Here are example commands for creating the environment and installing packages:

```bash
# Create a new Conda environment
conda create -n itm python=3.8
# Activate the environment
conda activate itm
# Install required packages using conda or manually
conda install -c bioconda fastp bowtie2 kraken2 bracken krona
```

# Get ITMtools pipeline
```bash
git clone https://github.com/LiaoWJLab/ITMtools
```

# Step 3: Prepare Kraken2 Database
# Download the Kraken2 database. You can download it from NCBI or the Kraken official website (https://benlangmead.github.io/aws-indexes/k2).

```bahs
cd /path/to/db_ku
wget https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_16gb_20231009.tar.gz
tar zxvf k2_pluspfp_16gb_20231009.tar.gz
```

# Step 4: Prepare bowtie2 Database
# Download the bowtie2 database. You can download it from bowtie2 official website (https://benlangmead.github.io/aws-indexes/bowtie).

```bash
cd /path/to/db_bowtie2
wget https://genome-idx.s3.amazonaws.com/bt/GRCh38_noalt_as.zip
unzip GRCh38_noalt_as.zip
```
# Unpack the downloaded database to a suitable location, and remember the path to this location.


<figure>
<img src="./man/figures/ITMtools-workflow.png" alt="ITMtools logo" />
<figcaption aria-hidden="true">ITMtools logo</figcaption>
</figure>


## References

1.Zeng D, Mao Q, …, Liao W; Identifying Intratumoral Microbiome abundance from transcriptome data (2023) *MS*.

## Reporting bugs

Please report bugs to the [Github issues
page](https://github.com/LiaoLab/ITMtools/issues)

E-mail any questions to <dongqiangzeng0808@gmail.com> or <mqq3160011091@163.com>
