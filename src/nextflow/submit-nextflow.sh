#!/bin/bash
#SBATCH --job-name=nf-ldsc-head
#SBATCH --output=nf-ldsc-head-%j.out
#SBATCH --error=nf-ldsc-head-%j.err
#SBATCH --time=200-00:00:00  
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --partition=low_p 

# Set working directory
cd ldsc/nextflow

# Activate conda environment
source ~/.bashrc  # or source /path/to/conda/etc/profile.d/conda.sh if needed
conda activate nextflow

# Run the Nextflow pipeline
nextflow run main.nf -profile slurm \
    --files 'ldsc/files.txt' \
    --outdir 'ldsc/files' \
    --numChunks 2000