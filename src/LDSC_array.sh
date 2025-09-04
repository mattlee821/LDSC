#!/bin/bash
#SBATCH --job-name=ldsc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=100-00:00:00
#SBATCH --partition=low_p
#SBATCH --output=log/%A_%a.out
#SBATCH --error=log/%A_%a.err
#SBATCH --array=0-19999

set -euo pipefail
cd 001_ldsc/

# Handle offset for large arrays
TASK_ID=$((SLURM_ARRAY_TASK_ID + ${OFFSET:-0}))

# Print job info
echo "ArrayID: $SLURM_ARRAY_TASK_ID (with OFFSET=${OFFSET:-0}, effective TASK_ID=$TASK_ID)"

# Call Python with adjusted TASK_ID
SLURM_ARRAY_TASK_ID=$TASK_ID python3 LDSC.py
echo "END"
