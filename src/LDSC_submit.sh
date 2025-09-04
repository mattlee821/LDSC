#!/bin/bash
set -euo pipefail
cd 001_ldsc/

# Prepare logs folder
mkdir -p log logs
rm -f log/* logs/*

# VARS
GWAS_LIST_FILE="analysis/001_ldsc/files.txt"
TOTAL_GWAS=$(wc -l < "$GWAS_LIST_FILE")

echo "Total GWAS: $TOTAL_GWAS"

# Submit array: one job per GWAS, limit to 100 concurrent jobs
sbatch --array=0-19999%100 LDSC_array.sh
