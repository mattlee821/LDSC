# LDSC

## how to
1. create a file that contains 1 row for each GWAS you want to run LDSC for
2. run LDSC for all GWAS pairs in the tab seperated file

## requirements
1. GWAS are standardised using [https://github.com/mattlee821/000_GWAS_formatting](https://github.com/mattlee821/000_GWAS_formatting)

## Files for LDSC file
We can create a files list as:

```{bash}
DIR_OUT="analysis/001_ldsc/"
mkdir -p "$DIR_OUT"

# directories for GWAS data
dirs=(
  "ferkingstad_2021_PMID34857953/GWAS/"
  "pietzner_2021_PMID34648354/GWAS/"
  "shin_2014_PMID24816252/GWAS/"
  "chen_2023_PMID36635386/GWAS/"
  "sun_2023_PMID37794186/GWAS/european/"
  "tambets_2025_medrxiv/GWAS/"
)

# Collect all files recursively into a single file list
FILES="${DIR_OUT}/files.txt"
> "$FILES"
for d in "${dirs[@]}"; do
  find "$d" -type f -print >> "$FILES"
done
echo "Collected $(wc -l < "$FILES") files into $FILES"

# Optional: create a test subset of 100 
shuf --random-source=<(yes 42) -n 100 "$OUT" > "${DIR_OUT}/files_test.txt"
```

## LDSC
We can run LDSC using a python script as an array or using nextflow.

