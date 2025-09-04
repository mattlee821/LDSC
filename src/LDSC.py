import sys
import gwaslab as gl
import os
import re
import contextlib

# VARS
GWAS_LIST_FILE = "ldsc/files.txt"

try:
    TASK_ID = int(os.environ['SLURM_ARRAY_TASK_ID'])  # Must come from SLURM
except KeyError:
    raise RuntimeError("SLURM_ARRAY_TASK_ID is not set. This script must be run as a SLURM array job.")

with open(GWAS_LIST_FILE) as f:
    GWAS_FILES = [line.strip() for line in f if line.strip()]

VAR1 = GWAS_FILES[TASK_ID]


# Helpers
def extract_study_info(path):
    studies = {
        "ferkingstad_2021_PMID34857953": "EUR",
        "pietzner_2021_PMID34648354": "EUR",
        "sun_2023_PMID37794186": None,
        "shin_2014_PMID24816252": "EUR",
        "chen_2023_PMID36635386": "EUR",
        "tambets_2025_medrxiv": None,
    }
    for study, default_pop in studies.items():
        if study in path:
            parts = os.path.normpath(path).split(os.sep)
            if "GWAS" in parts:
                idx = parts.index("GWAS")
                subdirs = parts[idx + 1 : -1]
                if subdirs:
                    return study, "-".join(subdirs)
            return study, default_pop if default_pop else "unknown"
    return "unknown", "unknown"

def clean_name(s):
    # Remove multiple extensions like .txt.gz, .tsv.gz, .TBL.gz, .gz, .txt, .tsv, .TBL
    extensions = [r'\.txt\.gz$', r'\.tsv\.gz$', r'\.TBL\.gz$', r'\.txt$', r'\.tsv$', r'\.TBL$', r'\.gz$']
    changed = True
    while changed:
        changed = False
        for ext in extensions:
            new_s = re.sub(ext, '', s)
            if new_s != s:
                s = new_s
                changed = True
    return s

def suppress_output():
    @contextlib.contextmanager
    def _suppress():
        import sys
        with open(os.devnull, 'w') as fnull:
            old_stdout, old_stderr = sys.stdout, sys.stderr
            sys.stdout, sys.stderr = fnull, fnull
            try:
                yield
            finally:
                sys.stdout, sys.stderr = old_stdout, old_stderr
    return _suppress()

def log_skipped_pair(var1, var2):
    log_dir = "ldsc/logs/skipped_pairs/"
    os.makedirs(log_dir, exist_ok=True)
    log_file = os.path.join(log_dir, f"{TASK_ID}.txt")
    with open(log_file, "a") as f:
        f.write(f"{var1}\t{var2}\n")

# Prepare GWAS1
study1, pop1 = extract_study_info(VAR1)
study1 = clean_name(study1)
pop1 = clean_name(pop1)
label_VAR1 = clean_name(os.path.basename(VAR1))
print(f"GWAS1: {study1};{pop1};{label_VAR1}")
sys.stdout.flush()

with suppress_output():
    GWAS1 = gl.Sumstats(VAR1, rsid="SNP", chrom="CHR", pos="POS38",
                        ea="EA", nea="OA", neaf="EAF",
                        beta="BETA", se="SE", p="P", n="N", sep="\t")
    GWAS1.filter_hapmap3(build="38", inplace=True)
    GWAS1.basic_check()

# set-up output
output_dir = "ldsc/files/"
os.makedirs(output_dir, exist_ok=True)

# Precompute completed pairs
completed_pairs = set()
for fname in os.listdir(output_dir):
    if not fname.endswith(".txt"):
        continue
    parts = fname[:-4].split(";")
    if len(parts) != 6:
        continue
    s1, p1, l1, s2, p2, l2 = parts
    completed_pairs.add((l1, l2))
    completed_pairs.add((l2, l1))  # store symmetric
print(f"Task {TASK_ID}: {len(completed_pairs)//2} pairs already completed")

# Loop over upper triangle (GWAS2 > GWAS1)
for j in range(TASK_ID + 1, len(GWAS_FILES)):
    VAR2 = GWAS_FILES[j]
    study2, pop2 = extract_study_info(VAR2)
    study2 = clean_name(study2)
    pop2 = clean_name(pop2)
    label_VAR2 = clean_name(os.path.basename(VAR2))

    output_filename = f"{study1};{pop1};{label_VAR1};{study2};{pop2};{label_VAR2}.txt"
    output_path = os.path.join(output_dir, output_filename)
    
    # Skip if pair already completed
    if (label_VAR1, label_VAR2) in completed_pairs:
      log_skipped_pair(VAR1, VAR2)
      continue

    try:
        # Only suppress gwaslab output
        with suppress_output():
            GWAS2 = gl.Sumstats(VAR2, rsid="SNP", chrom="CHR", pos="POS38",
                                ea="EA", nea="OA", neaf="EAF",
                                beta="BETA", se="SE", p="P", n="N", sep="\t")
            GWAS2.filter_hapmap3(build="38", inplace=True)
            GWAS2.basic_check()

        # LDSC estimation
        with suppress_output():
            GWAS1.estimate_rg_by_ldsc(
                other_traits=[GWAS2],
                rg=f"{label_VAR1},{label_VAR2}",
                ref_ld_chr="references/eur_w_ld_chr/",
                w_ld_chr="references/eur_w_ld_chr/",
                build="38"
            )
        print(f"GWAS2: {study2};{pop2};{label_VAR2}")
        sys.stdout.flush()
        
        # Save results
        result_df = GWAS1.ldsc_rg.copy()
        result_df["study1"] = study1
        result_df["pop1"] = pop1
        result_df["study2"] = study2
        result_df["pop2"] = pop2
        result_df.to_csv(output_path, sep="\t", index=False)

    except Exception:
        log_skipped_pair(VAR1, VAR2)
        print(f"SKIPPED: {study1};{pop1};{label_VAR1} {study2};{pop2};{label_VAR2}")
        sys.stdout.flush()
        continue
