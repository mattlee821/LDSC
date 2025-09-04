#!/usr/bin/env python3
import argparse
import os
import re
import contextlib
import sys
import gwaslab as gl
import pandas as pd

# ---------- helpers ----------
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
    if s is None:
        return "unknown"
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

def log_skipped_pair(log_path, var1, var2):
    # Append, but avoid adding identical consecutive duplicates
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "a") as f:
        f.write(f"{var1}\t{var2}\n")

# ---------- main ----------
def main(files_txt, start, end, outdir, task_id):
    with open(files_txt) as f:
        gwases = [l.strip() for l in f if l.strip()]
    N = len(gwases)
    assert 0 <= start <= end < N

    # preload completed files (scan output dir once)
    completed_pairs = set()
    if os.path.isdir(outdir):
        for fname in os.listdir(outdir):
            if not fname.endswith(".txt"):
                continue
            parts = fname[:-4].split(";")
            if len(parts) != 6:
                continue
            s1, p1, l1, s2, p2, l2 = parts
            completed_pairs.add((l1, l2))
            completed_pairs.add((l2, l1))
    else:
        os.makedirs(outdir, exist_ok=True)

    print(f"[task {task_id}] Preloaded {len(completed_pairs)//2} completed pairs from {outdir}")
    sys.stdout.flush()

    # log file for skipped pairs of this chunk
    log_file = os.path.join(os.path.dirname(outdir), "logs", f"skipped_pairs_chunk_{task_id}.txt")
    os.makedirs(os.path.dirname(log_file), exist_ok=True)

    # iterate over i in [start, end], and j > i
    for i in range(start, end + 1):
        var1 = gwases[i]
        study1, pop1 = extract_study_info(var1)
        study1 = clean_name(study1)
        pop1 = clean_name(pop1)
        label_VAR1 = clean_name(os.path.basename(var1))

        # prepare GWAS1 once per i
        try:
            with suppress_output():
                GWAS1 = gl.Sumstats(var1, rsid="SNP", chrom="CHR", pos="POS38",
                                    ea="EA", nea="OA", neaf="EAF",
                                    beta="BETA", se="SE", p="P", n="N", sep="\t")
                GWAS1.filter_hapmap3(build="38", inplace=True)
                GWAS1.basic_check()
        except Exception as e:
            print(f"[task {task_id}] FAILED loading GWAS1 index {i} ({var1}): {e}")
            sys.stdout.flush()
            continue

        # loop over j>i
        for j in range(i+1, N):
            var2 = gwases[j]
            study2, pop2 = extract_study_info(var2)
            study2 = clean_name(study2)
            pop2 = clean_name(pop2)
            label_VAR2 = clean_name(os.path.basename(var2))

            # skip if completed
            if (label_VAR1, label_VAR2) in completed_pairs:
                log_skipped_pair(log_file, var1, var2)
                continue

            output_filename = f"{study1};{pop1};{label_VAR1};{study2};{pop2};{label_VAR2}.txt"
            output_path = os.path.join(outdir, output_filename)
            # Double-check existence: if file exists, skip
            if os.path.exists(output_path):
                completed_pairs.add((label_VAR1, label_VAR2))
                log_skipped_pair(log_file, var1, var2)
                continue

            try:
                with suppress_output():
                    GWAS2 = gl.Sumstats(var2, rsid="SNP", chrom="CHR", pos="POS38",
                                        ea="EA", nea="OA", neaf="EAF",
                                        beta="BETA", se="SE", p="P", n="N", sep="\t")
                    GWAS2.filter_hapmap3(build="38", inplace=True)
                    GWAS2.basic_check()

                with suppress_output():
                    GWAS1.estimate_rg_by_ldsc(
                        other_traits=[GWAS2],
                        rg=f"{label_VAR1},{label_VAR2}",
                        ref_ld_chr="references/eur_w_ld_chr/",
                        w_ld_chr="references/eur_w_ld_chr/",
                        build="38"
                    )

                # save result
                result_df = GWAS1.ldsc_rg.copy()
                result_df["study1"] = study1
                result_df["pop1"] = pop1
                result_df["study2"] = study2
                result_df["pop2"] = pop2
                result_df.to_csv(output_path, sep="\t", index=False)

                # add to completed set to avoid re-running within this chunk
                completed_pairs.add((label_VAR1, label_VAR2))
                # flush stdout progress
                print(f"[task {task_id}] DONE {label_VAR1} vs {label_VAR2}")
                sys.stdout.flush()

            except Exception as e:
                log_skipped_pair(log_file, var1, var2)
                print(f"[task {task_id}] SKIPPED {label_VAR1} vs {label_VAR2} : {e}")
                sys.stdout.flush()
                continue

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--files", required=True)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--end", type=int, required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--task-id", required=True)
    args = parser.parse_args()
    main(args.files, args.start, args.end, args.outdir, args.task_id)
