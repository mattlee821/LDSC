#!/usr/bin/env python3
"""
Generate chunk boundaries over the upper-triangle such that each chunk has
approximately equal number of pairs.

Outputs a TSV file with lines:
chunk_id<TAB>start_index<TAB>end_index

Indexes are 0-based and correspond to lines in files.txt
"""

import argparse
import math

def main(files, num_chunks, out):
    with open(files) as f:
        gwases = [l.strip() for l in f if l.strip()]
    N = len(gwases)
    total_pairs = N * (N - 1) // 2
    per_chunk = math.ceil(total_pairs / num_chunks)

    chunks = []
    cur_start = 0
    cur_pairs = 0
    # iterate i from 0..N-1. i contributes (N-1-i) pairs.
    for i in range(N):
        contrib = N - 1 - i
        if cur_pairs + contrib > per_chunk and cur_start < i:
            # close previous chunk as cur_start .. i-1
            chunks.append((cur_start, i-1))
            cur_start = i
            cur_pairs = contrib
        else:
            cur_pairs += contrib

    # append last chunk
    if cur_start < N:
        chunks.append((cur_start, N-1))

    # If more chunks produced than requested because of distribution issues, merge small tail chunks

    with open(out, 'w') as f:
        for cid, (s, e) in enumerate(chunks):
            f.write(f"{cid}\t{s}\t{e}\n")

    print(f"Wrote {len(chunks)} chunks, N={N}, total_pairs={total_pairs}, target_chunks={num_chunks}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--files", required=True)
    parser.add_argument("--numChunks", type=int, required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    main(args.files, args.numChunks, args.out)
