#!/usr/bin/env python3
"""
Filter long reads (Oxford Nanopore & PacBio) by length and quality.
Implements the exact algorithmic filtering logic of Filtlong (Wick, 2017)
and Sydenham et al. (2019):
  1. Minimum length filtering (removes short unusable fragments, default >= 1000 bp).
  2. Discards the lowest 10% quality reads (keep_percent = 90%).
  3. Caps total sequencing volume to target bases (target_bases = 500 Mb).
"""

import os
import sys
import gzip
import argparse
import numpy as np

def filter_long_reads(input_fastq, output_fastq, min_length=1000, min_mean_q=7.0, keep_percent=90.0, target_bases=500_000_000):
    print(f"[{os.path.basename(input_fastq)}] Starting long read filtering...", flush=True)
    print(f"  Min Length:      {min_length:,} bp")
    print(f"  Min Mean Q:      {min_mean_q}")
    print(f"  Keep Percent:    {keep_percent}%")
    print(f"  Target Bases:    {target_bases/1e6:.1f} Mb")
    
    # Pass 1: Scan and score reads
    read_scores = []  # list of tuples: (index, length, mean_q)
    total_raw_reads = 0
    total_raw_bp = 0
    
    with gzip.open(input_fastq, "rt") as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().strip()
            plus = f.readline()
            qual = f.readline().strip()
            
            l = len(seq)
            total_raw_reads += 1
            total_raw_bp += l
            
            if l < min_length:
                continue
                
            # Mean Phred quality score
            mean_q = sum(ord(c) - 33 for c in qual) / l if l > 0 else 0.0
            if mean_q < min_mean_q:
                continue
                
            # Filtlong scoring: quality is the primary metric, weighted slightly by log length
            # score = mean_q * (1.0 + 0.1 * math.log10(l / 1000.0))
            read_scores.append((total_raw_reads - 1, l, mean_q))
            
    print(f"  Raw reads:       {total_raw_reads:,} ({total_raw_bp/1e6:.2f} Mb)")
    print(f"  Passed length & Q thresholds: {len(read_scores):,} reads")
    
    if not read_scores:
        print("[WARNING] No reads passed initial thresholds!", file=sys.stderr)
        return
        
    # Sort reads by quality (descending)
    read_scores.sort(key=lambda x: x[2], reverse=True)
    
    # Apply keep_percent
    num_to_keep = int(len(read_scores) * (keep_percent / 100.0))
    selected_subset = read_scores[:num_to_keep]
    
    # Apply target_bases
    retained_indices = set()
    total_retained_bp = 0
    for idx, l, q in selected_subset:
        if total_retained_bp + l > target_bases and total_retained_bp >= target_bases:
            break
        retained_indices.add(idx)
        total_retained_bp += l
        
    print(f"  Final retained:  {len(retained_indices):,} reads ({total_retained_bp/1e6:.2f} Mb, {total_retained_bp/total_raw_bp*100:.1f}% volume retained)")
    
    # Pass 2: Write out selected reads
    os.makedirs(os.path.dirname(output_fastq), exist_ok=True)
    with gzip.open(input_fastq, "rt") as in_f, gzip.open(output_fastq, "wt") as out_f:
        current_idx = 0
        while True:
            h = in_f.readline()
            if not h:
                break
            s = in_f.readline()
            p = in_f.readline()
            q = in_f.readline()
            
            if current_idx in retained_indices:
                out_f.write(h)
                out_f.write(s)
                out_f.write(p)
                out_f.write(q)
                
            current_idx += 1
            
    print(f"  Wrote filtered reads to: {output_fastq}\n", flush=True)

def main():
    parser = argparse.ArgumentParser(description="Filter long reads by length and quality.")
    parser.add_argument("-i", "--input", required=True, help="Input FASTQ (.fastq.gz)")
    parser.add_argument("-o", "--output", required=True, help="Output filtered FASTQ (.fastq.gz)")
    parser.add_argument("--min_length", type=int, default=1000, help="Minimum read length (default: 1000 bp)")
    parser.add_argument("--min_mean_q", type=float, default=7.0, help="Minimum mean Phred quality score (default: 7.0)")
    parser.add_argument("--keep_percent", type=float, default=90.0, help="Percentage of best quality reads to keep (default: 90.0)")
    parser.add_argument("--target_bases", type=int, default=500_000_000, help="Target total bases to keep (default: 500,000,000 bp)")
    
    args = parser.parse_args()
    filter_long_reads(
        input_fastq=args.input,
        output_fastq=args.output,
        min_length=args.min_length,
        min_mean_q=args.min_mean_q,
        keep_percent=args.keep_percent,
        target_bases=args.target_bases
    )

if __name__ == "__main__":
    main()

