#!/usr/bin/env python3
"""
Generate comprehensive Long Read Quality Control statistics and length distribution plots.
Equivalent to NanoPlot summary stats for PacBio and Oxford Nanopore reads.
"""

import os
import sys
import gzip
import glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

GENOME_SIZE_BP = 5_300_000  # Bacteroides fragilis reference size (~5.3 Mb)

def analyze_long_read_file(filepath):
    filename = os.path.basename(filepath)
    print(f"Analyzing {filename}...", flush=True)
    
    lengths = []
    qual_samples = []
    total_bp = 0
    read_count = 0
    
    with gzip.open(filepath, 'rt') as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                l = len(line.strip())
                lengths.append(l)
                total_bp += l
                read_count += 1
            elif i % 4 == 3:
                # Sample quality scores (every 5th read to save RAM/time)
                if read_count % 5 == 0:
                    qline = line.strip()
                    if qline:
                        avg_q = sum(ord(c) - 33 for c in qline) / len(qline)
                        qual_samples.append(avg_q)
                        
    lengths = np.array(lengths, dtype=np.int64)
    lengths_sorted = np.sort(lengths)[::-1]
    
    # Calculate N50 and N90
    cum_bp = np.cumsum(lengths_sorted)
    half_bp = total_bp / 2.0
    ninety_bp = total_bp * 0.90
    
    idx_50 = np.where(cum_bp >= half_bp)[0][0]
    n50 = int(lengths_sorted[idx_50])
    l50 = int(idx_50 + 1)
    
    idx_90 = np.where(cum_bp >= ninety_bp)[0][0]
    n90 = int(lengths_sorted[idx_90])
    l90 = int(idx_90 + 1)
    
    mean_len = float(np.mean(lengths))
    median_len = float(np.median(lengths))
    max_len = int(np.max(lengths))
    min_len = int(np.min(lengths))
    
    mean_q = float(np.mean(qual_samples)) if qual_samples else 0.0
    coverage = total_bp / GENOME_SIZE_BP
    
    # Length buckets
    buckets = {
        "< 1 kb": int(np.sum(lengths < 1000)),
        "1 - 5 kb": int(np.sum((lengths >= 1000) & (lengths < 5000))),
        "5 - 10 kb": int(np.sum((lengths >= 5000) & (lengths < 10000))),
        "10 - 20 kb": int(np.sum((lengths >= 10000) & (lengths < 20000))),
        "20 - 50 kb": int(np.sum((lengths >= 20000) & (lengths < 50000))),
        "> 50 kb": int(np.sum(lengths >= 50000)),
    }
    
    return {
        "filename": filename,
        "read_count": read_count,
        "total_bp": total_bp,
        "coverage": coverage,
        "mean_len": mean_len,
        "median_len": median_len,
        "n50": n50,
        "l50": l50,
        "n90": n90,
        "l90": l90,
        "min_len": min_len,
        "max_len": max_len,
        "mean_q": mean_q,
        "buckets": buckets,
        "lengths": lengths
    }

def main():
    if len(sys.argv) < 3:
        print("Usage: generate_long_read_stats.py <reads_dir> <output_dir>")
        sys.exit(1)
        
    reads_dir = sys.argv[1]
    out_dir = sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    
    files = sorted(glob.glob(os.path.join(reads_dir, "*.fastq.gz")))
    if not files:
        print(f"No .fastq.gz files found in {reads_dir}")
        sys.exit(1)
        
    results = []
    for f in files:
        res = analyze_long_read_file(f)
        results.append(res)
        
    # Write summary text report
    txt_report_path = os.path.join(out_dir, "long_read_summary_report.txt")
    with open(txt_report_path, "w") as out:
        out.write("================================================================================\n")
        out.write("          Bacteroides fragilis S01 - Long Read QC Summary Report                \n")
        out.write("================================================================================\n\n")
        
        for r in results:
            out.write(f"Dataset: {r['filename']}\n")
            out.write("-" * 60 + "\n")
            out.write(f"  Total Reads:              {r['read_count']:,}\n")
            out.write(f"  Total Bases:              {r['total_bp']:,} bp ({r['total_bp']/1e6:.2f} Mb)\n")
            out.write(f"  Estimated Fold Coverage:  {r['coverage']:.1f}x (assumed {GENOME_SIZE_BP/1e6:.1f} Mb genome)\n")
            out.write(f"  Read Length N50:          {r['n50']:,} bp (L50 = {r['l50']:,})\n")
            out.write(f"  Read Length N90:          {r['n90']:,} bp (L90 = {r['l90']:,})\n")
            out.write(f"  Median Read Length:       {r['median_len']:,.1f} bp\n")
            out.write(f"  Mean Read Length:         {r['mean_len']:,.1f} bp\n")
            out.write(f"  Longest Read:             {r['max_len']:,} bp\n")
            out.write(f"  Shortest Read:            {r['min_len']:,} bp\n")
            out.write(f"  Mean Sampled Phred Q:     {r['mean_q']:.1f}\n")
            out.write("  Read Length Breakdown:\n")
            for b_name, b_count in r['buckets'].items():
                pct = (b_count / r['read_count']) * 100
                out.write(f"    {b_name:<12}: {b_count:>7,} reads ({pct:>5.1f}%)\n")
            out.write("\n")
            
    print(f"Summary report written to {txt_report_path}")
    
    # Plot Read Length Distributions
    fig, axes = plt.subplots(1, len(results), figsize=(6 * len(results), 5), sharey=False)
    if len(results) == 1:
        axes = [axes]
        
    for ax, r in zip(axes, results):
        # Clip very long tails for visualization clarity up to 99th percentile or 50kb
        lens_kb = r['lengths'] / 1000.0
        ax.hist(lens_kb, bins=50, range=(0, 60), color='#1f77b4', edgecolor='black', alpha=0.7)
        ax.axvline(r['n50']/1000.0, color='red', linestyle='--', linewidth=2, label=f"N50 = {r['n50']/1000.0:.1f} kb")
        ax.axvline(r['median_len']/1000.0, color='orange', linestyle=':', linewidth=2, label=f"Median = {r['median_len']/1000.0:.1f} kb")
        ax.set_title(f"{r['filename']}\n({r['read_count']:,} reads, {r['total_bp']/1e6:.1f} Mb)", fontsize=11, fontweight='bold')
        ax.set_xlabel("Read Length (kb)", fontsize=10)
        ax.set_ylabel("Read Count", fontsize=10)
        ax.legend(loc='upper right', fontsize=9)
        ax.grid(axis='y', alpha=0.3)
        
    plt.tight_layout()
    plot_path = os.path.join(out_dir, "long_read_length_distributions.png")
    plt.savefig(plot_path, dpi=300)
    plt.close()
    print(f"Distribution plot saved to {plot_path}")

if __name__ == "__main__":
    main()

