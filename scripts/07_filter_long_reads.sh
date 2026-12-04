#!/usr/bin/env bash
# ==============================================================================
# Script: 07_filter_long_reads.sh
# Purpose: Quality and length filtering of Oxford Nanopore long reads
#          for Bacteroides fragilis S01 using Filtlong methodology
#          (Sydenham et al., Microbial Genomics 2019).
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

RAW_DIR="${BASE_DIR}/01_raw_reads/long_reads"
OUT_DIR="${BASE_DIR}/03_trimmed_reads/long_reads"
STATS_DIR="${OUT_DIR}/stats"

MIN_LENGTH=1000
MIN_QUALITY=7.0
KEEP_PERCENT=90
TARGET_BASES=500000000

# Tools come from the active conda environment. Before running:  conda activate wgs

mkdir -p "${OUT_DIR}" "${STATS_DIR}"

echo "[$(date '+%H:%M:%S')] === Starting Long Read Filtering (Filtlong Methodology) ==="
echo "  Input directory:  ${RAW_DIR}"
echo "  Output directory: ${OUT_DIR}"
echo "  Thresholds:"
echo "    - Minimum Length: ${MIN_LENGTH} bp (drops useless short fragments)"
echo "    - Minimum Mean Q: ${MIN_QUALITY} (drops ultra-noisy reads)"
echo "    - Keep Percent:   Top ${KEEP_PERCENT}% highest quality"
echo "    - Target Bases:   ${TARGET_BASES} bp (~500 Mb)"
echo ""

# Filter Oxford Nanopore Run 1 (SRR8893086)
python3 "${SCRIPT_DIR}/filter_long_reads.py" \
    -i "${RAW_DIR}/SRR8893086.fastq.gz" \
    -o "${OUT_DIR}/SRR8893086.filtered.fastq.gz" \
    --min_length "${MIN_LENGTH}" \
    --min_mean_q "${MIN_QUALITY}" \
    --keep_percent "${KEEP_PERCENT}" \
    --target_bases "${TARGET_BASES}"

# Filter Oxford Nanopore Run 2 (SRR8893087)
python3 "${SCRIPT_DIR}/filter_long_reads.py" \
    -i "${RAW_DIR}/SRR8893087.fastq.gz" \
    -o "${OUT_DIR}/SRR8893087.filtered.fastq.gz" \
    --min_length "${MIN_LENGTH}" \
    --min_mean_q "${MIN_QUALITY}" \
    --keep_percent "${KEEP_PERCENT}" \
    --target_bases "${TARGET_BASES}"

# Concatenate both filtered Nanopore runs into a single combined long-read dataset for hybrid assembly
# As specified in Sydenham et al.: "Concatenating reads from runs... as input for the assemblies"
COMBINED_ONT="${OUT_DIR}/B_fragilis_S01_ONT_filtered.fastq.gz"
echo "[$(date '+%H:%M:%S')] Concatenating filtered Nanopore runs into: ${COMBINED_ONT}..."
cat "${OUT_DIR}/SRR8893086.filtered.fastq.gz" "${OUT_DIR}/SRR8893087.filtered.fastq.gz" > "${COMBINED_ONT}"

# Generate comprehensive statistics on the filtered long reads
echo ""
echo "[$(date '+%H:%M:%S')] Calculating statistics for filtered long reads..."
python3 "${SCRIPT_DIR}/generate_long_read_stats.py" "${OUT_DIR}" "${STATS_DIR}"

echo ""
echo "[$(date '+%H:%M:%S')] Long Read Filtering complete!"
echo "=== Filtered Long Read Files ==="
ls -lh "${OUT_DIR}"/*.fastq.gz
echo ""
echo "=== Filtered Statistics Report ==="
cat "${STATS_DIR}/long_read_summary_report.txt"

