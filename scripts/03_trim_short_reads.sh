#!/usr/bin/env bash
# ==============================================================================
# Script: 03_trim_short_reads.sh
# Purpose: Quality trimming, adapter clipping, and length filtering of 
#          Illumina paired-end reads (SRR8893090) using fastp.
# ==============================================================================

set -euo pipefail

# Project directory configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

RAW_DIR="${BASE_DIR}/01_raw_reads/short_reads"
OUT_DIR="${BASE_DIR}/03_trimmed_reads/short_reads"
THREADS=6

# Input files
R1_IN="${RAW_DIR}/SRR8893090_1.fastq.gz"
R2_IN="${RAW_DIR}/SRR8893090_2.fastq.gz"

# Output files
R1_OUT="${OUT_DIR}/SRR8893090_1.trimmed.fastq.gz"
R2_OUT="${OUT_DIR}/SRR8893090_2.trimmed.fastq.gz"
HTML_REPORT="${OUT_DIR}/fastp_report.html"
JSON_REPORT="${OUT_DIR}/fastp_report.json"

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify fastp exists
if ! command -v fastp &>/dev/null; then
    echo "[ERROR] 'fastp' was not found on PATH." >&2
    echo "        Please activate the wgs environment: conda activate wgs" >&2
    exit 1
fi

# Verify input FASTQ files exist
if [ ! -f "${R1_IN}" ] || [ ! -f "${R2_IN}" ]; then
    echo "[ERROR] Raw short read files not found in ${RAW_DIR}!" >&2
    echo "        Please run scripts/01_download_raw_reads.sh first." >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"

echo "[$(date '+%H:%M:%S')] === Starting Short Read Trimming with fastp ==="
echo "  Input Forward: ${R1_IN}"
echo "  Input Reverse: ${R2_IN}"
echo "  Output Dir:    ${OUT_DIR}"
echo "  Parameters:"
echo "    - Automatic PE adapter detection: ON"
echo "    - Sliding window trimming: 5' (cut_front) and 3' (cut_tail) at Q20"
echo "    - Minimum read length: 50 bp"
echo "    - Threads: ${THREADS}"

fastp \
    -i "${R1_IN}" \
    -I "${R2_IN}" \
    -o "${R1_OUT}" \
    -O "${R2_OUT}" \
    --detect_adapter_for_pe \
    --cut_front \
    --cut_tail \
    --cut_mean_quality 20 \
    --length_required 50 \
    --thread "${THREADS}" \
    --html "${HTML_REPORT}" \
    --json "${JSON_REPORT}" \
    --report_title "SRR8893090_B_fragilis_fastp_report"

echo ""
echo "[$(date '+%H:%M:%S')] fastp trimming complete!"
echo "=== Cleaned Reads ==="
ls -lh "${R1_OUT}" "${R2_OUT}"
echo ""
echo "=== QC HTML Report ==="
ls -lh "${HTML_REPORT}"
