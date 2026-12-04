#!/usr/bin/env bash
# ==============================================================================
# Script: 06_qc_long_reads.sh
# Purpose: Comprehensive Quality Control of long-read sequencing data 
#          (Oxford Nanopore SRR8893086, SRR8893087 & PacBio SRR8893091)
#          using FastQC, MultiQC, and custom long-read metrics extraction.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

READS_DIR="${BASE_DIR}/01_raw_reads/long_reads"
QC_BASE_DIR="${BASE_DIR}/02_qc/long_reads"
FASTQC_DIR="${QC_BASE_DIR}/fastqc"
MULTIQC_DIR="${QC_BASE_DIR}/multiqc"
STATS_DIR="${QC_BASE_DIR}/stats"
THREADS=6

# Set matplotlib config dir to /tmp to avoid permission warnings
export MPLCONFIGDIR="/tmp/matplotlib_$$"
mkdir -p "${MPLCONFIGDIR}"

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify essential binaries exist
for tool in fastqc multiqc python3; do
    if ! command -v "${tool}" &>/dev/null; then
        echo "[ERROR] Required tool '${tool}' was not found on PATH." >&2
        echo "        Please ensure it is installed in the wgs environment: conda activate wgs" >&2
        exit 1
    fi
done

# Verify input FASTQ files exist
FILES=(
    "${READS_DIR}/SRR8893086.fastq.gz"
    "${READS_DIR}/SRR8893087.fastq.gz"
    "${READS_DIR}/SRR8893091.fastq.gz"
)

for f in "${FILES[@]}"; do
    if [ ! -f "${f}" ]; then
        echo "[ERROR] Long read file not found: ${f}" >&2
        echo "        Please ensure Phase 1 download completed successfully." >&2
        exit 1
    fi
done

mkdir -p "${FASTQC_DIR}" "${MULTIQC_DIR}" "${STATS_DIR}"

# ------------------------------------------------------------------------------
# 1. Run FastQC (with 4GB Java Heap for long read support)
# ------------------------------------------------------------------------------
echo "[$(date '+%H:%M:%S')] === Step 1/3: Running FastQC on Long Reads ==="
echo "  Input directory:  ${READS_DIR}"
echo "  Output directory: ${FASTQC_DIR}"
echo "  Memory allocated: 4096 MB"

for f in "${FILES[@]}"; do
    fname="$(basename "${f}")"
    prefix="${fname%%.*}"
    if [ -f "${FASTQC_DIR}/${prefix}_fastqc.html" ]; then
        echo "  [SKIP] FastQC report already exists for ${fname}"
    else
        echo "  Running FastQC on ${fname}..."
        fastqc -t 2 --memory 4096 --outdir "${FASTQC_DIR}" "${f}"
    fi
done

# ------------------------------------------------------------------------------
# 2. Run MultiQC
# ------------------------------------------------------------------------------
echo ""
echo "[$(date '+%H:%M:%S')] === Step 2/3: Generating Consolidated MultiQC Report ==="
echo "  Input:   ${FASTQC_DIR}"
echo "  Output:  ${MULTIQC_DIR}"

multiqc "${FASTQC_DIR}" -o "${MULTIQC_DIR}" --title "B_fragilis_Long_Reads_Raw_QC" -f

# ------------------------------------------------------------------------------
# 3. Generate Long Read N50 and Distribution Metrics
# ------------------------------------------------------------------------------
echo ""
echo "[$(date '+%H:%M:%S')] === Step 3/3: Calculating Long Read Length & N50 Metrics ==="
python3 "${SCRIPT_DIR}/generate_long_read_stats.py" "${READS_DIR}" "${STATS_DIR}"

# Clean temporary matplotlib config
rm -rf "${MPLCONFIGDIR}"

# ------------------------------------------------------------------------------
# Summary & Output Locations
# ------------------------------------------------------------------------------
echo ""
echo "[$(date '+%H:%M:%S')] Long Read Quality Control complete!"
echo "=== Generated Reports & Metrics ==="
echo "  Summary Report:"
cat "${STATS_DIR}/long_read_summary_report.txt"
echo ""
echo "  FastQC Reports:"
ls -lh "${FASTQC_DIR}"/*.html
echo ""
echo "  MultiQC Interactive Report:"
ls -lh "${MULTIQC_DIR}"/*.html
echo ""
echo "  Distribution Plot:"
ls -lh "${STATS_DIR}"/long_read_length_distributions.png
