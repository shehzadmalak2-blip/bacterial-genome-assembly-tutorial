#!/usr/bin/env bash
# ==============================================================================
# Script: 02_qc_short_reads.sh
# Purpose: Run Quality Control (FastQC) and aggregate report (MultiQC) on raw 
#          Illumina paired-end reads (SRR8893090) for Bacteroides fragilis S01.
# ==============================================================================

set -euo pipefail

# Project directory configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

READS_DIR="${BASE_DIR}/01_raw_reads/short_reads"
QC_BASE_DIR="${BASE_DIR}/02_qc/short_reads"
FASTQC_DIR="${QC_BASE_DIR}/fastqc"
MULTIQC_DIR="${QC_BASE_DIR}/multiqc"
THREADS=6

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify essential binaries exist
for tool in fastqc multiqc; do
    if ! command -v "${tool}" &>/dev/null; then
        echo "[ERROR] Required tool '${tool}' was not found on PATH." >&2
        echo "        Please ensure it is installed in the wgs environment: conda activate wgs" >&2
        exit 1
    fi
done

# Verify input FASTQ files exist
R1="${READS_DIR}/SRR8893090_1.fastq.gz"
R2="${READS_DIR}/SRR8893090_2.fastq.gz"

if [ ! -f "${R1}" ] || [ ! -f "${R2}" ]; then
    echo "[ERROR] Short read files not found in ${READS_DIR}!" >&2
    echo "        Please run scripts/01_download_raw_reads.sh first." >&2
    exit 1
fi

mkdir -p "${FASTQC_DIR}" "${MULTIQC_DIR}"

# ------------------------------------------------------------------------------
# 1. Run FastQC
# ------------------------------------------------------------------------------
echo "[$(date '+%H:%M:%S')] === Step 1/2: Running FastQC on Short Reads ==="
echo "  Input 1: ${R1}"
echo "  Input 2: ${R2}"
echo "  Output:  ${FASTQC_DIR}"

fastqc -t "${THREADS}" --outdir "${FASTQC_DIR}" "${R1}" "${R2}"

# ------------------------------------------------------------------------------
# 2. Run MultiQC
# ------------------------------------------------------------------------------
echo ""
echo "[$(date '+%H:%M:%S')] === Step 2/2: Generating Consolidated MultiQC Report ==="
echo "  Input:   ${FASTQC_DIR}"
echo "  Output:  ${MULTIQC_DIR}"

multiqc "${FASTQC_DIR}" -o "${MULTIQC_DIR}" --title "SRR8893090_B_fragilis_Raw_QC" -f

# ------------------------------------------------------------------------------
# Summary & Output Locations
# ------------------------------------------------------------------------------
echo ""
echo "[$(date '+%H:%M:%S')] Quality Control complete!"
echo "=== Generated Reports ==="
echo "  FastQC Reports:"
ls -lh "${FASTQC_DIR}"/*.html
echo ""
echo "  MultiQC Interactive Report:"
ls -lh "${MULTIQC_DIR}"/*.html
