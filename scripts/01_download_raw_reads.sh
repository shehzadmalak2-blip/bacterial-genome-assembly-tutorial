#!/usr/bin/env bash
# ==============================================================================
# Script: 01_download_raw_reads.sh
# Purpose: Download raw Illumina, PacBio, and Oxford Nanopore reads for 
#          Bacteroides fragilis S01 (DCMSKEJBY0001B) via SRA using grabseqs.
# Reference: Microbial Genomics 2019 (mgen000312)
# ==============================================================================

set -euo pipefail

# Project directory configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
SHORT_DIR="${BASE_DIR}/01_raw_reads/short_reads"
LONG_DIR="${BASE_DIR}/01_raw_reads/long_reads"
THREADS=6

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify essential binaries exist
for tool in grabseqs fasterq-dump pigz; do
    if ! command -v "${tool}" &>/dev/null; then
        echo "[ERROR] Required tool '${tool}' was not found on PATH." >&2
        echo "        Please activate the wgs environment: conda activate wgs" >&2
        exit 1
    fi
done

mkdir -p "${SHORT_DIR}" "${LONG_DIR}"

# ------------------------------------------------------------------------------
# 1. Download Short Reads (Illumina MiSeq paired-end)
# ------------------------------------------------------------------------------
echo "[$(date '+%H:%M:%S')] === Step 1/2: Downloading Illumina Short Reads ==="
if [ -f "${SHORT_DIR}/SRR8893090_1.fastq.gz" ] && [ -f "${SHORT_DIR}/SRR8893090_2.fastq.gz" ]; then
    echo "  -> SRR8893090 already exists in ${SHORT_DIR}, skipping download."
else
    grabseqs sra -o "${SHORT_DIR}" -t "${THREADS}" -m "SRR8893090_metadata.csv" SRR8893090
fi

# ------------------------------------------------------------------------------
# 2. Download Long Reads (PacBio Sequel & Oxford Nanopore MinION)
# ------------------------------------------------------------------------------
echo "[$(date '+%H:%M:%S')] === Step 2/2: Downloading Long Reads ==="

# SRR8893091: PacBio Sequel
if [ -f "${LONG_DIR}/SRR8893091.fastq.gz" ]; then
    echo "  -> SRR8893091 (PacBio Sequel) already exists, skipping download."
else
    echo "  -> Downloading SRR8893091 (PacBio Sequel)..."
    grabseqs sra -o "${LONG_DIR}" -t "${THREADS}" -m "SRR8893091_metadata.csv" SRR8893091
fi

# SRR8893087: Oxford Nanopore MinION (Run 1)
if [ -f "${LONG_DIR}/SRR8893087.fastq.gz" ]; then
    echo "  -> SRR8893087 (Oxford Nanopore) already exists, skipping download."
else
    echo "  -> Downloading SRR8893087 (Oxford Nanopore)..."
    grabseqs sra -o "${LONG_DIR}" -t "${THREADS}" -m "SRR8893087_metadata.csv" SRR8893087
fi

# SRR8893086: Oxford Nanopore MinION (Run 2)
if [ -f "${LONG_DIR}/SRR8893086.fastq.gz" ]; then
    echo "  -> SRR8893086 (Oxford Nanopore) already exists, skipping download."
else
    echo "  -> Downloading SRR8893086 (Oxford Nanopore)..."
    grabseqs sra -o "${LONG_DIR}" -t "${THREADS}" -m "SRR8893086_metadata.csv" SRR8893086
fi

# ------------------------------------------------------------------------------
# Summary & Verification
# ------------------------------------------------------------------------------
echo ""
echo "[$(date '+%H:%M:%S')] All downloads completed successfully!"
echo "=== Short Reads ==="
ls -lh "${SHORT_DIR}"/*.fastq.gz
echo ""
echo "=== Long Reads ==="
ls -lh "${LONG_DIR}"/*.fastq.gz
