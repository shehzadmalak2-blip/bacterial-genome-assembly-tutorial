#!/usr/bin/env bash
# ==============================================================================
# Script: 04_assemble_short_reads_spades.sh
# Purpose: De novo bacterial genome assembly of cleaned Illumina paired-end reads 
#          (SRR8893090) using SPAdes assembler.
# Reference: Sydenham et al., Microbial Genomics 2019 (Table 2 benchmark)
# ==============================================================================

set -euo pipefail

# Project directory configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

TRIM_DIR="${BASE_DIR}/03_trimmed_reads/short_reads"
OUT_DIR="${BASE_DIR}/04_assemblies/short_reads_spades"
THREADS=6
MEMORY_GB=16

# Input trimmed reads
R1="${TRIM_DIR}/SRR8893090_1.trimmed.fastq.gz"
R2="${TRIM_DIR}/SRR8893090_2.trimmed.fastq.gz"

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify spades.py exists
if ! command -v spades.py &>/dev/null; then
    echo "[ERROR] 'spades.py' was not found on PATH." >&2
    echo "        Please ensure it is installed in the wgs environment: conda activate wgs" >&2
    exit 1
fi

# Verify input FASTQ files exist
if [ ! -f "${R1}" ] || [ ! -f "${R2}" ]; then
    echo "[ERROR] Trimmed short read files not found in ${TRIM_DIR}!" >&2
    echo "        Please run scripts/03_trim_short_reads.sh first." >&2
    exit 1
fi

# Clean previous partial runs if present
rm -rf "${OUT_DIR}"
mkdir -p "${OUT_DIR}"

echo "[$(date '+%H:%M:%S')] === Starting SPAdes De Novo Assembly ==="
echo "  Input Forward: ${R1}"
echo "  Input Reverse: ${R2}"
echo "  Output Dir:    ${OUT_DIR}"
echo "  Settings:      --only-assembler"
echo "  Threads:       ${THREADS}"

spades.py \
    -1 "${R1}" \
    -2 "${R2}" \
    -o "${OUT_DIR}" \
    -t "${THREADS}" \
    --only-assembler

echo ""
echo "[$(date '+%H:%M:%S')] SPAdes assembly finished!"
echo "=== Primary Output Files ==="
echo "  Contigs:   ${OUT_DIR}/contigs.fasta"
echo "  Scaffolds: ${OUT_DIR}/scaffolds.fasta"
echo "  Graph:     ${OUT_DIR}/assembly_graph_with_scaffolds.gfa"

ls -lh "${OUT_DIR}/contigs.fasta" "${OUT_DIR}/scaffolds.fasta"
