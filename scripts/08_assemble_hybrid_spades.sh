#!/usr/bin/env bash
# ==============================================================================
# Script: 08_assemble_hybrid_spades.sh
# Purpose: Hybrid de novo bacterial genome assembly of cleaned Illumina 
#          short reads (SRR8893090) and filtered Oxford Nanopore long reads 
#          (B_fragilis_S01_ONT_filtered) using hybridSPAdes.
# Reference: Antipov et al. (Bioinformatics 2016); Sydenham et al. (2019)
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

SHORT_TRIM_DIR="${BASE_DIR}/03_trimmed_reads/short_reads"
LONG_TRIM_DIR="${BASE_DIR}/03_trimmed_reads/long_reads"
OUT_DIR="${BASE_DIR}/04_assemblies/hybrid_spades"
THREADS=6

# Input files
R1="${SHORT_TRIM_DIR}/SRR8893090_1.trimmed.fastq.gz"
R2="${SHORT_TRIM_DIR}/SRR8893090_2.trimmed.fastq.gz"
ONT_READS="${LONG_TRIM_DIR}/B_fragilis_S01_ONT_filtered.fastq.gz"

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify spades.py exists
if ! command -v spades.py &>/dev/null; then
    echo "[ERROR] 'spades.py' was not found on PATH." >&2
    echo "        Please ensure it is installed in the wgs environment: conda activate wgs" >&2
    exit 1
fi

# Verify input FASTQ files exist
for f in "${R1}" "${R2}" "${ONT_READS}"; do
    if [ ! -f "${f}" ]; then
        echo "[ERROR] Required input file not found: ${f}" >&2
        exit 1
    fi
done

# Clean previous run if present
rm -rf "${OUT_DIR}"
mkdir -p "${OUT_DIR}"

echo "[$(date '+%H:%M:%S')] === Starting hybridSPAdes Assembly ==="
echo "  Short Reads Forward: ${R1}"
echo "  Short Reads Reverse: ${R2}"
echo "  Long Reads (ONT):    ${ONT_READS}"
echo "  Output Directory:    ${OUT_DIR}"
echo "  Threads:             ${THREADS}"
echo "  Strategy:            hybridSPAdes (--only-assembler, repeat resolution via ONT)"
echo ""

spades.py \
    -1 "${R1}" \
    -2 "${R2}" \
    --nanopore "${ONT_READS}" \
    -o "${OUT_DIR}" \
    -t "${THREADS}" \
    --only-assembler

echo ""
echo "[$(date '+%H:%M:%S')] hybridSPAdes assembly finished successfully!"
echo "=== Primary Hybrid Outputs ==="
echo "  Contigs:   ${OUT_DIR}/contigs.fasta"
echo "  Scaffolds: ${OUT_DIR}/scaffolds.fasta"
echo "  Graph:     ${OUT_DIR}/assembly_graph_with_scaffolds.gfa"
echo ""
ls -lh "${OUT_DIR}/contigs.fasta" "${OUT_DIR}/scaffolds.fasta"

