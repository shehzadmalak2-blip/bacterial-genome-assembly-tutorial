#!/usr/bin/env bash
# ==============================================================================
# Script: 05_evaluate_assembly_quast.sh
# Purpose: Evaluate assembly metrics (N50, contig count, genome size, GC%) 
#          of SPAdes de novo assembly using QUAST.
# ==============================================================================

set -euo pipefail

# Project directory configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

ASSEMBLY_DIR="${BASE_DIR}/04_assemblies/short_reads_spades"
CONTIGS="${ASSEMBLY_DIR}/contigs.fasta"
SCAFFOLDS="${ASSEMBLY_DIR}/scaffolds.fasta"
OUT_DIR="${BASE_DIR}/05_evaluation/spades_quast"
THREADS=6

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify quast exists
if ! command -v quast.py &>/dev/null && ! command -v quast &>/dev/null; then
    echo "[ERROR] 'quast' was not found on PATH." >&2
    echo "        Please ensure it is installed in the wgs environment: conda activate wgs" >&2
    exit 1
fi

QUAST_BIN="$(command -v quast.py || command -v quast)"

# Verify assembly files exist
if [ ! -f "${CONTIGS}" ]; then
    echo "[ERROR] Assembly file not found at ${CONTIGS}!" >&2
    echo "        Please run scripts/04_assemble_short_reads_spades.sh first." >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"

echo "[$(date '+%H:%M:%S')] === Starting QUAST Assembly Evaluation ==="
echo "  Input Contigs:   ${CONTIGS}"
echo "  Input Scaffolds: ${SCAFFOLDS}"
echo "  Output Dir:      ${OUT_DIR}"

"${QUAST_BIN}" \
    "${CONTIGS}" "${SCAFFOLDS}" \
    -o "${OUT_DIR}" \
    --threads "${THREADS}" \
    --min-contig 500 \
    --labels "SPAdes_Contigs,SPAdes_Scaffolds"

echo ""
echo "[$(date '+%H:%M:%S')] QUAST evaluation finished!"
echo "=== Reports ==="
echo "  Text Summary: ${OUT_DIR}/report.txt"
echo "  HTML Report:  ${OUT_DIR}/report.html"
cat "${OUT_DIR}/report.txt"
