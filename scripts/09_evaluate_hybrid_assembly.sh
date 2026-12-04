#!/usr/bin/env bash
# ==============================================================================
# Script: 09_evaluate_hybrid_assembly.sh
# Purpose: Comprehensive QUAST evaluation comparing Short-Read Assembly 
#          vs. Hybrid Assembly (Short + ONT Long Reads) for B. fragilis S01.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

SHORT_SCAFFOLDS="${BASE_DIR}/04_assemblies/short_reads_spades/scaffolds.fasta"
HYBRID_CONTIGS="${BASE_DIR}/04_assemblies/hybrid_spades/contigs.fasta"
HYBRID_SCAFFOLDS="${BASE_DIR}/04_assemblies/hybrid_spades/scaffolds.fasta"
OUT_DIR="${BASE_DIR}/05_evaluation/comparative_hybrid_quast"
THREADS=6

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify quast exists
QUAST_BIN="$(command -v quast.py || command -v quast || echo "")"
if [ -z "${QUAST_BIN}" ]; then
    echo "[ERROR] 'quast' was not found on PATH." >&2
    echo "        Please ensure it is installed in the wgs environment: conda activate wgs" >&2
    exit 1
fi

# Verify input assembly files
for f in "${SHORT_SCAFFOLDS}" "${HYBRID_CONTIGS}" "${HYBRID_SCAFFOLDS}"; do
    if [ ! -f "${f}" ]; then
        echo "[ERROR] Assembly file not found: ${f}" >&2
        exit 1
    fi
done

mkdir -p "${OUT_DIR}"

echo "[$(date '+%H:%M:%S')] === Starting Comparative QUAST Evaluation ==="
echo "  1. Short-Reads SPAdes:  ${SHORT_SCAFFOLDS}"
echo "  2. HybridSPAdes Contigs:   ${HYBRID_CONTIGS}"
echo "  3. HybridSPAdes Scaffolds: ${HYBRID_SCAFFOLDS}"
echo "  Output Directory:       ${OUT_DIR}"
echo ""

"${QUAST_BIN}" \
    "${SHORT_SCAFFOLDS}" \
    "${HYBRID_CONTIGS}" \
    "${HYBRID_SCAFFOLDS}" \
    -o "${OUT_DIR}" \
    --threads "${THREADS}" \
    --min-contig 500 \
    --labels "Short_Reads_Only,Hybrid_Contigs,Hybrid_Scaffolds"

echo ""
echo "[$(date '+%H:%M:%S')] Comparative QUAST evaluation complete!"
echo "=== Reports ==="
echo "  Text Summary: ${OUT_DIR}/report.txt"
echo "  HTML Report:  ${OUT_DIR}/report.html"
echo ""
cat "${OUT_DIR}/report.txt"

