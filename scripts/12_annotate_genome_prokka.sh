#!/usr/bin/env bash
# ==============================================================================
# Script: 12_annotate_genome_prokka.sh
# Purpose: Whole-genome structural and functional annotation of the completed
#          Bacteroides fragilis S01 hybrid assembly using Prokka.
# Reference: Seemann (Bioinformatics 2014); Sydenham et al. (2019)
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

UNICYCLER_FASTA="${BASE_DIR}/04_assemblies/hybrid_unicycler/assembly.fasta"
HYBRIDSPADES_FASTA="${BASE_DIR}/04_assemblies/hybrid_spades/scaffolds.fasta"
OUT_DIR="${BASE_DIR}/06_amr_annotation/prokka_annotation"
PREFIX="B_fragilis_S01"
THREADS=6

# Tools come from the active conda environment. Before running:  conda activate wgs_ext

# Pre-flight check: Verify prokka exists
if ! command -v prokka &>/dev/null; then
    echo "[ERROR] 'prokka' was not found on PATH." >&2
    echo "        Please ensure it is installed in the wgs_ext environment: conda activate wgs_ext" >&2
    exit 1
fi

# Prefer Unicycler circularized assembly if available; fall back to hybridSPAdes
if [ -f "${UNICYCLER_FASTA}" ]; then
    INPUT_FASTA="${UNICYCLER_FASTA}"
elif [ -f "${HYBRIDSPADES_FASTA}" ]; then
    INPUT_FASTA="${HYBRIDSPADES_FASTA}"
else
    echo "[ERROR] No hybrid assembly FASTA found!" >&2
    exit 1
fi

rm -rf "${OUT_DIR}"

echo "[$(date '+%H:%M:%S')] === Starting Prokka Whole-Genome Annotation ==="
echo "  Input Assembly: ${INPUT_FASTA}"
echo "  Output Dir:     ${OUT_DIR}"
echo "  Prefix:         ${PREFIX}"
echo "  Threads:        ${THREADS}"
echo ""

prokka \
    --outdir "${OUT_DIR}" \
    --prefix "${PREFIX}" \
    --genus Bacteroides \
    --species fragilis \
    --strain S01 \
    --cpus "${THREADS}" \
    --force \
    "${INPUT_FASTA}"

echo ""
echo "[$(date '+%H:%M:%S')] Prokka annotation complete!"
echo "=== Annotation Summary (${OUT_DIR}/${PREFIX}.txt) ==="
cat "${OUT_DIR}/${PREFIX}.txt"

