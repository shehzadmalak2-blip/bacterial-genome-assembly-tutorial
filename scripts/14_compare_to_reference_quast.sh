#!/usr/bin/env bash
# ==============================================================================
# Script: 14_compare_to_reference_quast.sh
# Purpose: Compare our short-read and hybrid assemblies with the published
#          S01 genome using QUAST (genome fraction, mismatches, misassemblies).
# Requires: steps 04, 08 and 13.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

REF="${BASE_DIR}/07_reference_genome/GCA_000710365.3_ASM71036v3_genomic.fna"
SHORT="${BASE_DIR}/04_assemblies/short_reads_spades/scaffolds.fasta"
HYBRID="${BASE_DIR}/04_assemblies/hybrid_spades/scaffolds.fasta"
OUT_DIR="${BASE_DIR}/05_evaluation/vs_published_reference_quast"
THREADS=6

# Tools come from the active conda environment. Before running:  conda activate wgs
if ! command -v quast.py &>/dev/null; then
    echo "[ERROR] 'quast.py' not found. Run: conda activate wgs" >&2
    exit 1
fi

for f in "${REF}" "${SHORT}" "${HYBRID}"; do
    if [ ! -f "${f}" ]; then
        echo "[ERROR] Required input file not found: ${f}" >&2
        exit 1
    fi
done

quast.py -r "${REF}" -o "${OUT_DIR}" -t "${THREADS}" \
    -l Short_Reads_Only,Hybrid_SPAdes \
    "${SHORT}" "${HYBRID}"

echo ""
grep -E 'Assembly|# contigs  |Genome fraction|# misassemblies|# mismatches per|# indels per|NA50' "${OUT_DIR}/report.txt"
