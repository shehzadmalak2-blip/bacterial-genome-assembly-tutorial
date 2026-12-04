#!/usr/bin/env bash
# ==============================================================================
# Script: 11_assemble_hybrid_unicycler.sh
# Purpose: Complete hybrid de novo bacterial genome assembly using Unicycler
#          (combining cleaned Illumina short reads and filtered ONT long reads)
#          to circularize the B. fragilis S01 chromosome and plasmids.
# Reference: Wick et al. (PLoS Comput Biol 2017); Sydenham et al. (2019)
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

SHORT_TRIM_DIR="${BASE_DIR}/03_trimmed_reads/short_reads"
LONG_TRIM_DIR="${BASE_DIR}/03_trimmed_reads/long_reads"
OUT_DIR="${BASE_DIR}/04_assemblies/hybrid_unicycler"
THREADS=6

R1="${SHORT_TRIM_DIR}/SRR8893090_1.trimmed.fastq.gz"
R2="${SHORT_TRIM_DIR}/SRR8893090_2.trimmed.fastq.gz"
ONT_READS="${LONG_TRIM_DIR}/B_fragilis_S01_ONT_filtered.fastq.gz"

# Tools come from the active conda environment. Before running:  conda activate wgs_ext

# Pre-flight check: Verify unicycler exists
if ! command -v unicycler &>/dev/null; then
    echo "[ERROR] 'unicycler' was not found on PATH." >&2
    echo "        Please ensure it is installed in the wgs_ext environment: conda activate wgs_ext" >&2
    exit 1
fi

for f in "${R1}" "${R2}" "${ONT_READS}"; do
    if [ ! -f "${f}" ]; then
        echo "[ERROR] Required input file not found: ${f}" >&2
        exit 1
    fi
done

rm -rf "${OUT_DIR}"
mkdir -p "${OUT_DIR}"

echo "[$(date '+%H:%M:%S')] === Starting Unicycler Hybrid Assembly ==="
echo "  Short Reads Forward: ${R1}"
echo "  Short Reads Reverse: ${R2}"
echo "  Long Reads (ONT):    ${ONT_READS}"
echo "  Output Directory:    ${OUT_DIR}"
echo "  Threads:             ${THREADS}"
echo ""

unicycler \
    -1 "${R1}" \
    -2 "${R2}" \
    -l "${ONT_READS}" \
    -o "${OUT_DIR}" \
    -t "${THREADS}"

echo ""
echo "[$(date '+%H:%M:%S')] Unicycler hybrid assembly finished successfully!"
echo "=== Primary Unicycler Outputs ==="
echo "  Assembly FASTA: ${OUT_DIR}/assembly.fasta"
echo "  Assembly Graph: ${OUT_DIR}/assembly.gfa"
echo ""
ls -lh "${OUT_DIR}/assembly.fasta" "${OUT_DIR}/assembly.gfa"
grep "^>" "${OUT_DIR}/assembly.fasta" || true

