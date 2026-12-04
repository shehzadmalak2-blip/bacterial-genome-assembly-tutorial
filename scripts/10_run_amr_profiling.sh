#!/usr/bin/env bash
# ==============================================================================
# Script: 10_run_amr_profiling.sh
# Purpose: Comprehensive Antimicrobial Resistance (AMR) screening and 
#          plasmid profiling of the hybrid assembly of Bacteroides fragilis S01.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

ASSEMBLY="${BASE_DIR}/04_assemblies/hybrid_spades/scaffolds.fasta"
REF_GENES="${BASE_DIR}/06_amr_annotation/ref_genes/reference_amr_plasmids.fasta"
OUT_DIR="${BASE_DIR}/06_amr_annotation"
BLAST_DB_DIR="${OUT_DIR}/blast_db"
BLAST_TSV="${OUT_DIR}/amr_is_blast_results.tsv"

# Set matplotlib config dir to /tmp
export MPLCONFIGDIR="/tmp/matplotlib_amr_$$"
mkdir -p "${MPLCONFIGDIR}"

# Tools come from the active conda environment. Before running:  conda activate wgs

# Pre-flight check: Verify essential binaries exist
for tool in makeblastdb blastn python3; do
    if ! command -v "${tool}" &>/dev/null; then
        echo "[ERROR] Required tool '${tool}' was not found on PATH." >&2
        echo "        Please ensure it is installed in the wgs environment: conda activate wgs" >&2
        exit 1
    fi
done

# Verify input assembly and reference files
if [ ! -f "${ASSEMBLY}" ]; then
    echo "[ERROR] Hybrid assembly not found at ${ASSEMBLY}!" >&2
    echo "        Please run scripts/08_assemble_hybrid_spades.sh first." >&2
    exit 1
fi

if [ ! -f "${REF_GENES}" ]; then
    echo "[ERROR] Reference AMR genes file not found at ${REF_GENES}!" >&2
    exit 1
fi

mkdir -p "${BLAST_DB_DIR}"

# 1. Build BLAST Database
echo "[$(date '+%H:%M:%S')] === Step 1/3: Building BLAST Database from Hybrid Scaffolds ==="
makeblastdb -in "${ASSEMBLY}" -dbtype nucl -out "${BLAST_DB_DIR}/b_fragilis_s01_hybrid"

# 2. Run BLAST Search
echo ""
echo "[$(date '+%H:%M:%S')] === Step 2/3: Screening for AMR Genes & Insertion Sequences ==="
blastn \
    -query "${REF_GENES}" \
    -db "${BLAST_DB_DIR}/b_fragilis_s01_hybrid" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
    -out "${BLAST_TSV}"

# 3. Process Hits and Generate Schematic Diagrams
echo ""
echo "[$(date '+%H:%M:%S')] === Step 3/3: Characterizing Genomic Loci and Generating Figures ==="
python3 "${SCRIPT_DIR}/10_profile_amr_and_plasmids.py"

rm -rf "${MPLCONFIGDIR}"

echo ""
echo "[$(date '+%H:%M:%S')] AMR Profiling & Annotation complete!"
echo "=== Summary Report ==="
cat "${OUT_DIR}/amr_profile_summary.txt"
echo ""
echo "=== Genomic Loci Schematic Diagram ==="
ls -lh "${OUT_DIR}/amr_loci_schematic.png"

