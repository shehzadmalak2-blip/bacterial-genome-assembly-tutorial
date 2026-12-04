#!/usr/bin/env bash
# ==============================================================================
# Script: 13_download_reference_genome.sh
# Purpose: Download the published, closed B. fragilis S01 genome from NCBI
#          (GCA_000710365.3, Sydenham et al. 2019): chromosome + 3 plasmids,
#          plus NCBI's PGAP gene annotation. Replaces running steps 11-12.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
OUT_DIR="${BASE_DIR}/07_reference_genome"

ACC="GCA_000710365.3_ASM71036v3"
URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/710/365/${ACC}"

mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}"

echo "[$(date '+%H:%M:%S')] Downloading ${ACC} from NCBI..."
for suffix in _genomic.fna.gz _genomic.gff.gz _assembly_report.txt; do
    curl -sSfO "${URL}/${ACC}${suffix}"
done
curl -sSf "${URL}/md5checksums.txt" -o md5checksums.txt

echo "[$(date '+%H:%M:%S')] Verifying checksums..."
for f in "${ACC}_genomic.fna.gz" "${ACC}_genomic.gff.gz"; do
    expected=$(grep "${f}" md5checksums.txt | awk '{print $1}')
    if command -v md5sum &>/dev/null; then
        actual=$(md5sum "${f}" | awk '{print $1}')
    else
        actual=$(md5 -q "${f}")
    fi
    if [ "${expected}" != "${actual}" ]; then
        echo "[ERROR] Checksum mismatch for ${f}" >&2
        exit 1
    fi
    echo "  ${f}: OK"
done

gunzip -kf "${ACC}_genomic.fna.gz"

echo ""
echo "Sequences:"
grep "^>" "${ACC}_genomic.fna"
