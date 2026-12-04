#!/usr/bin/env python3
"""
Script: 15_plot_genome_map.py
Purpose: Circular map of the published B. fragilis S01 genome (GCA_000710365.3):
         chromosome + 3 plasmids, with genes by strand, rRNA/tRNA, GC content,
         GC skew, resistance genes, and where our hybridSPAdes contigs align.
Inputs:  07_reference_genome/*_genomic.fna, *_genomic.gff.gz,
         05_evaluation/vs_published_reference_quast/contigs_reports/all_alignments_Hybrid_SPAdes.tsv
Output:  07_reference_genome/S01_genome_map.png (+ .pdf)
Run:     conda activate wgs && python scripts/15_plot_genome_map.py  (after steps 13-14)
"""

import gzip
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF_DIR = os.path.join(BASE, "07_reference_genome")
FNA = os.path.join(REF_DIR, "GCA_000710365.3_ASM71036v3_genomic.fna")
GFF = os.path.join(REF_DIR, "GCA_000710365.3_ASM71036v3_genomic.gff.gz")
ALN = os.path.join(BASE, "05_evaluation", "vs_published_reference_quast",
                   "contigs_reports", "all_alignments_Hybrid_SPAdes.tsv")
OUT = os.path.join(REF_DIR, "S01_genome_map")

CHROM = "CP036546.1"
PLASMIDS = [("CP036547.1", "pBFS01_1"), ("CP036548.1", "pBFS01_2"), ("CP036549.1", "pBFS01_3")]

# Resistance genes and IS elements on the published genome.
# Positions from blastn of 06_amr_annotation/ref_genes/reference_amr_plasmids.fasta
# against the reference FASTA (evalue 1e-50, alignment > 500 bp).
FEATURES = {
    CHROM: [
        (778911, 783100, "IS1187 + erm(F) + tet(Q)\nclindamycin, tetracycline"),
        (1524773, 1527197, "tet(Q)\ntetracycline"),
        (3391086, 3392726, "bexB\nefflux pump"),
        (4001659, 4005478, "bexA\nefflux pump"),
        (5007705, 5010290, "IS1187 + cfiA\ncarbapenem"),
        (5182937, 5183964, "IS1187"),
    ],
    "CP036548.1": [(3277, 4761, "nimE + ISBf6\nmetronidazole")],
}

# Colors (reference categorical palette, light mode)
C_TEXT, C_TEXT2, C_GRID = "#191919", "#666666", "#d9d9d9"
C_NODE1, C_NODE2, C_FLIP = "#257de0", "#f47230", "#ec4647"
C_PLASMID_CONTIG = "#00b894"
C_CDS = "#8c8c8c"
C_RRNA, C_TRNA = "#6a4ce2", "#b3b3b3"
C_GC_HI, C_GC_LO = "#4d4d4d", "#bfbfbf"
C_SKEW_POS, C_SKEW_NEG = "#008a17", "#6a4ce2"


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def read_gff(path):
    feats = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("CDS", "rRNA", "tRNA"):
                continue
            feats.append((f[0], f[2], int(f[3]), int(f[4]), f[6]))
    return feats


def read_alignments(path):
    """Our hybrid contigs aligned to the reference (QUAST all_alignments)."""
    aln = []
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6 or not f[0].isdigit():
                continue
            s1, e1, s2, e2 = map(int, f[:4])
            node = "_".join(f[5].split("_")[:2])
            aln.append((f[4], min(s1, e1), max(s1, e1), node, s2 > e2))
    return aln


def gc_tracks(seq, window):
    n = len(seq) // window
    gc, skew = np.zeros(n), np.zeros(n)
    for i in range(n):
        w = seq[i * window:(i + 1) * window]
        g, c = w.count("G"), w.count("C")
        gc[i] = (g + c) / len(w)
        skew[i] = (g - c) / (g + c) if g + c else 0
    return gc, skew


def theta(pos, length):
    return 2 * np.pi * pos / length


def arc(ax, start, end, length, r0, height, color, **kw):
    t0 = theta(start, length)
    w = max(theta(end, length) - t0, 2 * np.pi / 3000)
    ax.bar(t0, height, width=w, bottom=r0, align="edge", color=color, linewidth=0, **kw)


def draw_genome(ax, rec_id, title, seq, feats, aln, window, label_r, big):
    L = len(seq)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 13.2)
    ax.axis("off")

    # Ring 1 (outer): where our hybridSPAdes contigs align
    for ref, s, e, node, _ in aln:
        if ref != rec_id:
            continue
        color = C_NODE1 if node == "NODE_1" else C_NODE2 if node == "NODE_2" else C_PLASMID_CONTIG
        arc(ax, s, e, L, 9.2, 0.55, color)
    if rec_id == CHROM:
        arc(ax, 2069131, 2082521, L, 9.2, 0.55, C_FLIP)  # segment flipped in our assembly

    # Rings 2-3: genes on + and - strand; ring 4: rRNA / tRNA
    for ref, ftype, s, e, strand in feats:
        if ref != rec_id:
            continue
        if ftype == "CDS":
            arc(ax, s, e, L, 8.55 if strand == "+" else 7.9, 0.55, C_CDS)
        else:
            arc(ax, s, e, L, 7.35, 0.4, C_RRNA if ftype == "rRNA" else C_TRNA)

    # Ring 5: GC content (deviation from mean); ring 6: GC skew
    gc, skew = gc_tracks(seq, window)
    t = theta(np.arange(len(gc)) * window, L)
    w = theta(window, L)
    dev = gc - gc.mean()
    dev_scale = 0.75 / max(np.abs(dev).max(), 1e-9)
    ax.bar(t, dev * dev_scale, width=w, bottom=6.4, align="edge", linewidth=0,
           color=np.where(dev >= 0, C_GC_HI, C_GC_LO))
    skew_scale = 0.75 / max(np.abs(skew).max(), 1e-9)
    ax.bar(t, skew * skew_scale, width=w, bottom=4.7, align="edge", linewidth=0,
           color=np.where(skew >= 0, C_SKEW_POS, C_SKEW_NEG))
    for r in (6.4, 4.7):
        ax.plot(np.linspace(0, 2 * np.pi, 400), [r] * 400, color=C_GRID, lw=0.6)

    # Position ticks
    step = 500_000 if L > 1e6 else (10_000 if L > 20_000 else 1_000)
    for p in range(0, L, step):
        tp = theta(p, L)
        ax.plot([tp, tp], [9.8, 9.95], color=C_TEXT2, lw=0.8)
        lab = f"{p / 1e6:.1f} Mb" if L > 1e6 else f"{p / 1e3:.0f} kb"
        if big or p % (step * 2) == 0:
            ax.text(tp, 10.35, lab, ha="center", va="center", fontsize=8 if big else 6.5, color=C_TEXT2)

    # Resistance gene labels
    for s, e, label in FEATURES.get(rec_id, []):
        tm = theta((s + e) / 2, L)
        ax.plot([tm, tm], [7.3, label_r - 0.35], color=C_TEXT, lw=0.9, clip_on=False)
        deg = np.degrees(tm) % 360
        ha = "left" if deg < 170 else "right" if deg > 190 else "center"
        ax.text(tm, label_r, label, ha=ha, va="center", fontsize=9 if big else 8,
                color=C_TEXT, fontweight="bold" if "\n" in label else "normal", linespacing=1.15,
                clip_on=False)

    # Center text
    ax.text(0, 0, f"{title}\n{L:,} bp\nGC {seq.count('G') / L * 100 + seq.count('C') / L * 100:.1f}%",
            ha="center", va="center", fontsize=15 if big else 9, color=C_TEXT, linespacing=1.4)


def main():
    seqs = read_fasta(FNA)
    feats = read_gff(GFF)
    aln = read_alignments(ALN)

    fig = plt.figure(figsize=(18, 12), facecolor="white")
    ax_c = fig.add_axes([0.03, 0.09, 0.60, 0.80], projection="polar")
    draw_genome(ax_c, CHROM, "Chromosome", seqs[CHROM], feats, aln, 5000, 11.4, True)

    for i, (pid, name) in enumerate(PLASMIDS):
        ax_p = fig.add_axes([0.68, 0.635 - i * 0.275, 0.26, 0.26], projection="polar")
        draw_genome(ax_p, pid, name, seqs[pid], feats, aln, 200, 11.6, False)

    fig.text(0.02, 0.965, "Bacteroides fragilis S01: complete genome", fontsize=20,
             color=C_TEXT, fontstyle="italic", fontweight="bold")
    fig.text(0.02, 0.935, "Published assembly GCA_000710365.3 (Sydenham et al. 2019), "
             "with our hybridSPAdes contigs aligned on the outer ring", fontsize=12, color=C_TEXT2)

    rings = [
        Patch(color=C_NODE1, label="Ring 1: our NODE_1"),
        Patch(color=C_NODE2, label="Ring 1: our NODE_2"),
        Patch(color=C_FLIP, label="Ring 1: 13 kb segment flipped in our assembly"),
        Patch(color=C_PLASMID_CONTIG, label="Ring 1: our plasmid contigs (NODE_3-5)"),
        Patch(color=C_CDS, label="Rings 2-3: genes, forward / reverse strand"),
        Patch(color=C_RRNA, label="Ring 4: rRNA operons"),
        Patch(color=C_TRNA, label="Ring 4: tRNA"),
        Patch(color=C_GC_HI, label="Ring 5: GC content above average"),
        Patch(color=C_GC_LO, label="Ring 5: GC content below average"),
        Patch(color=C_SKEW_POS, label="Ring 6: GC skew positive"),
        Patch(color=C_SKEW_NEG, label="Ring 6: GC skew negative"),
    ]
    fig.legend(handles=rings, loc="lower left", bbox_to_anchor=(0.015, 0.0), ncol=4,
               frameon=False, fontsize=9.5, labelcolor=C_TEXT, handlelength=1.2)

    fig.savefig(OUT + ".png", dpi=200)
    fig.savefig(OUT + ".pdf")
    print("Saved", OUT + ".png", "and", OUT + ".pdf")


if __name__ == "__main__":
    main()
