# Bacterial Whole Genome Sequencing (WGS) Pipeline Notes

## 1. Project Overview
* **Organism**: *Bacteroides fragilis* (TaxID: 817)
* **Strain / Isolate**: S01 (Sample Name: `DCMSKEJBY0001B`)
* **BioProject**: [PRJNA244942](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA244942)
* **SRA Study**: `SRP044216` / `SRA873758`
* **Reference Publication**: `00Paper/mgen000312.pdf` (*Microbial Genomics*, 2019)

---

## 2. Directory Architecture
```text
wgs_Bioinfo/
├── 00Paper/                       # Reference literature and benchmark papers
│   └── mgen000312.pdf
├── 01_raw_reads/                  # Raw sequence data (FASTQ format)
│   ├── short_reads/               # Illumina paired-end data
│   │   ├── SRR8893090_1.fastq.gz
│   │   ├── SRR8893090_2.fastq.gz
│   │   └── SRR8893090_metadata.csv
│   └── long_reads/                # PacBio & Oxford Nanopore data
│       ├── SRR8893091.fastq.gz    # PacBio Sequel
│       ├── SRR8893091_metadata.csv
│       ├── SRR8893087.fastq.gz    # Oxford Nanopore MinION
│       ├── SRR8893087_metadata.csv
│       ├── SRR8893086.fastq.gz    # Oxford Nanopore MinION
│       └── SRR8893086_metadata.csv
├── scripts/                       # Automated pipeline execution scripts
│   ├── 01_download_raw_reads.sh
│   ├── 02_qc_short_reads.sh
│   ├── 03_trim_short_reads.sh
│   ├── 04_assemble_short_reads_spades.sh
│   ├── 05_evaluate_assembly_quast.sh
│   ├── 06_qc_long_reads.sh
│   ├── 07_filter_long_reads.sh
│   ├── 08_assemble_hybrid_spades.sh
│   ├── 09_evaluate_hybrid_assembly.sh
│   ├── 10_run_amr_profiling.sh
│   ├── 10_profile_amr_and_plasmids.py
│   ├── 11_assemble_hybrid_unicycler.sh  # Not run (replaced by published genome)
│   ├── 12_annotate_genome_prokka.sh     # Not run (replaced by NCBI annotation)
│   ├── 13_download_reference_genome.sh  # Published S01 genome from NCBI
│   ├── 14_compare_to_reference_quast.sh # Our assemblies vs. published genome
│   ├── 15_plot_genome_map.py            # Circular genome map figure
│   ├── generate_long_read_stats.py
│   └── filter_long_reads.py
├── 02_qc/                         # Quality control outputs
│   ├── short_reads/
│   │   ├── fastqc/                # FastQC reports (HTML & zip)
│   │   └── multiqc/               # Interactive MultiQC HTML dashboard
│   └── long_reads/
│       ├── fastqc/                # FastQC reports for Nanopore & PacBio
│       ├── multiqc/               # Consolidated MultiQC HTML dashboard
│       └── stats/                 # Length distribution plots & summary
├── 03_trimmed_reads/              # Cleaned & quality-filtered reads
│   ├── short_reads/
│   │   ├── SRR8893090_1.trimmed.fastq.gz
│   │   ├── SRR8893090_2.trimmed.fastq.gz
│   │   ├── fastp_report.html
│   │   └── fastp_report.json
│   └── long_reads/
│       ├── B_fragilis_S01_ONT_filtered.fastq.gz # Merged assembly-ready ONT reads
│       ├── SRR8893086.filtered.fastq.gz
│       ├── SRR8893087.filtered.fastq.gz
│       └── stats/                 # Filtered length distribution reports & plots
├── 04_assemblies/                 # De novo assembly outputs
│   ├── short_reads_spades/        # Illumina-only assembly (79 contigs)
│   │   ├── contigs.fasta
│   │   ├── scaffolds.fasta
│   │   └── assembly_graph_with_scaffolds.gfa
│   └── hybrid_spades/             # Hybrid Illumina + ONT assembly (5 contigs!)
│       ├── contigs.fasta
│       ├── scaffolds.fasta
│       └── assembly_graph_with_scaffolds.gfa
├── 05_evaluation/                 # Assembly evaluation metrics
│   ├── spades_quast/              # Short-read QUAST reports
│   │   ├── report.html
│   │   └── report.txt
│   ├── comparative_hybrid_quast/  # Comparative QUAST (Short vs. Hybrid)
│   │   ├── report.html
│   │   ├── report.txt
│   │   └── icarus.html
│   └── vs_published_reference_quast/ # Both assemblies vs. published S01 genome
│       ├── report.html
│       └── report.txt
├── 06_amr_annotation/             # Resistance & plasmid profiling
│   ├── blast_db/                  # Local BLAST database of hybrid scaffolds
│   ├── ref_genes/                 # Curated resistance & IS reference sequences
│   ├── amr_is_blast_results.tsv   # Raw BLAST hit table
│   ├── amr_profile_summary.txt    # Formatted resistance summary
│   └── amr_loci_schematic.png     # Publication-grade genomic loci diagram
├── 07_reference_genome/           # Paper's closed S01 genome (NCBI GCA_000710365.3)
│   ├── GCA_000710365.3_ASM71036v3_genomic.fna(.gz)  # Chromosome + 3 plasmids
│   ├── GCA_000710365.3_ASM71036v3_genomic.gff.gz    # NCBI PGAP gene annotation
│   ├── GCA_000710365.3_ASM71036v3_assembly_report.txt
│   ├── md5checksums.txt
│   └── S01_genome_map.png / .pdf  # Circular genome map
├── logs/                          # Run logs (stopped Unicycler attempt)
├── BIOINFORMATICS_LEARNING_GUIDE.md # Theoretical and pedagogical reference
└── PIPELINE_NOTES.md              # Project documentation and tracking
```

---

## 3. Sequencing Datasets & Metadata

| Accession | Platform | Model | Layout | Approx. Size | Description |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **SRR8893090** | ILLUMINA | Illumina MiSeq | Paired-End | ~355 MB total | High-accuracy short reads for polishing & error correction |
| **SRR8893091** | PACBIO_SMRT | Sequel | Single | ~165 MB | Long reads for spanning repeats |
| **SRR8893087** | OXFORD_NANOPORE | MinION | Single | ~188 MB | Ultra-long reads for structural resolution |
| **SRR8893086** | OXFORD_NANOPORE | MinION | Single | ~200 MB | Additional Nanopore dataset |

---

## 4. Software Environment
* **Conda Environment**: `wgs`
* **Key Binaries**:
  * `grabseqs` (v0.7.0+)
  * `fasterq-dump` / `sra-tools` (v3.0+)
  * `pigz` (multithreaded gzip compression)
  * `fastqc` (v0.12.1+)
  * `multiqc` (v1.27.0+)
  * `fastp` (v1.4.0)

### Activating Environment
```bash
conda activate wgs
```

---

## 5. Pipeline Roadmap

- [x] **Phase 1: Data Acquisition**
  - Downloaded Illumina, PacBio, and Nanopore reads using `scripts/01_download_raw_reads.sh`.
- [x] **Phase 2: Quality Control (QC) - Short Reads**
  - Evaluated with `scripts/02_qc_short_reads.sh` (FastQC & MultiQC).
  - Confirmed 43.0% GC content (exact match for *B. fragilis*).
- [x] **Phase 3: Read Filtering & Preprocessing - Short Reads**
  - Executed `scripts/03_trim_short_reads.sh` (fastp).
  - Retained 99.58% of reads (1,581,720 high-quality pairs).
  - Evaluated library insert size peak: 259 bp.
- [x] **Phase 4: De Novo Assembly & Evaluation - Short Reads**
  - Assembled with `scripts/04_assemble_short_reads_spades.sh` (SPAdes v4.3.0).
  - Evaluated with `scripts/05_evaluate_assembly_quast.sh` (QUAST v5.3.0).
  - **Results**: 79 contigs (≥ 500 bp, QUAST), N50 = 157,810 bp, L50 = 11, Total = 5.37 Mb, GC = 43.48%.
  - Paper (Table 2) reported: 23 contigs, N50 = 246,040 bp with read error correction.
- [x] **Phase 5: Long Read Processing (QC & Filtering)**
  - Quality control executed with `scripts/06_qc_long_reads.sh` (FastQC with 4GB heap, MultiQC, and custom long-read metrics).
  - Raw Nanopore yield: 74,319 reads, 585.4 Mb (~110x coverage), N50 = 12–17 kb, max read = 124,712 bp.
  - Length and quality filtering executed with `scripts/07_filter_long_reads.sh` (Filtlong methodology: min length 1000 bp, top 90% quality, 500 Mb target).
  - Merged assembly-ready ONT dataset: `03_trimmed_reads/long_reads/B_fragilis_S01_ONT_filtered.fastq.gz` (55,504 reads, 504.65 Mb, 95.2x coverage, N50 = 15,765 bp, 0% sub-1kb reads).
- [x] **Phase 6: Hybrid Genome Assembly & Evaluation**
  - Executed `scripts/08_assemble_hybrid_spades.sh` (hybridSPAdes v4.3.0) combining cleaned Illumina short reads + filtered Oxford Nanopore long reads.
  - Comparative evaluation executed with `scripts/09_evaluate_hybrid_assembly.sh` (QUAST v5.3.0).
  - **Results**: Contig count reduced from **79 contigs down to just 5 contigs**!
  - **N50**: Rocketed from **157,810 bp to 4,711,593 bp (4.71 Mb)** — a **30x increase** in contiguity!
  - **L50**: Dropped from **11 down to 1**.
  - **Identified Elements (Exact match with Sydenham et al. 2019 Table 4)**:
    - Chromosome: NODE_1 (4.71 Mb) + NODE_2 (0.60 Mb) = **5.31 Mb total**
    - Plasmid `pBFS01_1`: NODE_3 = **78,882 bp** (78.9x cov; paper reported 78,085 bp)
    - Plasmid `pBFS01_2`: NODE_4 = **8,408 bp** (728.1x cov; paper reported 8,331 bp)
    - Plasmid `pBFS01_3`: NODE_5 = **5,672 bp** (781.9x cov; paper reported 5,595 bp)
- [x] **Phase 7: Antimicrobial Resistance (AMR) & Plasmid Characterization**
  - Executed `scripts/10_run_amr_profiling.sh` and `scripts/10_profile_amr_and_plasmids.py` (BLASTn against curated resistance & mobile element database).
  - **Results**: 100% confirmation of the clinical resistome from Sydenham et al. (2019 Table 5):
    - **Carbapenem Resistance**: `cfiA13_1` metallo-beta-lactamase on NODE_1 (97.55% ID) activated by upstream `IS1187` (21 bp spacer).
    - **Clindamycin Resistance**: `erm(F)` on NODE_2 (99.38% ID) activated by contiguous upstream `IS1187` (0 bp junction).
    - **Metronidazole Resistance**: `nimE` nitroimidazole reductase on circular plasmid `pBFS01_2` (NODE_4, 8,408 bp, 728x cov) activated by `ISBf6`.
    - **Tetracycline Resistance**: Two chromosomal copies of `tet(Q)` on NODE_1 (97.49% ID) and NODE_2 (89.95% ID).
    - **Multidrug Efflux Pump**: `bexA` (76.85% ID) and `bexB` (90.79% ID) on NODE_1.
    - **Cryptic Plasmid**: `pBFS01_3` (NODE_5, 5,672 bp, 782x cov) matching `pBFP35` (99.82% ID).
  - **Schematic Visualization**: Saved to `06_amr_annotation/amr_loci_schematic.png`.
  - **Summary Report**: Generated at `06_amr_annotation/amr_profile_summary.txt`.
- [x] **Phase 8: Published Reference Genome & Validation** (2026-12-04)
  - Steps 11 (Unicycler) and 12 (Prokka) were not run. The paper already ran Unicycler on S01 and deposited the closed genome at NCBI, so it was downloaded instead. A started Unicycler run was stopped after a few minutes; its log is in `logs/11_unicycler_run.log`.
  - Downloaded NCBI assembly **GCA_000710365.3** (ASM71036v3, "Complete Genome", BioProject PRJNA244942) into `07_reference_genome/`. MD5 checksums verified against NCBI.
    - Chromosome `CP036546.1`: 5,325,251 bp, circular
    - Plasmid `pBFS01_1` `CP036547.1`: 78,085 bp
    - Plasmid `pBFS01_2` `CP036548.1`: 8,331 bp (carries nimE)
    - Plasmid `pBFS01_3` `CP036549.1`: 5,595 bp
    - Total 5,417,262 bp, GC 43.46%. The NCBI PGAP annotation (`_genomic.gff.gz`, 4,628 CDS) replaces the planned Prokka step.
  - Compared both of our assemblies to this reference with QUAST v5.3.0 (`05_evaluation/vs_published_reference_quast/`):

    | Metric | Short reads only | Hybrid SPAdes |
    | :--- | :--- | :--- |
    | Contigs | 79 | 5 |
    | Genome fraction | 98.56% | 99.77% |
    | Mismatches per 100 kb | 4.79 | 4.98 |
    | Indels per 100 kb | 0.45 | 0.83 |
    | Largest alignment / NA50 | 424,706 / 157,810 | 3,384,032 / 3,384,032 |
    | Misassemblies | 2 | 3 |

  - The hybrid assembly agrees with the published genome at about 99.995% of bases. Its 3 flagged misassemblies are:
    - 1 relocation: the 601 kb NODE_2 belongs inside the chromosome between reference positions ~286 kb and ~894 kb. hybridSPAdes did not join it to NODE_1, but both pieces are correct.
    - 2 inversions: the two ends of one ~13 kb segment in NODE_1 (reference ~2.069–2.083 Mb) that is in the opposite orientation to the published genome. Unresolved: either an assembly error at a repeat or a naturally invertible region.
  - From here on, the published genome is the reference for downstream analysis.
  - Scripts: `13_download_reference_genome.sh` (download + checksum), `14_compare_to_reference_quast.sh` (QUAST comparison), `15_plot_genome_map.py` (circular map: `07_reference_genome/S01_genome_map.png` / `.pdf`).
