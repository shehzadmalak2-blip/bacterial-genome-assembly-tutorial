# Bacterial genome assembly tutorial: hybrid Illumina + Nanopore WGS of *Bacteroides fragilis*

A hands-on training project that takes a multidrug-resistant clinical isolate of *Bacteroides fragilis* from raw sequencing reads to an assembled genome and a list of its resistance genes. It reproduces the S01 results from:

> Sydenham TV, Overballe-Petersen S, Hasman H, Wexler H, Kemp M, Justesen US. Complete hybrid genome assembly of clinical multidrug-resistant *Bacteroides fragilis* isolates enables comprehensive identification of antimicrobial-resistance genes and plasmids. *Microbial Genomics* 2019;5. [doi:10.1099/mgen.0.000312](https://doi.org/10.1099/mgen.0.000312). The open-access PDF is in [`00Paper/`](00Paper/).

Each step is a short, commented script. Run them in order, open the outputs, and compare them with the results included in this repository.

## What you will learn

- Why short reads (Illumina) and long reads (Nanopore) are combined
- Read quality control with FastQC, MultiQC and fastp
- De novo assembly with SPAdes, and why repeats break assemblies
- Assembly metrics (N50, L50, genome fraction, misassemblies) with QUAST
- Finding resistance genes and the insertion sequences that switch them on, with BLAST
- Telling chromosome from plasmids by read depth
- Checking your own assembly against a published, closed genome

Read [`BIOINFORMATICS_LEARNING_GUIDE.md`](BIOINFORMATICS_LEARNING_GUIDE.md) alongside the scripts; it explains the biology and the reasoning behind each step. [`PIPELINE_NOTES.md`](PIPELINE_NOTES.md) records the results obtained at each phase.

## Data

All reads are public at NCBI SRA (BioProject [PRJNA244942](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA244942)). They are not stored here because of their size; step 01 downloads them (about 1 GB compressed).

| Run | Platform | Used for |
| :--- | :--- | :--- |
| SRR8893090 | Illumina MiSeq, paired-end | Short-read and hybrid assembly |
| SRR8893086, SRR8893087 | Oxford Nanopore MinION | Hybrid assembly |
| SRR8893091 | PacBio Sequel | Downloaded and QC'd only |

## Setup

Install [Miniforge](https://github.com/conda-forge/miniforge) (or any conda), then create the environment:

```bash
conda env create -f envs/wgs.yml
```

```bash
conda activate wgs
```

Steps 11 and 12 are optional and use a second environment (`conda env create -f envs/wgs_ext.yml`).

You need about 5 GB of free disk space. The project was developed on macOS with 12 CPU cores and 32 GB RAM; the scripts use 6 threads by default (`THREADS=` near the top of each script).

## Running the pipeline

Run each script from the project folder with the `wgs` environment active, for example `bash scripts/01_download_raw_reads.sh`.

| Step | Script | What it does | Output |
| :--- | :--- | :--- | :--- |
| 01 | `01_download_raw_reads.sh` | Download all reads from SRA | `01_raw_reads/` |
| 02 | `02_qc_short_reads.sh` | FastQC + MultiQC on Illumina reads | `02_qc/short_reads/` |
| 03 | `03_trim_short_reads.sh` | Adapter and quality trimming with fastp | `03_trimmed_reads/short_reads/` |
| 04 | `04_assemble_short_reads_spades.sh` | Illumina-only assembly (SPAdes) | `04_assemblies/short_reads_spades/` |
| 05 | `05_evaluate_assembly_quast.sh` | Assembly metrics (QUAST) | `05_evaluation/spades_quast/` |
| 06 | `06_qc_long_reads.sh` | QC and length statistics of long reads | `02_qc/long_reads/` |
| 07 | `07_filter_long_reads.sh` | Remove short and low-quality Nanopore reads | `03_trimmed_reads/long_reads/` |
| 08 | `08_assemble_hybrid_spades.sh` | Illumina + Nanopore hybrid assembly | `04_assemblies/hybrid_spades/` |
| 09 | `09_evaluate_hybrid_assembly.sh` | Compare short-read vs hybrid assembly | `05_evaluation/comparative_hybrid_quast/` |
| 10 | `10_run_amr_profiling.sh` | BLAST for resistance genes, IS elements, plasmids | `06_amr_annotation/` |
| 11 | `11_assemble_hybrid_unicycler.sh` | Optional: Unicycler assembly, as in the paper | `04_assemblies/hybrid_unicycler/` |
| 12 | `12_annotate_genome_prokka.sh` | Optional: gene annotation with Prokka | |
| 13 | `13_download_reference_genome.sh` | Download the paper's closed S01 genome | `07_reference_genome/` |
| 14 | `14_compare_to_reference_quast.sh` | Compare your assemblies with the published genome | `05_evaluation/vs_published_reference_quast/` |
| 15 | `15_plot_genome_map.py` | Circular genome map (`python scripts/15_plot_genome_map.py`) | `07_reference_genome/S01_genome_map.png` |

Steps 11 and 12 take much longer than the rest. Steps 13 and 14 cover the same ground by using the authors' published genome, so you can skip 11 and 12.

## Expected results

Your numbers should be close to these. The reports are in the folders listed above.

| | Short reads only | Hybrid (Illumina + Nanopore) | Published genome |
| :--- | :--- | :--- | :--- |
| Contigs (≥ 500 bp) | 79 | 5 | 4 (all circular) |
| N50 | 157,810 bp | 4,711,593 bp | 5,325,251 bp |
| Genome fraction vs published | 98.6% | 99.8% | |

Resistance genes found in the hybrid assembly (step 10), matching Table 5 of the paper:

| Gene | Resistance | Location |
| :--- | :--- | :--- |
| *cfiA* + upstream IS1187 | Carbapenems (meropenem) | Chromosome |
| *erm(F)* + upstream IS1187 | Clindamycin | Chromosome |
| *nimE* + ISBf6 | Metronidazole | Plasmid pBFS01_2 (8.3 kb) |
| *tet(Q)*, 2 copies | Tetracycline | Chromosome |

![Circular map of the S01 genome](07_reference_genome/S01_genome_map.png)

## Exercises

1. Open the fastp report. What fraction of reads passed, and what was the insert size?
2. In the comparative QUAST report, why does the hybrid assembly have fewer contigs? Look at where the short-read contigs end relative to the rRNA operons on the genome map.
3. Use the coverage values in the hybrid contig names to estimate how many copies of each plasmid a cell carries.
4. *cfiA* is present in many *B. fragilis* strains that are not carbapenem resistant. What in this genome explains the resistance?
5. QUAST reports a 13 kb inversion between your hybrid assembly and the published genome. Is it an assembly error or real biology? How could you test it with the long reads?

## Licence

Code and documentation: MIT (see [`LICENSE`](LICENSE)). The paper in `00Paper/` belongs to its authors and is distributed under CC BY.
