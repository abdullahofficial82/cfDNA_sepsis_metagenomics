# cfDNA sepsis metagenomics

Reproducible pathogen detection from plasma cell-free DNA (cfDNA) sequencing.

**Status:** work in progress.

## Datasets
| Dataset | Accession | Description |
|---|---|---|
| Karius (main) | PRJNA507824 | Illumina plasma cfDNA, sepsis patients vs healthy donors (Blauwkamp et al., *Nat Microbiol* 2019). 10 runs analysed: 6 blood-culture-confirmed septic, 4 healthy. |
| Aalborg Nanopore (re-analysis) | PRJNA1108520 | Nanopore plasma cfDNA from suspected bloodstream infections (Nielsen et al., *Microbiol Spectr* 2025); microbial reads only. |

## Pipeline
| Step | Script | Runs on |
|---|---|---|
| 01 | `01_fetch_metadata.py` - run metadata from ENA | Windows / any |
| 01b | `01b_select_samples.py` - septic/healthy labels, sample selection | Windows / any |
| 02 | `02_download_reads.py` - FASTQ download with MD5 check | Windows / any |
| 03 | `03_qc.py` - read QC (length, quality, GC, duplicates) | Windows / any |
| 04 | `04_classify_kraken2.py` - Kraken2 (PlusPF-8) classification | Linux (Colab) |
| 05 | `05_abundance_bracken.py` - Bracken species abundance | Linux (Colab) |

`colab/run_classification.ipynb` runs steps 01-05 on Google Colab.

## Setup (local)
```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```
