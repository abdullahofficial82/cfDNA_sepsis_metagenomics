# cfDNA sepsis metagenomics

An open, reproducible pipeline for detecting pathogens in **plasma cell-free DNA (cfDNA)** sequencing data from patients with suspected bloodstream infection, built with open-source tools and tested on two public datasets.

**Author:** Muhammad Abdullah Hassan · [abdullahofficial82.github.io](https://abdullahofficial82.github.io) · December 2026

## Summary

- **Illumina (Karius study):** in 6 blood-culture-confirmed sepsis patients, the pipeline detects the blood-culture pathogen in **5 of 6** (4 at species level, 1 at species-complex level), after removing reagent contaminants that also appear in 4 healthy donors.
- **Nanopore (Aalborg study):** an independent re-analysis of the deposited reads recovers **14 of 24** pathogens reported in the paper at species or genus level (9 at species level).
- Main limitation: short reads and a size-capped 8 GB Kraken2 database lose low-abundance pathogens (see [Limitations](#limitations)).

## Data

| Dataset | Accession | What it is | Analysed here |
|---|---|---|---|
| Karius | [PRJNA507824](https://www.ebi.ac.uk/ena/browser/view/PRJNA507824) | Illumina NextSeq, 75 bp single-end plasma cfDNA; human reads removed before deposition (Blauwkamp et al., *Nat Microbiol* 2019) | 10 runs: 6 septic patients with blood-culture-confirmed pathogens, 4 healthy donors |
| Aalborg Nanopore | [PRJNA1108520](https://www.ebi.ac.uk/ena/browser/view/PRJNA1108520) | Oxford Nanopore R10.4.1 plasma cfDNA; only microbial reads from mNGS-positive patients deposited (Nielsen et al., *Microbiol Spectr* 2025) | all 23 runs |

Septic/healthy labels for the Karius runs come from the public re-analysis by Tan et al. (*Microb Genom* 2021; [karius_parsed_metadata.csv](https://github.com/cednotsed/Polymicrobial-Signature-of-Sepsis)), which corresponds to Table S5 of the Karius study.

## Pipeline

| Step | Script | What it does | Runs on |
|---|---|---|---|
| 01 | `01_fetch_metadata.py` | Run metadata from ENA | any |
| 01b | `01b_select_samples.py` | Septic/healthy labels; sample selection from `config.yaml` | any |
| 02 | `02_download_reads.py` | FASTQ download from ENA with MD5 check and retries | any |
| 03 | `03_qc.py` | Read QC: length, N50, quality, GC, duplicates | any |
| 04 | `04_classify_kraken2.py` | Kraken2 v2.17.1, PlusPF-8 database (Oct 2026), confidence 0.1, minimizer data | Linux (Colab) |
| 05 | `05_abundance_bracken.py` | Bracken species abundance (Karius); Kraken2 counts for Nanopore | Linux (Colab) |
| 06 | `06_call_pathogens.py` | Pathogen calls vs. healthy controls; scorecard vs. blood culture | any |
| 07 | `07_figures.py` | Heatmap and filtering figures | any |
| 08 | `08_compare_nanopore_paper.py` | Nanopore re-analysis vs. the paper's Table 2 | any |

**Pathogen calling (step 06).** A species is called in a septic sample when it has (1) ≥ 3 reads, (2) ≥ 20 distinct minimizers, so the reads are spread over the genome rather than one region, and (3) a reads-per-million level ≥ 10× the highest level in any healthy control, or is absent from all controls. Thresholds are in `config.yaml`.

## Results

### Read quality

| Dataset | Reads per run | Read length | Mean read quality | Notes |
|---|---|---|---|---|
| Karius | 461k–775k | 75 bp | Q29.7–32.2 (93–96% bases ≥ Q30) | 14–36% duplicate reads, as expected for low-input cfDNA |
| Nanopore | 6–6,489 | median 47–86 bp | Q23.7–27.9 | short reads reflect short cfDNA fragments |

### Karius: septic patients vs. blood culture

| Blood-culture pathogen | Result | Reads (distinct minimizers) | Also detected |
|---|---|---|---|
| *Escherichia coli* | ✅ species | 381 (160) | – |
| *Enterococcus faecalis* | ✅ species | 2,930 (230) | *E. coli*, 1,155 reads: a possible second pathogen not reported by blood culture |
| *Klebsiella pneumoniae* | ✅ species complex | *K. quasipneumoniae* 9,440 (1,316) | – |
| *Candida albicans* | ✅ species | 22 (137) | – |
| *Streptococcus pneumoniae* | ✅ species | 9 (77) | – |
| *Staphylococcus aureus* | ❌ missed | 7 reads at *Staphylococcus* genus only | *Rothia mucilaginosa*, *Limosilactobacillus fermentum* |

*Chryseobacterium indologenes* appeared in all 4 healthy donors (17–29 reads) and was removed as background, as were low-evidence hits with too few reads or minimizers. In the *S. pneumoniae* sample, 21 species with reads were reduced to 1 call.

![Heatmap of species across septic and healthy samples](results/figures/karius_heatmap.png)

![Effect of the calling rules on each septic sample](results/figures/karius_filtering.png)

### Nanopore: re-analysis vs. the published results

The 23 runs are the 23 mNGS-positive patients of Nielsen et al. 2025. SRA sample names are not linked to patient IDs, so the comparison is per pathogen across the cohort ([table](results/comparison/nanopore_vs_paper.tsv); reference findings transcribed in [reference/](reference/)).

| Result | Pathogens |
|---|---|
| Found at species level (9) | *E. coli* (7 of 13 patients), *S. epidermidis* (2/2), CMV, *P. aeruginosa*, *S. pneumoniae*, *Proteus mirabilis*, *Raoultella planticola*, *Pantoea dispersa*, *Leuconostoc pseudomesenteroides* |
| Found at genus level (5) | *Klebsiella* spp., *Serratia* spp., *Haemophilus*, *Clostridioides*, *Staphylococcus* (one run without *S. epidermidis*, consistent with the *S. aureus* case) |
| Family level only (3) | *Citrobacter koseri*, *Streptococcus anginosus*, KSHV |
| Not found (7) | *E. faecalis*, *E. faecium*, *H. pylori*, *Rothia dentocariosa*, *Veillonella atypica*, *Acinetobacter bereziniae*, *Brevibacterium paucivorans* |

For *E. coli*, 8 further runs have reads that Kraken2 could only place at the family level (Enterobacteriaceae).

## Limitations

- **Sensitivity.** Only 0.02–1.55% of Karius reads and 0–17% of Nanopore reads were classified. The 8 GB PlusPF database keeps only part of each genome's minimizers, which particularly affects short reads and low-abundance pathogens (the missed *S. aureus*; the paper's genus-level and missed findings). The published Nanopore analysis aligned reads to a larger reference with coverage checks, which explains part of the gap.
- **Species resolution.** Short reads separate close relatives poorly (*K. pneumoniae* vs. *K. quasipneumoniae*; *E. coli* reads stopping at Enterobacteriaceae).
- **Small cohort.** 6 septic and 4 healthy Karius samples; the results show that the approach works, not its accuracy at scale.
- **Reference.** Blood culture is an imperfect reference; extra detections (e.g. *E. coli* with *E. faecalis*) cannot be confirmed here.

**Next steps:** the full (uncapped) Kraken2 database or alignment-based confirmation of candidate species; genome-coverage checks; more healthy controls; process (negative) controls.

## How to run

**Local (Windows/macOS/Linux): steps 01–03 and 06–08**
```
python -m venv .venv
.venv\Scripts\activate          # Windows; macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
python scripts/01_fetch_metadata.py
python scripts/01b_select_samples.py
python scripts/02_download_reads.py --dataset karius --runs-file data/metadata/selected_samples.tsv
python scripts/02_download_reads.py --dataset albertsen_nanopore --all
python scripts/03_qc.py --dataset karius
```

**Google Colab: steps 01–05** (Kraken2 and Bracken need Linux): open `colab/run_classification.ipynb` and run all cells. It builds Kraken2 from source, downloads the database (~5.9 GB), runs the pipeline and returns `results.zip`. Then, locally:
```
python scripts/06_call_pathogens.py
python scripts/07_figures.py
python scripts/08_compare_nanopore_paper.py
```

## References

- Blauwkamp TA et al. Analytical and clinical validation of a microbial cell-free DNA sequencing test for infectious disease. *Nat Microbiol* 4:663–674 (2019).
- Nielsen ME, Søgaard KK, Karst SM, Krarup AL, Albertsen M, Nielsen HL. Application of rapid Nanopore metagenomic cell-free DNA sequencing to diagnose bloodstream infections: a prospective observational study. *Microbiol Spectr* 13:e03295-24 (2025).
- Tan CCS, Acman M, van Dorp L, Balloux F. Metagenomic evidence for a polymicrobial signature of sepsis. *Microb Genom* 7:000642 (2021).
- Wood DE, Lu J, Langmead B. Improved metagenomic analysis with Kraken 2. *Genome Biol* 20:257 (2019).
- Lu J, Breitwieser FP, Thielen P, Salzberg SL. Bracken: estimating species abundance in metagenomics data. *PeerJ Comput Sci* 3:e104 (2017).
