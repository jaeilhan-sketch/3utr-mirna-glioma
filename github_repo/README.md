# 3utr-mirna-glioma

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

## Recurrent 3'UTR Mutations Disrupt miRNA-Mediated Suppression of CLMP and AFF4 in Glioblastoma

---

## Abstract

Somatic mutations in 3' untranslated regions (3'UTRs) can ablate microRNA binding sites and thereby de-repress oncogene expression, yet this mechanism remains poorly characterized in glioma. Here we systematically identify recurrent 3'UTR mutations that disrupt predicted binding sites for the top 200 glioma-enriched miRNAs across TCGA GBM and LGG cohorts, and demonstrate that hotspot mutations at *CLMP* (chr11:123073397) and *AFF4* (chr5:132880996) are associated with loss of miR-424-5p/miR-503-5p-mediated suppression and significantly worse overall survival. Independent validation in the GLASS longitudinal cohort and CGGA transcriptomic data confirms that 3'UTR mutation carriers exhibit elevated target gene expression and altered drug response profiles, supporting a functional role for miRNA de-repression in glioma progression.

---

## Repository Structure

```
3utr-mirna-glioma/
├── README.md
├── environment.yml                  # Conda environment specification
├── config/
│   └── config.yaml                  # Analysis parameters and paths
├── docs/
│   └── data_download_guide.md       # Instructions for acquiring input data
└── scripts/                         # Analysis pipeline (symlinked or copied from project root)
    ├── 01_build_binding_site_db.py
    ├── 02_gencode_3utr_and_validation.py
    ├── 03_process_tcga_maf.py
    ├── 04_gene_level_analysis.py
    ├── 05_survival_analysis.py
    ├── 06_get_mirna_expression.py
    ├── 07_build_expanded_binding_site_db.py
    ├── 08_process_mutations_expanded.py
    ├── 09_gene_analysis_expanded.py
    ├── 10_validate_glass_cbioportal.py
    └── run_analysis.sh              # Master shell script to run all steps
```

The full project directory (not included in this repository) additionally contains:

```
data/           # Raw and processed input data (see Data Requirements below)
ref/            # Reference genome files (GENCODE, liftOver chain files)
results/        # Analysis outputs
logs/           # Per-script log files
manuscript/     # Manuscript drafts and supplementary materials
```

---

## Installation

### Prerequisites

- [conda](https://docs.conda.io/en/latest/) or [mamba](https://mamba.readthedocs.io/) (recommended)
- [bedtools](https://bedtools.readthedocs.io/) >= 2.30 (must be installed separately and available on `$PATH`, or placed in the conda environment bin)
- [liftOver](https://hgdownload.soe.ucsc.edu/admin/exe/) binary from UCSC (place in `ref/`)

### Create the conda environment

```bash
git clone https://github.com/<your-username>/3utr-mirna-glioma.git
cd 3utr-mirna-glioma

conda env create -f environment.yml
conda activate mirna_3utr
```

To verify the installation:

```bash
python -c "import pandas, numpy, scipy, matplotlib, seaborn, lifelines; print('All dependencies available')"
bedtools --version
```

### Install pybedtools

`pybedtools` is listed as a pip dependency in `environment.yml` and will be installed automatically. It requires a working `bedtools` installation on your system path:

```bash
# Ubuntu / Debian
sudo apt-get install bedtools

# macOS (Homebrew)
brew install bedtools

# Or via conda (recommended to keep within the environment)
conda activate mirna_3utr
conda install -c bioconda bedtools
```

---

## Data Requirements

Before running the pipeline, you must download the required input datasets. See [`docs/data_download_guide.md`](docs/data_download_guide.md) for detailed instructions.

> **Note:** TCGA whole-genome sequencing (WGS) somatic VCF files are **controlled-access** data. Access requires an approved dbGaP application (project accession: phs000178). Whole-exome sequencing (WXS) annotated MAF files are open-access and can be downloaded without approval.

| Dataset | Source | Access Level | Purpose |
|---------|--------|-------------|---------|
| TCGA-GBM / TCGA-LGG WXS MAF | GDC Data Portal | Open | Primary mutation calls |
| TCGA-GBM / TCGA-LGG WGS VCF | GDC Data Portal | Controlled (dbGaP) | High-sensitivity 3'UTR mutations |
| TCGA Clinical & RNA-seq | GDC Data Portal | Open | Survival and expression data |
| CGGA mRNA-seq (325 + 693) | cgga.org.cn | Free (registration) | Independent expression validation |
| GLASS | cBioPortal (`difg_glass`) | Open | Longitudinal mutation validation |
| CPTAC GBM proteomics | LinkedOmics / CPTAC portal | Open | Protein-level validation |
| TargetScan 8.0 | targetscan.org | Open | miRNA binding site predictions |
| GENCODE v47 GTF | gencodegenes.org | Open | 3'UTR coordinate annotation |
| hg19→hg38 chain file | UCSC | Open | Coordinate liftOver |

---

## Usage

### Quick start: run the full pipeline

```bash
conda activate mirna_3utr
bash scripts/run_analysis.sh
```

### Step-by-step execution

All scripts should be run from the **project root directory** (i.e., the parent of `scripts/`). Each script writes its output to `data/` or `results/` and logs to `logs/`.

---

#### Step 1 — Build miR-424/503 binding site database

```bash
python scripts/01_build_binding_site_db.py
```

Parses TargetScan 8.0 BED (hg19) and context score files for the miR-15/16/195/424/497 and miR-503 families, performs liftOver to hg38, and integrates predictions with GENCODE v47 3'UTR coordinates.

**Key outputs:**
- `data/binding_sites/mir424_binding_sites_hg38.bed`
- `data/binding_sites/mir503_binding_sites_hg38.bed`
- `data/binding_sites/binding_site_db.tsv`

---

#### Step 2 — Extract and validate GENCODE 3'UTR regions

```bash
python scripts/02_gencode_3utr_and_validation.py
```

Extracts 3'UTR intervals from the GENCODE v47 GTF, merges overlapping features, and validates coordinate consistency against TargetScan annotations.

**Key outputs:**
- `ref/gencode_v47_3utr_merged.bed`

---

#### Step 3 — Process TCGA somatic mutations

```bash
python scripts/03_process_tcga_maf.py

# WXS only (open-access):
python scripts/03_process_tcga_maf.py --wxs-only

# WGS only (controlled-access, requires dbGaP approval):
python scripts/03_process_tcga_maf.py --wgs-only

# Quick test with 10 files per source:
python scripts/03_process_tcga_maf.py --test
```

Intersects TCGA TCGA-GBM and TCGA-LGG somatic mutations (WXS MAF and/or WGS VCF) with 3'UTR regions and miR-424/503 binding sites.

**Key outputs:**
- `data/processed/glioma_binding_site_mutations.tsv`

---

#### Step 4 — Gene-level de-repression scoring

```bash
python scripts/04_gene_level_analysis.py
```

Computes a de-repression score (DS) for each gene based on binding site tier, site type (8mer/7mer-m8/7mer-A1/6mer), and mutation recurrence across samples. Ranks genes by aggregate DS.

**Key outputs:**
- `results/derepression_score_all_genes.tsv`
- `results/GBM_priority_genes.tsv`
- `results/LGG_priority_genes.tsv`
- `results/priority_genes_final.tsv`

---

#### Step 5 — Survival analysis (miR-424/503 binding site mutations)

```bash
python scripts/05_survival_analysis.py

# Force re-download of TCGA clinical data:
python scripts/05_survival_analysis.py --force-download

# Skip figure generation:
python scripts/05_survival_analysis.py --no-plots
```

Performs Kaplan-Meier and Cox proportional hazards analyses comparing overall survival between patients with and without 3'UTR binding site mutations, stratified by IDH status.

**Key outputs:**
- `results/survival/survival_analysis_results.tsv`
- `results/survival/survival_summary.tsv`
- `results/figures/survival/KM_*.png` / `.pdf`
- `results/figures/survival/forest_plot_cox_summary.png`

---

#### Step 6 — Retrieve glioma miRNA expression profiles

```bash
python scripts/06_get_mirna_expression.py
```

Downloads or processes TCGA miRNA-seq quantification files via the GDC API to derive a ranked list of the top 200 most highly expressed miRNAs in glioma.

**Key outputs:**
- `data/mirna_expression/top200_glioma_mirnas.tsv`

---

#### Step 7 — Build expanded binding site database (top 200 miRNAs)

```bash
python scripts/07_build_expanded_binding_site_db.py

# Force rebuild even if outputs exist:
python scripts/07_build_expanded_binding_site_db.py --force-rebuild
```

Extends the binding site database from miR-424/503 to all top 200 glioma-enriched miRNAs, performing liftOver and integration for each.

**Key outputs:**
- `data/binding_sites/expanded/binding_site_db_top200.tsv`
- `data/binding_sites/expanded/all_top200_mirna_hg38.bed`
- `data/binding_sites/expanded/db_stats.tsv`

---

#### Step 8 — Process TCGA mutations against expanded database

```bash
python scripts/08_process_mutations_expanded.py
```

Intersects all TCGA glioma somatic mutations with the top-200 miRNA binding site database, analogous to Step 3 but with expanded miRNA coverage.

**Key outputs:**
- `data/processed/expanded/glioma_binding_site_mutations_top200.tsv`

---

#### Step 9 — Gene-level analysis with expanded miRNA set

```bash
python scripts/09_gene_analysis_expanded.py
```

Recalculates de-repression scores using the full top-200 miRNA binding site database, identifies CLMP and AFF4 as top-ranked candidates, and validates expression and drug response associations.

**Key outputs:**
- `results/expanded/derepression_score_top200.tsv`
- `results/expanded/priority_genes_top200.tsv`
- `results/figures/expanded/`

---

#### Step 10 — GLASS validation via cBioPortal API

```bash
python scripts/10_validate_glass_cbioportal.py
```

Queries the cBioPortal REST API (no authentication required) for the GLASS study (`difg_glass`) to validate 3'UTR mutation calls and retrieve matched expression data for longitudinal analysis.

**Key outputs:**
- `results/glass_cbioportal_validation.json`
- `logs/glass_cbioportal_validation.log`

---

## Key Outputs

| File | Description |
|------|-------------|
| `results/priority_genes_final.tsv` | Ranked list of genes with recurrent 3'UTR binding site mutations (miR-424/503) |
| `results/expanded/derepression_score_top200.tsv` | De-repression scores for top-200 miRNA analysis |
| `results/expanded/priority_genes_top200.tsv` | Final prioritized gene list including CLMP and AFF4 |
| `results/survival/survival_summary.tsv` | KM and Cox HR summary for all tested genes |
| `results/figures/survival/KM_CLMP_combined.pdf` | Kaplan-Meier curves for CLMP across cohorts |
| `results/figures/survival/KM_AFF4_combined.pdf` | Kaplan-Meier curves for AFF4 across cohorts |
| `results/figures/expanded/forest_plot_top200.pdf` | Forest plot of hazard ratios for top-ranked genes |
| `results/figures/survival/cgga_tcga_expression_validation.pdf` | CGGA/TCGA expression comparison |
| `results/figures/expanded/cptac_proteomics_CLMP_AFF4.pdf` | CPTAC proteomics validation for CLMP and AFF4 |

---

## Configuration

All analysis parameters are stored in [`config/config.yaml`](config/config.yaml). Key parameters include:

- `top_n_mirnas`: number of miRNAs included in the expanded analysis (default: 200)
- `tier_weights` and `site_weights`: scoring weights for the de-repression score calculation
- `hotspot_positions`: genomic coordinates of the primary CLMP and AFF4 hotspot mutations
- `survival.pvalue_threshold`: significance threshold for survival associations (default: 0.05)

---

## Citation

If you use this code or data in your research, please cite:

> [Authors]. Recurrent 3'UTR Mutations Disrupt miRNA-Mediated Suppression of CLMP and AFF4 in Glioblastoma. *Genome Medicine*, 2026. DOI: [to be assigned upon publication]

---

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.

---

## Notes and Data Access

- **TCGA controlled-access data:** TCGA WGS somatic VCF files are distributed under controlled access. To download these files, you must submit a data access request through [dbGaP](https://dbgap.ncbi.nlm.nih.gov/) (accession phs000178) and obtain an approved authorization. Once approved, use your GDC Data Transfer Tool API token to authenticate downloads. Open-access WXS MAF files do not require dbGaP approval and can be downloaded directly from the [GDC Data Portal](https://portal.gdc.cancer.gov/).
- **Reproducibility:** All random seeds are fixed. Python package versions are pinned in `environment.yml` to ensure reproducibility.
- **Runtime:** The full pipeline requires approximately 4-8 hours on a standard workstation (16 cores, 64 GB RAM) depending on whether WGS data is included.
