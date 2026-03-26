# Data Download Guide

This guide describes how to acquire all datasets required to run the 3utr-mirna-glioma analysis pipeline. Place downloaded files in the subdirectories of `data/` as indicated. All paths are relative to the project root.

---

## 1. TCGA GBM and LGG Somatic Mutations (GDC Data Portal)

The pipeline uses two complementary TCGA mutation data types: open-access annotated MAF files from whole-exome sequencing (WXS) and controlled-access somatic VCF files from whole-genome sequencing (WGS).

### 1a. Open-access WXS annotated MAF files

WXS MuTect2-annotated MAF files for TCGA-GBM and TCGA-LGG are freely available without dbGaP approval.

1. Navigate to the [GDC Data Portal](https://portal.gdc.cancer.gov/).
2. Under **Repository**, filter by:
   - **Project:** TCGA-GBM, TCGA-LGG
   - **Data Category:** Simple Nucleotide Variation
   - **Data Type:** Masked Somatic Mutation
   - **Workflow Type:** MuTect2
3. Add all files to the cart and download the manifest (`gdc_manifest.txt`) and the files themselves using the [GDC Data Transfer Tool](https://gdc.cancer.gov/access-data/gdc-data-transfer-tool):
   ```bash
   gdc-client download -m gdc_manifest.txt -d data/tcga_maf/wxs_mutect2_annotated/
   ```
4. Save the manifest as `data/tcga_maf/wxs_mutect2_annotated_manifest.txt`.

### 1b. Controlled-access WGS somatic VCF files

WGS MuTect2 somatic VCFs provide higher sensitivity for 3'UTR mutations but require dbGaP authorization.

**Access requirements:** Submit a data access request through [dbGaP](https://dbgap.ncbi.nlm.nih.gov/) for accession **phs000178** (TCGA). Approval typically takes 4-6 weeks. Once approved, generate an API token from your GDC account profile page.

```bash
# Store your GDC API token (keep this file out of version control)
cp ~/Downloads/gdc-user-token.*.txt data/tcga_maf/gdc-token.txt

# Download WGS somatic VCFs using the token
gdc-client download -m data/tcga_maf/wgs_mutect2_manifest.txt \
    -t data/tcga_maf/gdc-token.txt \
    -d data/tcga_maf/wgs_mutect2/
```

### 1c. TCGA clinical and RNA-seq data

Clinical data (survival, IDH status) and RNA-seq quantification files are fetched automatically by scripts `05_survival_analysis.py` and `06_get_mirna_expression.py` via the GDC API. Manual download is not required. If you prefer to pre-download them, filter the GDC Repository by **Data Type:** Clinical Supplement and **Data Category:** Transcriptome Profiling for TCGA-GBM and TCGA-LGG.

---

## 2. CGGA mRNA-seq Expression Data

The Chinese Glioma Genome Atlas (CGGA) provides two independent mRNA-seq cohorts used for expression validation.

1. Go to [http://www.cgga.org.cn/download.jsp](http://www.cgga.org.cn/download.jsp).
2. Register for a free account if you have not already done so (registration is required for data access).
3. Download the following datasets:
   - **mRNA-seq batch 1 (325 samples):** `CGGA.mRNAseq_325.RSEM-genes.20210706.txt.zip`
   - **mRNA-seq batch 2 (693 samples):** `CGGA.mRNAseq_693.RSEM-genes.20210706.txt.zip`
   - Corresponding clinical annotation files for each cohort.
4. Place the unzipped files in `data/cgga/`.

---

## 3. GLASS Longitudinal Glioma Data (cBioPortal)

The GLASS Consortium dataset provides paired initial/recurrent tumor mutations for longitudinal validation. It is publicly accessible through cBioPortal with no authentication required.

The pipeline queries cBioPortal directly via its REST API (script `10_validate_glass_cbioportal.py`). To preview or manually download data:

1. Navigate to [https://www.cbioportal.org/study/summary?id=difg_glass](https://www.cbioportal.org/study/summary?id=difg_glass).
2. Data types available include somatic mutations, copy number alterations, and mRNA expression for paired primary/recurrent glioma samples.
3. For programmatic access, the cBioPortal API base URL is `https://www.cbioportal.org/api`. For example, to list available molecular profiles:
   ```bash
   curl -s "https://www.cbioportal.org/api/molecular-profiles?studyId=difg_glass" | python3 -m json.tool
   ```
4. No API token is needed. All GLASS data on cBioPortal is open-access.

---

## 4. CPTAC GBM Proteomics Data

CPTAC (Clinical Proteomic Tumor Analysis Consortium) GBM proteomics data are used to validate CLMP and AFF4 protein expression. Two access routes are available:

### Via LinkedOmics

1. Navigate to [http://linkedomics.org/data_download/CPTAC-GBM/](http://linkedomics.org/data_download/CPTAC-GBM/).
2. Download the proteomics quantification matrix (TMT-based, tumor vs. adjacent normal) and the accompanying clinical data file.
3. Place files in `data/cptac/`.

### Via CPTAC Data Portal (alternative)

1. Navigate to [https://proteomics.cancer.gov/data-portal](https://proteomics.cancer.gov/data-portal).
2. Select the **GBM** study and download the protein abundance matrix and clinical manifest.
3. No account is required for open-tier data.

---

## 5. Reference Files

### GENCODE v47 annotation

```bash
# Download GENCODE v47 comprehensive gene annotation (GRCh38)
wget -P ref/ \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz
```

### TargetScan 8.0 binding site predictions

1. Navigate to [https://www.targetscan.org/cgi-bin/targetscan/data_download.vert80.cgi](https://www.targetscan.org/cgi-bin/targetscan/data_download.vert80.cgi).
2. Download:
   - **Predicted target locations (BED, hg19):** `Predicted_Target_Locations.default_predictions.hg19.bed.zip`
   - **Context++ scores:** `Predicted_Targets_Context_Scores.default_predictions.txt.zip`
3. Place both ZIP archives (without extracting) in `data/binding_sites/`. The pipeline reads them directly from the archives.

### UCSC liftOver binary and chain file

```bash
# liftOver binary (Linux x86_64)
wget -P ref/ https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver
chmod +x ref/liftOver

# hg19 to hg38 chain file
wget -P ref/ https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
```

After downloading all files, verify the expected directory layout with:

```bash
ls data/binding_sites/ data/tcga_maf/ ref/
```

Then proceed to run the pipeline as described in the main [README](../README.md).
