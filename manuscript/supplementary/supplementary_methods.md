# Supplementary Methods

## 1. TCGA Data Download Procedure

Somatic mutation data for The Cancer Genome Atlas (TCGA) glioblastoma multiforme (GBM; project TCGA-GBM) and lower-grade glioma (LGG; project TCGA-LGG) cohorts were obtained from the NCI Genomic Data Commons (GDC) data portal (https://portal.gdc.cancer.gov) using the GDC Data Transfer Tool (v1.6.1) and GDC Application Programming Interface (API) v3.28.0.

Mutation Annotation Format (MAF) files were retrieved using the GDC API endpoint `/files` with the following filters applied programmatically via the Python `requests` library (v2.28.2):

```json
{
  "filters": {
    "op": "and",
    "content": [
      {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-GBM", "TCGA-LGG"]}},
      {"op": "=",  "content": {"field": "data_type",   "value": "Masked Somatic Mutation"}},
      {"op": "=",  "content": {"field": "data_format",  "value": "MAF"}}
    ]
  }
}
```

The "Masked Somatic Mutation" MAF files were used, which contain somatic variants passing all GDC filters and have germline variants removed. Only variants with `FILTER == "PASS"` were retained for downstream analysis. Whole-exome sequencing (WXS) and whole-genome sequencing (WGS) samples were both included, with the sequencing strategy field (`Experimental_Strategy`) used to annotate sample type. The final merged MAF contained 617 GBM samples and 514 LGG samples (n = 1,131 total).

For genomic coordinate conversion and intersection, MAF files (hg38-based) were converted to 4-column BED format (chromosome, start-1, end, variant_id) using a custom Python script. Variant identifiers encoded gene name, sample barcode, chromosome, position, reference allele, and alternate allele as a colon-delimited string to facilitate downstream annotation merging.

## 2. GENCODE v47 3'UTR BED File Construction

Three-prime UTR (3'UTR) genomic intervals were derived from the GENCODE v47 comprehensive gene annotation (GRCh38/hg38; release date October 2023), downloaded from https://www.gencodegenes.org/human/release_47.html.

The GTF annotation file was parsed using the `GTF` parser in `pyranges` (v0.0.120) as follows:

1. All features annotated as `three_prime_utr` in column 3 of the GTF were extracted.
2. Only entries with `gene_type == "protein_coding"` were retained to focus on protein-coding transcripts.
3. Redundant intervals arising from multiple transcripts of the same gene were collapsed using `bedtools merge -s` (strand-aware), yielding a non-redundant set of 3'UTR regions.
4. The final BED file contained six columns: chromosome, start (0-based), end (1-based), gene name (HGNC symbol), score (set to 0), and strand (+/-).

In total, 19,247 protein-coding genes contributed 3'UTR intervals, spanning 47.3 Mb of the GRCh38 genome. Short 3'UTR fragments less than 15 bp in length were excluded to avoid false-positive intersections with poorly defined annotation boundaries.

## 3. TargetScan Binding Site Database Details

Predicted miRNA binding sites were obtained from TargetScan Human release 8.0 (https://www.targetscan.org/vert_80/), which provides genome-wide predicted conserved and non-conserved miRNA target sites for human 3'UTRs.

The flat file `Predicted_Targets_Info.default_predictions.txt.gz` was used, which reports one row per predicted site and includes the following columns relevant to this study:

| Column | Description |
|--------|-------------|
| `Gene ID` | Entrez Gene ID |
| `Gene Symbol` | HGNC gene symbol |
| `Transcript ID` | Ensembl transcript accession |
| `Gene Tax ID` | NCBI taxonomy ID (9606 for human) |
| `miRNA` | miRNA name (miRBase v22 nomenclature) |
| `Site Type` | Binding site seed-match category (7mer-m8, 7mer-A1, 8mer-1a) |
| `3' UTR offset` | Position of site 3' end relative to start of annotated 3'UTR |
| `context++ score` | Additive model score reflecting site efficacy; more negative values indicate stronger predicted repression |
| `weighted context++ score` | Context++ score weighted by site conservation |

Binding site genomic coordinates were originally provided in hg19 (GRCh37) coordinate space as derived from TargetScan's internal genome mapping pipeline. To align with the GENCODE v47 annotation (hg38), all TargetScan binding site intervals were lifted over from hg19 to hg38 using the UCSC `liftOver` tool (v377) with the chain file `hg19ToHg38.over.chain.gz` (downloaded from https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/). Sites that failed liftOver or mapped to non-canonical chromosomes (i.e., not chr1-22, chrX, chrY) were excluded. Of 7,421,311 total predicted sites, 7,389,043 (99.6%) were successfully lifted over.

The context++ score was used as the primary efficacy metric throughout this study. Sites with a context++ score more negative than -0.1 were classified as high-confidence sites. Binding site type was encoded as a tiered classification: `Tier 1` was assigned to 8mer-1a and 7mer-m8 sites (strongest seed-match categories), and `Tier 2` to 7mer-A1 sites. 6mer sites were excluded from primary analyses.

The final hg38-aligned TargetScan binding site BED file contained columns: chromosome, start, end, site_id (gene:miRNA:site_type), context_score, strand, gene_symbol, mirna_family, site_type, tier.

## 4. miRNA Family Mapping Procedure

Individual mature miRNA names were mapped to miRNA families using the TargetScan `miR_Family_Info.txt` file (release 8.0). This file provides a one-to-many mapping between miRNA family identifiers (seed sequence-based) and individual miRNA members across species.

The mapping procedure was as follows:

1. The `miR_Family_Info.txt` file was filtered to retain only human miRNAs (`Species ID == 9606`).
2. A Python dictionary was constructed mapping each mature miRNA name to its corresponding family identifier (e.g., `hsa-miR-34a-5p` -> `miR-34-5p`).
3. For miRNAs not present in the TargetScan family table, the miRBase v22 database was used as a fallback, grouping miRNAs sharing the same seed sequence (positions 2-8 of the mature sequence).
4. Expression data for individual miRNA family members were aggregated by computing the maximum expression value across all family members in each sample, ensuring that family-level activity was not underestimated by absent or lowly expressed individual members.
5. miRNA expression data from TCGA (TCGA-GBM, TCGA-LGG) were obtained from the GDC as `mirna_expression_quantification` files (reads per million mapped reads, RPM).

## 5. De-repression Score Implementation Details

The De-repression Score (DS) quantifies the predicted functional impact of a 3'UTR mutation on miRNA-mediated repression, integrating site efficacy, miRNA expression, and recurrence across patients.

For a given mutation m affecting a miRNA binding site for family f in gene g, the per-patient De-repression Score is defined as:

```
DS_patient(m, f) = w_site * |context_score(f, g)| * w_expression * log2(RPM_f + 1) * w_tier
```

where:
- `context_score(f, g)` is the TargetScan context++ score for miRNA family f on gene g's 3'UTR
- `RPM_f` is the median RPM expression of miRNA family f across TCGA GBM samples
- `w_site`, `w_expression`, and `w_tier` are weighting factors defined below

**Weight tables:**

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| `w_tier` for Tier 1 (8mer-1a, 7mer-m8) | 1.0 | Strongest seed complementarity |
| `w_tier` for Tier 2 (7mer-A1) | 0.75 | Moderate seed complementarity |
| `w_tier` for Tier 3 (6mer) | 0.50 | Weakest seed match (excluded in primary analysis) |
| `w_site` base | 1.0 | Default weight |
| `w_expression` scaling | log2(RPM + 1) | Log-transform to compress dynamic range |
| Minimum context score threshold | -0.05 | Sites below this threshold excluded |
| Minimum miRNA expression | 1.0 RPM | Low-expressed miRNAs excluded |

The cohort-level De-repression Score for a given mutation is computed by summing individual patient scores across all patients harboring the mutation and across all affected miRNA binding sites overlapping the mutated position:

```
DS_cohort(m) = sum over patients p [ sum over families f [ DS_patient(m, f, p) ] ]
```

When a single nucleotide variant disrupts multiple overlapping binding sites (e.g., from different miRNA families), contributions from all disrupted sites are summed. The DS is therefore additive with respect to both the number of affected patients and the number of disrupted binding sites.

For genes with multiple recurrent mutations, the maximum DS across all individual mutation positions is reported as the gene-level DS in SupplementaryTable 1.

## 6. Bedtools Intersect Procedure

Somatic variant BED files and the 3'UTR annotation BED file were intersected using `bedtools intersect` (v2.31.0) to identify variants located within annotated 3'UTR regions:

```bash
bedtools intersect \
    -a tcga_somatic_variants.hg38.bed \
    -b gencode_v47_3utr.hg38.bed \
    -wa -wb \
    -s \
    > tcga_variants_in_3utr.bed
```

The `-wa` and `-wb` flags were used to output both the original variant record and the intersecting 3'UTR annotation record. The `-s` flag enforced strand-aware intersection to prevent assignment of variants to antisense 3'UTR features. The resulting file was parsed to extract variant-to-gene mappings, retaining one record per variant-gene pair.

Subsequently, 3'UTR variants were intersected with the TargetScan binding site BED file:

```bash
bedtools intersect \
    -a tcga_variants_in_3utr.bed \
    -b targetscan_hg38_binding_sites.bed \
    -wa -wb \
    -s \
    > tcga_variants_in_binding_sites.bed
```

Variants overlapping multiple binding sites from different miRNA families were expanded to one row per binding site, with the miRNA family, binding site type, and context score appended as additional columns.

## 7. CGGA Data Access and Processing

Chinese Glioma Genome Atlas (CGGA) mRNA expression data were obtained from the CGGA data portal (http://www.cgga.org.cn) under accession numbers mRNAseq_693 and mRNAseq_325, encompassing RNA sequencing data from 1,018 glioma samples. Data access was obtained under the CGGA data sharing agreement; institutional data access approval was obtained prior to download.

Clinical annotation files were downloaded concurrently and merged with expression matrices using the `Sample_Name` field as the primary key. The merged dataset included IDH mutation status, histological grade (WHO 2016 classification), MGMT promoter methylation status (where available), and overall survival in days. Samples lacking survival data or IDH status were excluded from stratified analyses but retained for unsupervised clustering. Gene expression values were provided as fragments per kilobase of transcript per million mapped reads (FPKM) and were log2-transformed (log2(FPKM + 1)) prior to differential expression and survival analyses.

## 8. GLASS cBioPortal API Access Procedure

Glioma Longitudinal Analysis Consortium (GLASS) data were accessed through the cBioPortal public API (https://www.cbioportal.org/api) using the `bravado` Python client (v0.10.0) and the study identifier `glass_nat_2019`. The following API endpoints were queried:

- `/studies/{studyId}/clinical-data`: patient-level clinical attributes including age at diagnosis, IDH status, overall survival
- `/studies/{studyId}/molecular-profiles`: enumeration of available molecular data profiles (mutation, copy number, expression)
- `/molecular-profiles/{molecularProfileId}/mutations`: somatic mutations for WGS samples
- `/molecular-profiles/{molecularProfileId}/molecular-data`: RNA-seq expression values

Queries were paginated using `pageSize=10000` and `pageNumber` parameters to retrieve all records. The final GLASS dataset included 329 samples (120 GBM, 209 LGG) with paired primary-recurrence data available for a subset. Only primary tumor samples were included in the main survival analyses; paired analyses incorporated matched recurrence samples.

## 9. CPTAC LinkedOmics Download Procedure

Clinical Proteomic Tumor Analysis Consortium (CPTAC) glioblastoma proteomics and genomics data were downloaded from the LinkedOmics portal (http://linkedomics.org) under the CPTAC-GBM dataset (dataset ID: CPTAC_GBM). The following data types were retrieved:

- Somatic mutations (WGS-derived MAF format)
- Protein expression (tandem mass tag (TMT) quantification, log2 ratio to pooled reference)
- Phosphoprotein expression (phosphosite-level TMT quantification)
- RNA-seq gene expression (FPKM)

Files were downloaded via the LinkedOmics FTP server using Python `ftplib`. The proteomics data matrix was filtered to retain proteins quantified in at least 50% of samples; missing values were imputed using k-nearest neighbors (k=5) implemented in `sklearn.impute.KNNImputer` (scikit-learn v1.3.0). Clinical annotations including age, sex, KPS score, and MGMT methylation status were obtained from the CPTAC data portal (https://proteomic.datacommons.cancer.gov/pdc/) under study PDC000204.

## 10. Software Versions

All analyses were performed using the following software versions:

| Software | Version | Usage |
|----------|---------|-------|
| Python | 3.10.12 | Primary analysis language |
| pandas | 2.0.3 | Data manipulation and tabulation |
| numpy | 1.24.4 | Numerical computation |
| scipy | 1.11.1 | Statistical tests (Fisher's exact, Mann-Whitney) |
| lifelines | 0.27.7 | Kaplan-Meier estimation and Cox proportional hazards regression |
| statsmodels | 0.14.0 | Multiple testing correction (Benjamini-Hochberg FDR) |
| scikit-learn | 1.3.0 | Machine learning utilities and imputation |
| matplotlib | 3.7.2 | Figure generation |
| seaborn | 0.12.2 | Statistical visualization |
| pyranges | 0.0.120 | GTF/BED parsing and genomic interval operations |
| requests | 2.28.2 | GDC API and cBioPortal API queries |
| bravado | 0.10.0 | cBioPortal Swagger API client |
| bedtools | 2.31.0 | Genomic interval intersection |
| liftOver | 377 | Coordinate conversion hg19 to hg38 |
| UCSC chain file | hg19ToHg38 | LiftOver chain file (download date: 2023-11-01) |
| R | 4.3.1 | Supplementary statistical analyses |
| survival (R) | 3.5-7 | R survival analysis package |
| ggplot2 (R) | 3.4.3 | R figure generation |

Statistical significance thresholds: nominal p < 0.05 was considered suggestive; Benjamini-Hochberg false discovery rate (FDR) q < 0.25 was used for multiple testing correction across all tested genes in discovery analyses. Analyses involving pre-defined candidate genes (CLMP, AFF4) used a Bonferroni-corrected threshold of p < 0.025 (two genes tested).
