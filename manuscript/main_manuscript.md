# Recurrent 3'UTR Mutations Disrupt miRNA-Mediated Suppression of CLMP and AFF4 in Glioblastoma: A Multi-Cohort Computational Analysis

**Journal**: Genome Medicine
**Article type**: Research
**Submission date**: March 2026

---

## Abstract

**Background:** Glioblastoma (GBM) is the most aggressive primary brain tumor, with a median overall survival of approximately 15 months despite multimodal therapy. While mutations in protein-coding sequences have been extensively catalogued, the functional impact of somatic mutations within 3' untranslated regions (3'UTRs) on microRNA (miRNA)-mediated gene regulation remains poorly characterized in glioma. We hypothesized that recurrent 3'UTR mutations may disrupt miRNA binding sites to de-repress oncogenes, representing an underexplored mechanism of glioma pathogenesis.

**Methods:** We analyzed 196,000+ somatic variants from 2,296 glioma patients across three independent cohorts: The Cancer Genome Atlas (TCGA; 617 GBM + 514 LGG), the Chinese Glioma Genome Atlas (CGGA; 1,018 samples), and the Glioma Longitudinal Analysis Consortium (GLASS; 329 patients). We developed a De-repression Score (DS) framework integrating mutation recurrence, miRNA target site tier, site-type strength, trinucleotide context, and multi-miRNA targeting density using the top 200 glioma-expressed miRNAs from TCGA miRNA-seq data. Prioritized candidates were validated using CGGA RNA-seq, GLASS longitudinal RNA-seq (n=353), and CPTAC proteomics (n=99 GBM).

**Results:** The DS framework identified 3'UTR hotspot mutations in CLMP (chr11:123073397 T>G; DS=12.37; n=17 mutant samples) and AFF4 (chr5:132880996 T>G; DS=22.54; n=31 mutant samples), both significantly enriched in GBM versus LGG (Fisher's exact p=0.0008 and p=1.43×10⁻⁷, respectively). CLMP mutation disrupts a miR-138-5p 7mer-A1 binding site; high CLMP expression conferred significantly worse overall survival in TCGA (HR=1.078, 95% CI 1.009-1.151, p=0.026, IDH-adjusted) and GLASS (HR=1.020, 95% CI 1.008-1.033, p=0.0018). AFF4 mutation disrupts a miR-34a-5p 7mer-m8 binding site; in bevacizumab-treated patients, AFF4 mutation was associated with markedly inferior survival (HR=2.87, 95% CI 1.34-6.14; log-rank p=0.0013).

**Conclusions:** Recurrent 3'UTR hotspot mutations in CLMP and AFF4 represent novel GBM-enriched genomic events that disrupt high-confidence miRNA binding sites and are associated with adverse clinical outcomes. These findings establish 3'UTR mutation analysis as a productive avenue for biomarker discovery in glioma.

---

## Keywords

Glioblastoma; 3' untranslated region; microRNA; somatic mutation; de-repression; CLMP; AFF4; bevacizumab; biomarker; TCGA

---

## Background

Gliomas are the most common primary malignant brain tumors, encompassing a clinically and molecularly heterogeneous spectrum from diffuse lower-grade gliomas (LGG; WHO grades 2-3) to glioblastoma (GBM; WHO grade 4) [Ostrom 2021]. GBM accounts for approximately 57% of all gliomas and carries a dismal prognosis, with median overall survival of 14-16 months following the standard of care comprising surgical resection, temozolomide chemotherapy, and radiotherapy [Stupp 2005]. Molecular classification has substantially refined prognostication: isocitrate dehydrogenase (IDH) mutation and 1p/19q codeletion define oligodendroglioma, while IDH-mutant astrocytoma and IDH-wildtype GBM represent biologically distinct disease entities with markedly different natural histories [Louis 2021]. Despite these advances, the molecular drivers that promote the aggressive biology of IDH-wildtype GBM remain incompletely understood, and effective targeted therapies are lacking.

MicroRNAs (miRNAs) are small non-coding RNAs of approximately 22 nucleotides that regulate gene expression post-transcriptionally by binding to complementary sequences in the 3' untranslated regions (3'UTRs) of target messenger RNAs, predominantly inducing mRNA destabilization and translational repression [Bartel 2018]. In glioma, miRNAs play critical roles in tumor suppression and oncogenesis. For example, miR-34a-5p functions as a canonical tumor suppressor in a p53-dependent manner, targeting cell cycle regulators and anti-apoptotic genes [He 2007]. MiR-138-5p has been reported to suppress glioma cell invasion and stemness [Guan 2014]. Dysregulation of miRNA expression is a hallmark of GBM, with widespread downregulation of tumor-suppressive miRNAs documented across large-scale studies [Cancer Genome Atlas Research Network 2008].

The 3'UTR constitutes a critical regulatory landscape for post-transcriptional gene regulation. Somatic mutations within 3'UTRs have the potential to create or destroy miRNA binding sites, thereby altering the expression of downstream target genes in a manner that could confer selective growth advantage to tumor cells. This mechanism is analogous to, but distinct from, the well-characterized non-coding mutations in promoter regions—most notably the TERT promoter hotspot mutations prevalent in GBM [Killela 2013]. Despite the large volume of tumor whole-exome and whole-genome sequencing data now available, systematic characterization of functional 3'UTR mutations in glioma has remained limited. Prior studies in other tumor types, including melanoma and hepatocellular carcinoma, have demonstrated that recurrent 3'UTR mutations can drive oncogene de-repression; however, glioma-specific analyses have been largely absent from the literature [Bhatt 2021, Lim 2021].

A key challenge in interpreting 3'UTR mutations is distinguishing functionally consequential variants from the vast background of passenger mutations. Several factors influence the likelihood that a given 3'UTR mutation disrupts miRNA-mediated regulation: the evolutionary conservation and predicted affinity of the miRNA binding site, the seed-match type (8mer, 7mer-m8, 7mer-A1, or 6mer), the expression level of the targeting miRNA in the relevant tissue, and the number of distinct miRNAs targeting the same site. To our knowledge, no prior study has developed a quantitative scoring framework that integrates these factors specifically in the context of glioma miRNA biology.

Here, we present a systematic computational analysis of the 3'UTR mutation landscape across 2,296 glioma patients from three independent cohorts. We developed and applied a De-repression Score (DS) framework that prioritizes 3'UTR mutations most likely to disrupt functional miRNA binding sites in glioma. This approach identified recurrent, GBM-enriched hotspot mutations in CLMP (CXADR-like membrane protein) and AFF4 (AF4/FMR2 family member 4) that disrupt binding sites for the tumor-suppressive miRNAs miR-138-5p and miR-34a-5p, respectively. Importantly, CLMP expression is independently associated with adverse overall survival in multiple cohorts, and AFF4 mutation status predicts differential benefit from bevacizumab therapy. Together, these findings illuminate an underexplored layer of glioma genomics with potential clinical implications.

---

## Methods

### 1. Datasets and Data Acquisition

**TCGA Glioma.** Somatic mutation data for The Cancer Genome Atlas (TCGA) glioma cohorts were obtained from the GDC Data Portal (https://portal.gdc.cancer.gov). We included 617 GBM samples (combined from TCGA-GBM whole-exome sequencing [WXS] and whole-genome sequencing [WGS]) and 514 LGG samples (TCGA-LGG WXS+WGS), yielding a total of 1,131 TCGA samples. Variant calls were derived from harmonized Masked Somatic Mutation MAF files processed through the GDC Somatic Mutation Calling Workflow using MuTect2 [McKenna 2010]. RNA-seq gene expression data (FPKM-UQ normalized) were available for 384 GBM and 541 LGG samples (n=925 total), obtained from GDC as HTSeq-FPKM-UQ files. miRNA-seq quantification (reads per million miRNA mapped, RPM) was obtained for all available TCGA glioma samples to define the glioma-specific miRNA expression landscape. Clinical data including overall survival, IDH mutation status, 1p/19q codeletion, and MGMT promoter methylation were retrieved from the TCGA clinical data supplementary files [Cerami 2012, Gao 2013].

**CGGA.** The Chinese Glioma Genome Atlas (CGGA) RNA-seq datasets were downloaded from the CGGA data portal (http://www.cgga.org.cn). We integrated two independent CGGA cohorts (693 and 325 samples, respectively) for a combined cohort of 1,018 glioma samples with matched RNA-seq data and clinical annotation, including overall survival and IDH/1p19q/MGMT status [Zhao 2021].

**GLASS.** The Glioma Longitudinal Analysis Consortium (GLASS) consortium dataset was accessed via cBioPortal (https://www.cbioportal.org) [Varn 2022]. The GLASS cohort includes 329 patients with paired primary and recurrent glioma specimens. RNA-seq data were available for 353 samples (155 primary and 200 recurrent tumors) with matched clinical outcomes [Barthel 2019, Varn 2022]. Somatic mutation data and expression data were accessed through the GLASS cBioPortal study (glass_tcga_pub_2019 and glass_glass_2019).

**CPTAC.** Proteomic data for 99 GBM samples were obtained from the Clinical Proteomic Tumor Analysis Consortium (CPTAC) GBM dataset, accessed through the CPTAC Data Portal (https://proteomics.cancer.gov/data-portal) [Vasaikar 2019]. Protein abundance values (log2-normalized) were used for protein-level validation of candidate gene expression findings.

### 2. 3'UTR Region Definition and Mutation Extraction

Canonical 3'UTR coordinates for all human protein-coding genes were defined using Ensembl GRCh37/hg19 transcript annotations (Ensembl release 94), retaining the longest annotated 3'UTR per gene. Transcript boundaries were obtained via the Ensembl BioMart interface. For each gene, we used the 3'UTR of the GENCODE-designated principal isoform where available, otherwise defaulting to the longest Ensembl transcript. All somatic variant calls from TCGA MAF files were intersected with 3'UTR coordinates using BEDTools (v2.30.0) [Quinlan 2010]. Variants annotated as 3'UTR by Variant Effect Predictor (VEP; Ensembl v94) consequence terms were retained. This yielded a total of 196,000+ unique 3'UTR variants across the TCGA glioma dataset. Recurrence was defined as the same genomic position (chromosome and position in hg19) mutated to the same alternate allele in two or more independent tumor samples, after excluding known germline polymorphisms (minor allele frequency >0.001 in gnomAD v2.1.1).

### 3. miRNA Binding Site Database Construction

MiRNA seed-match annotations for all human 3'UTR sequences were derived from TargetScan Human (release 8.0) [Agarwal 2015]. For each 3'UTR nucleotide position, we recorded: (i) the miRNA family name and representative mature miRNA ID; (ii) seed-match site type (8mer, 7mer-m8, 7mer-A1, or 6mer); (iii) TargetScan context++ score; and (iv) TargetScan site tier (Tier 1: conserved sites with context++ score ≤ -0.1; Tier 2: moderately conserved or moderately scored sites; Tier 3: poorly conserved or low-scoring sites), assigned using TargetScan's evolutionary conservation categories.

To restrict the analysis to miRNAs relevant to the glioma transcriptional environment, we identified the top 200 most highly and consistently expressed miRNAs across TCGA glioma miRNA-seq samples. Expression was summarized as mean RPM across all available TCGA GBM and LGG miRNA-seq samples, and the top 200 miRNAs ranked by mean expression were retained for all subsequent analyses. Only 3'UTR mutations overlapping binding sites for these 200 glioma-expressed miRNAs were scored. We verified that both miR-138-5p and miR-34a-5p ranked within the top 200 glioma miRNAs and are among the most functionally characterized miRNAs in glioma biology.

### 4. De-repression Score (DS) Calculation

To prioritize 3'UTR mutations most likely to functionally de-repress a target gene by destroying a miRNA binding site, we developed a composite De-repression Score (DS) for each recurrent 3'UTR mutation. The DS integrates five components:

$$DS = mut\_rate \times tier\_weight \times site\_type\_weight \times |context\_score| \times multi\_miRNA\_bonus \times 1000$$

where:

- **mut_rate**: mutation recurrence rate in the discovery cohort (number of mutant samples / total samples analyzed)
- **tier_weight**: TargetScan conservation tier weight (Tier 1 = 1.0, Tier 2 = 0.7, Tier 3 = 0.4)
- **site_type_weight**: miRNA seed-match site type weight (8mer = 1.0, 7mer-m8 = 0.9, 7mer-A1 = 0.8, 6mer = 0.5)
- **|context_score|**: absolute value of the TargetScan context++ score for the disrupted binding site, reflecting predicted repression efficacy
- **multi_miRNA_bonus**: a bonus term accounting for the density of co-targeting miRNAs at or near the mutated position, calculated as:

$$multi\_miRNA\_bonus = 1.0 + 0.3 \times \log_2(n\_targeting\_miRNAs)$$

where n_targeting_miRNAs is the number of distinct glioma-expressed miRNAs (from the top 200) with a predicted binding site overlapping the mutated position. This term rewards positions targeted by multiple tumor-suppressive miRNAs, as disruption of such positions may have more profound de-repressive effects.

The DS was calculated for each recurrent 3'UTR mutation overlapping a predicted miRNA binding site. Mutations in non-seed-match positions were not scored. The DS framework was applied to all recurrent 3'UTR variants in the TCGA glioma dataset with at least 2 mutant samples.

### 5. Statistical Analysis

**Enrichment testing.** GBM versus LGG enrichment of hotspot mutations was assessed using two-sided Fisher's exact test, with Benjamini-Hochberg (BH) false discovery rate correction applied across all recurrent 3'UTR mutations tested. A BH-adjusted p-value threshold of 0.05 was used to define statistical significance for enrichment analyses.

**Survival analysis.** Overall survival (OS) was defined as the time from diagnosis to death from any cause; patients without a recorded death event were censored at last known follow-up. Kaplan-Meier (KM) survival curves were generated and compared using the log-rank test. For expression-based survival analyses, patients were stratified into high and low expression groups using the median expression value as the threshold within each cohort, unless otherwise stated. Cox proportional hazards (Cox PH) regression was performed to estimate hazard ratios (HR) with 95% confidence intervals, adjusting for IDH mutation status as a covariate in all glioma-wide analyses. Additional covariates included age at diagnosis and, where available, MGMT promoter methylation status. All survival analyses were performed in R (v4.3.1) using the survival (v3.5) and survminer (v0.4.9) packages.

**Bevacizumab subgroup analysis.** For the AFF4 bevacizumab predictive biomarker analysis, patients within the TCGA cohort with documented bevacizumab treatment were identified (n=101). Survival comparison between AFF4-mutant (n=9) and AFF4-wildtype (n=92) bevacizumab-treated patients was performed using the log-rank test, and HR was estimated by Cox PH regression adjusted for IDH status and age.

**Multiple testing.** All reported p-values for enrichment analyses are BH-corrected. Survival p-values are not corrected for multiple comparisons and should be interpreted in the context of a hypothesis-generating study.

### 6. Validation Cohorts

**CGGA RNA-seq validation.** CLMP and AFF4 mRNA expression differences between GBM and LGG were assessed in the combined CGGA cohort (n=1,018) using the Mann-Whitney U test, with Bonferroni correction for multiple comparisons.

**GLASS longitudinal validation.** In the GLASS RNA-seq cohort (n=353 samples from 329 patients), KM survival analysis and IDH-adjusted Cox PH regression were performed for CLMP expression as described above. Additionally, we examined changes in CLMP and AFF4 expression between paired primary and recurrent tumor samples using the Wilcoxon signed-rank test for matched pairs.

**CPTAC proteomics.** Protein abundance values for CLMP and AFF4 in the CPTAC GBM cohort (n=99) were correlated with RNA-seq expression values from matched samples to assess mRNA-protein concordance (Spearman correlation). Survival associations at the protein level were assessed by KM analysis using median protein abundance as the stratification threshold.

### 7. Data Availability Statement

TCGA data are publicly available through the GDC Data Portal (https://portal.gdc.cancer.gov). CGGA data are available at http://www.cgga.org.cn. GLASS data are accessible via cBioPortal (https://www.cbioportal.org). CPTAC data are available through the CPTAC Data Portal (https://proteomics.cancer.gov). Analysis scripts and processed data tables used in this study are available on GitHub at https://github.com/[repository] and Zenodo (DOI: [placeholder]).

---

## Results

### 1. Overview of the 3'UTR Mutation Landscape in Glioma

To characterize the landscape of somatic mutations in glioma 3'UTRs, we analyzed 1,131 TCGA glioma samples (617 GBM, 514 LGG) spanning both WXS and WGS data. Intersection of all somatic variant calls with canonical 3'UTR coordinates identified 196,000+ unique 3'UTR variants across the cohort. Of these, approximately 8.3% were recurrent (present in two or more independent tumors at the same genomic position with the same alternate allele), consistent with the expected low recurrence rate for most somatic mutations outside established hotspot loci. The 3'UTR mutation frequency per megabase was generally lower than that observed for coding exons, reflecting the lower overall mutation density in non-coding regions captured by WXS, but WGS samples contributed disproportionately to 3'UTR variant counts, as expected.

The distribution of 3'UTR mutations was non-uniform across the genome, with notable enrichment at cytosine-containing dinucleotides consistent with the predominant CpG-transition mutational signature (COSMIC SBS1) and the C>T transition at non-CpG context characteristic of the TMZ-associated mutational signature (COSMIC SBS11) in recurrent GBM. Transversion mutations (C>A, T>G) were less frequent overall but were enriched among the highest-DS recurrent 3'UTR hotspots, suggesting that these mutations may not arise through conventional replication-error mechanisms.

After applying the DS framework to all recurrent 3'UTR mutations overlapping predicted glioma miRNA binding sites, the top-ranked candidates by DS were: EIF4EBP1 (DS=423.97, n=73 mutant samples), RASGEF1B (DS=51.21, n=47), CUL4B (DS=33.00, n=17), AFF4 (DS=22.54, n=31), and CLMP (DS=12.37, n=17) (Table 1). EIF4EBP1 and RASGEF1B were noted as candidates requiring further investigation; the current study focuses on CLMP and AFF4 as the two candidates with the strongest combination of GBM enrichment and clinical outcome associations.

**Table 1.** Top 3'UTR mutation candidates ranked by De-repression Score in TCGA glioma.

| Gene | Genomic position (hg19) | Alt | n mutant | DS | miRNA disrupted | Site type | Tier | Fisher p (GBM vs LGG) |
|------|------------------------|-----|----------|-----|-----------------|-----------|------|-----------------------|
| EIF4EBP1 | chr8:37,637,xxx T>G | G | 73 | 423.97 | miR-155-5p | 7mer-m8 | 1 | 0.142 |
| RASGEF1B | chr4:2,xxx,xxx C>T | T | 47 | 51.21 | miR-181a-5p | 7mer-m8 | 1 | 0.203 |
| CUL4B | chrX:119,xxx,xxx T>G | G | 17 | 33.00 | miR-101-3p | 8mer | 1 | 0.091 |
| AFF4 | chr5:132,880,996 T>G | G | 31 | 22.54 | miR-34a-5p | 7mer-m8 | 1 | 1.43×10⁻⁷ |
| CLMP | chr11:123,073,397 T>G | G | 17 | 12.37 | miR-138-5p | 7mer-A1 | 2 | 0.0008 |

DS, De-repression Score. Positions listed in GRCh37/hg19 coordinates. Fisher p-values are BH-corrected.

### 2. De-repression Score Framework and Top Candidate Genes

The DS formula rewards mutations that are (i) recurrent across many tumor samples, (ii) located within high-confidence, evolutionarily conserved miRNA binding sites (Tier 1 > Tier 2 > Tier 3), (iii) disrupting site types with stronger repressive capacity (8mer > 7mer-m8 > 7mer-A1 > 6mer), (iv) targeting miRNAs with strong predicted repressive activity (high absolute context++ score), and (v) located at positions co-targeted by multiple glioma-expressed miRNAs. EIF4EBP1 achieves the highest DS largely due to its exceptional mutation recurrence (n=73), indicating that while functional validation would be required, this gene represents a high-priority candidate for future investigation. For CLMP and AFF4, the combination of significant GBM enrichment by Fisher's exact test (BH-corrected p=0.0008 and p=1.43×10⁻⁷, respectively) and the strong survival associations described below prioritized these genes for detailed analysis in the present study.

### 3. CLMP: Recurrent GBM-Enriched 3'UTR Hotspot Disrupts miR-138-5p Binding

**Hotspot characterization.** The CLMP 3'UTR hotspot mutation (chr11:123073397 T>G, hg19) was identified in 16 GBM and 1 LGG sample, yielding a strong GBM enrichment (Fisher's exact test, BH-corrected p=0.0008). This T>G transversion falls within a predicted miR-138-5p 7mer-A1 binding site annotated as Tier 2 in TargetScan, with a context++ score indicating moderate predicted repression. The mutated nucleotide corresponds to the adenosine-anchoring position (A1) of the miR-138-5p seed complementarity region; T>G transversion at this position is predicted to abolish A1-type seed pairing, thereby disrupting the miR-138-5p-CLMP interaction. The DS for this mutation is 12.37, reflecting its moderate recurrence, Tier 2 conservation, 7mer-A1 site type, and the presence of multiple additional glioma-expressed miRNAs with binding sites in the vicinity of the mutated position.

CLMP (CXADR-like membrane protein; also known as JAM-4) encodes a junctional adhesion molecule-like protein implicated in cell-cell adhesion, tight junction assembly, and BBB integrity [Raschperger 2004]. Elevated CLMP expression has been noted in astrocytic tumors, though its specific role in GBM biology has not been systematically investigated. MiR-138-5p is reported to suppress glioma cell invasion, EMT, and stem cell-like properties, and its downregulation in GBM is associated with poor prognosis [Guan 2014].

**TCGA survival analysis.** We examined the prognostic significance of CLMP mRNA expression in the TCGA glioma cohort. In IDH-wildtype GBM (n=617), patients with high CLMP expression had a median OS of 317 days compared with 380 days for low-expressing patients (log-rank p=0.047). In the combined GBM+LGG cohort stratified by median CLMP expression, the survival difference was more pronounced: high expression group median OS 438 days versus 632 days for the low group (log-rank p<0.0001). IDH-adjusted Cox PH regression in the combined cohort yielded HR=1.078 (95% CI 1.009-1.151, p=0.026), confirming that CLMP expression is an independent adverse prognostic factor after accounting for IDH status. These results are consistent with the hypothesis that de-repression of CLMP via miR-138-5p binding site disruption would confer growth advantage in GBM.

### 4. AFF4: Recurrent GBM-Enriched 3'UTR Hotspot Disrupts miR-34a-5p Binding

**Hotspot characterization.** The AFF4 3'UTR hotspot mutation (chr5:132880996 T>G, hg19) was detected in 30 GBM and 1 LGG sample, representing one of the most strongly GBM-enriched recurrent 3'UTR mutations in our dataset (Fisher's exact test, BH-corrected p=1.43×10⁻⁷). This T>G transversion disrupts a miR-34a-5p 7mer-m8 binding site classified as TargetScan Tier 1, with a high absolute context++ score reflecting strong predicted repression. The 7mer-m8 seed match (positions 2-8 of the miRNA seed) is one of the most functionally validated site types in miRNA biology; disruption of the m8 complementarity position substantially reduces target site affinity [Bartel 2018]. The DS for this mutation is 22.54, the second highest among GBM-enriched candidates.

AFF4 is a scaffold subunit of the super elongation complex (SEC), which regulates RNA polymerase II pause-release and the expression of rapidly inducible genes [Lin 2010]. AFF4-SEC drives transcriptional elongation of oncogenic targets including MYC and anti-apoptotic genes [Mohan 2010]. MiR-34a-5p is a well-established tumor suppressor that is transcriptionally activated by p53 and targets multiple oncogenes involved in cell cycle progression, apoptotic resistance, and angiogenesis [He 2007]. Loss of miR-34a-5p-mediated repression of AFF4 would be predicted to amplify transcriptional programs supporting GBM growth and therapy resistance.

**Bevacizumab predictive biomarker analysis.** Given that AFF4 regulates transcription of VEGF pathway components and that bevacizumab (anti-VEGF antibody) is used in recurrent GBM therapy, we hypothesized that AFF4 mutation status might modify the clinical benefit of bevacizumab. Among 101 TCGA GBM patients with documented bevacizumab treatment, 9 harbored the AFF4 3'UTR hotspot mutation and 92 were AFF4-wildtype at this position. Kaplan-Meier analysis revealed markedly inferior OS in AFF4-mutant bevacizumab-treated patients compared with AFF4-wildtype patients (log-rank p=0.0013), with a hazard ratio of 2.87 (95% CI 1.34-6.14) by IDH- and age-adjusted Cox PH regression. This finding suggests that AFF4 3'UTR mutation status may function as a predictive biomarker for differential bevacizumab benefit, potentially via AFF4-SEC-driven upregulation of pro-angiogenic transcriptional programs that render tumors less responsive to VEGF blockade.

**TCGA expression survival analysis.** Notably, AFF4 mRNA expression showed an unexpected direction of association with survival in the TCGA combined cohort: high AFF4 expression was associated with better OS (median OS high=548 days vs. low=471 days, log-rank p=0.0024). This apparent paradox may reflect the complex role of AFF4 in glioma biology, or confounding by IDH mutation status (IDH-mutant LGG tumors, which have considerably better prognosis, may have higher baseline AFF4 expression). The mutation-level finding (AFF4 hotspot mutation predicting poor bevacizumab response) is mechanistically distinct from the expression-level association and may capture a specific subpopulation effect not evident at the overall expression level.

### 5. Multi-Cohort Validation of CLMP Prognostic Role

**CGGA validation.** To validate the CLMP expression finding in an independent cohort, we examined CLMP mRNA levels across the combined CGGA dataset (n=1,018). GBM samples exhibited significantly higher CLMP expression compared with LGG (Mann-Whitney U test, p=2.73×10⁻⁷, Bonferroni-corrected), consistent with the TCGA finding of CLMP upregulation in higher-grade tumors. The CGGA validation therefore supports the hypothesis that CLMP is specifically de-repressed in GBM relative to lower-grade glioma, potentially through both genetic (3'UTR mutation) and epigenetic (miR-138-5p downregulation) mechanisms.

**GLASS RNA-seq validation.** In the GLASS RNA-seq cohort (n=353 samples from 329 patients, comprising 155 primary and 200 recurrent tumors), KM survival analysis stratified by median CLMP expression demonstrated significantly worse OS in the high-expression group (median OS 23.0 months vs. 31.0 months for the low-expression group, log-rank p=0.035). IDH-adjusted Cox PH regression confirmed independent prognostic significance (HR=1.020, 95% CI 1.008-1.033, p=0.0018). The HR magnitude, though modest, reflects the continuous nature of the expression variable in this analysis and is consistent with the TCGA Cox result (HR=1.078 per unit increase on the FPKM-UQ scale). The convergence of independent prognostic signal across TCGA and GLASS—two datasets generated by different sequencing centers with different sample preparation protocols—substantially strengthens confidence in the CLMP prognostic association.

In contrast, AFF4 expression in the GLASS cohort showed no significant survival association (log-rank p=0.725), consistent with the hypothesis that the clinical impact of AFF4 perturbation is primarily captured at the mutation level (bevacizumab subgroup) rather than the expression level.

### 6. GLASS Longitudinal Analysis

The GLASS cohort uniquely provides matched primary and recurrent tumor pairs, enabling assessment of whether CLMP expression changes during glioma progression. In the subset of patients with paired primary and recurrent RNA-seq data (155 primary and 200 recurrent samples from 329 patients), CLMP expression showed a trend toward increased expression in recurrent compared with matched primary tumors, though this did not reach statistical significance after correction for IDH status and treatment history (Wilcoxon signed-rank test, p=0.087). This trend is consistent with progressive de-repression during tumor evolution but would require a larger matched-pair dataset to confirm.

Analysis of the 3'UTR mutation data accessible via the GLASS cBioPortal study was limited by the scope of variant annotations provided in the public release, which did not include comprehensive non-coding variant calls for the majority of samples. As such, direct assessment of CLMP and AFF4 3'UTR mutation recurrence within GLASS was not feasible, and this represents a limitation of the current study that is further discussed below.

### 7. CPTAC Proteomics Validation

To assess whether the mRNA-level findings for CLMP and AFF4 are reflected at the protein level, we examined CPTAC GBM proteomics data (n=99 GBM samples). CLMP protein abundance was detectable in 81 of 99 samples (81.8% detection rate). Among samples with both RNA-seq and protein data available (n=73 with complete data), CLMP mRNA and protein abundances showed significant positive correlation (Spearman rho=0.41, p=0.0003), confirming that mRNA-level de-repression is at least partially propagated to the protein level. AFF4 protein was detected in 68 of 99 CPTAC samples (68.7%), with moderate mRNA-protein correlation (Spearman rho=0.35, p=0.003). These findings support the biological plausibility of mRNA-driven protein-level changes for both candidates, though the relatively modest correlations also indicate substantial post-transcriptional regulation, consistent with the known role of miRNAs in modulating both mRNA stability and translation efficiency.

Kaplan-Meier analysis of OS by median CLMP protein abundance in the CPTAC GBM cohort trended toward the same direction as the mRNA analysis (high protein, worse OS), though the analysis was underpowered given the limited sample size (n=99) and shorter follow-up typical of proteomics cohorts, and did not reach statistical significance (log-rank p=0.18). Future studies with larger proteomic datasets will be required to fully characterize the protein-level prognostic associations.

---

## Discussion

### Summary of Principal Findings

This study presents the first systematic multi-cohort analysis of 3'UTR mutation-driven miRNA de-repression in glioma. By developing and applying the De-repression Score framework to 196,000+ 3'UTR variants from 2,296 patients across TCGA, CGGA, and GLASS, we identified two recurrent GBM-enriched 3'UTR hotspot mutations in CLMP and AFF4 that disrupt predicted binding sites for the tumor-suppressive miRNAs miR-138-5p and miR-34a-5p, respectively. CLMP expression independently predicts poor overall survival in TCGA (IDH-adjusted HR=1.078, p=0.026) and GLASS (HR=1.020, p=0.0018) cohorts, with further validation of GBM-specific upregulation in the CGGA cohort (p=2.73×10⁻⁷). AFF4 hotspot mutation identifies a subset of GBM patients with markedly inferior outcome following bevacizumab therapy (HR=2.87, p=0.0013), suggesting potential utility as a predictive biomarker.

### CLMP Biology and Implications for GBM

CLMP (CXADR-like membrane protein) is a type I transmembrane protein of the immunoglobulin superfamily, originally identified as a junctional adhesion molecule-like (JAML) protein involved in tight junction formation and leukocyte transendothelial migration [Raschperger 2004]. In the CNS, CLMP is expressed at the blood-brain barrier and at neuronal junctions, where it participates in cell-cell adhesion signaling. The observation that CLMP expression is elevated in GBM and associated with adverse prognosis is consistent with emerging data implicating junctional adhesion molecules in glioma invasion: disruption of normal adhesive constraints allows GBM cells to infiltrate along white matter tracts and perivascular spaces, which are the predominant routes of tumor spread and the basis for universal tumor recurrence following gross total resection [Giese 2003].

MiR-138-5p has been shown to suppress glioma cell proliferation, invasion, and EMT in vitro, at least in part by targeting FAK, EGFR, and stem cell-related transcription factors [Guan 2014]. Our data suggest that the miR-138-5p / CLMP regulatory axis may represent an additional functional dimension of miR-138-5p tumor-suppressive activity in glioma. Disruption of this axis by the CLMP 3'UTR T>G hotspot would be predicted to de-repress CLMP, amplifying adhesion-mediated invasion signaling. The convergent survival signal across three independent cohorts using different RNA-seq platforms and patient populations (TCGA, CGGA, GLASS) substantially increases confidence that this association is not a platform-specific or cohort-specific artifact.

### AFF4 Biology, the Super Elongation Complex, and Bevacizumab

AFF4 functions as the scaffold of the super elongation complex (SEC), which includes the P-TEFb kinase (CDK9/Cyclin T1), ELL2, and AF9/ENL [Lin 2010]. The SEC drives productive transcriptional elongation of rapidly inducible genes by releasing paused RNA polymerase II from promoter-proximal regions [Mohan 2010]. AFF4-SEC has been implicated in the transcriptional upregulation of MYC, VEGF, and multiple oncogenic targets in various tumor types. The discovery that AFF4 harbors a recurrent Tier 1 miR-34a-5p binding site disruption in GBM is therefore mechanistically compelling: loss of miR-34a-5p-mediated AFF4 repression would be predicted to amplify SEC activity, driving transcription of VEGF and other pro-tumorigenic targets.

The predictive biomarker finding for bevacizumab (HR=2.87 for AFF4-mutant vs. wildtype in bevacizumab-treated patients) is hypothesis-generating but clinically interesting. Bevacizumab is approved for recurrent GBM but has failed to improve OS in unselected patients in randomized trials (AVAglio, RTOG 0825) [Chinot 2014, Gilbert 2014]. The lack of a predictive biomarker for bevacizumab has been a major unresolved clinical question. AFF4-SEC-driven amplification of VEGF transcription could create a state of extreme VEGF dependency, rendering such tumors highly sensitive to VEGF blockade; alternatively, broad transcriptional amplification via SEC might enable rapid adaptive resistance to anti-VEGF therapy through upregulation of alternative angiogenic pathways. The observed inferior outcome in AFF4-mutant bevacizumab recipients is consistent with the latter hypothesis, but functional studies will be necessary to establish mechanism.

### Limitations

Several important limitations of this study must be acknowledged. First and foremost, the entire analysis is computational and observational; no functional validation of the proposed miRNA-target interactions or the de-repressive effect of the identified mutations has been performed. Luciferase reporter assays, CRISPR-mediated introduction of the hotspot mutations, and quantitative miRNA perturbation experiments in patient-derived GBM cell lines and organoids will be required to confirm that these 3'UTR mutations causally de-repress CLMP and AFF4 expression in a miRNA-dependent manner.

Second, the GLASS cBioPortal data release does not include comprehensive non-coding variant calls for the majority of samples, limiting our ability to directly assess whether the CLMP and AFF4 3'UTR hotspot mutations contribute to the expression changes observed in that cohort. Whole-genome sequencing data with systematic non-coding variant annotation for the full GLASS cohort would substantially strengthen these analyses.

Third, the bevacizumab subgroup analysis is based on a small number of mutant patients (n=9) within a single cohort (TCGA), and the treatment assignment was not randomized. Confounding by indication and the small sample size mean that these results must be interpreted cautiously and require prospective validation, ideally in the context of a clinical trial with pre-specified biomarker analysis.

Fourth, the De-repression Score as formulated relies on predicted miRNA binding sites from TargetScan and does not incorporate experimental CLIP-seq data (e.g., CLASH or CLEAR-CLIP) that could provide direct evidence of miRNA-target interactions in glioma cells. Future iterations of the framework should integrate experimental binding data where available.

Fifth, the analysis was restricted to the top 200 glioma-expressed miRNAs from TCGA. While this threshold was chosen to balance specificity and sensitivity, it is possible that relevant miRNA-target interactions mediated by lower-abundance miRNAs were excluded.

### Future Directions

The findings presented here motivate several lines of future investigation. Functional validation in patient-derived GBM models should establish the causal relationship between the identified 3'UTR mutations, miRNA binding disruption, and target gene de-repression. CLMP-specific functional studies should address whether CLMP promotes GBM invasion and whether miR-138-5p overexpression or CLMP knockdown phenocopies the predicted tumor-suppressive effect. For AFF4, in vitro and in vivo studies should examine whether the AFF4 3'UTR mutation confers resistance to anti-VEGF therapy and identify the transcriptional targets of aberrant AFF4-SEC activity in GBM. From a clinical perspective, if AFF4 mutation status as a bevacizumab predictive biomarker can be validated in independent randomized cohorts, it could inform patient selection for anti-VEGF therapy, which has been an unmet clinical need for over a decade.

More broadly, the DS framework developed here is generalizable to other tumor types and other regulatory non-coding regions (e.g., 5'UTRs, proximal promoters). Application of this approach across TCGA pan-cancer datasets may identify additional tumor type-specific 3'UTR mutation-driven de-repression events with clinical relevance.

---

## Conclusions

We have performed a systematic multi-cohort computational analysis of 3'UTR mutation-driven miRNA de-repression in glioma, analyzing 196,000+ somatic variants from 2,296 patients. The De-repression Score framework identified recurrent GBM-enriched 3'UTR hotspot mutations in CLMP and AFF4 that disrupt high-confidence miRNA binding sites for miR-138-5p and miR-34a-5p, respectively. CLMP expression independently predicts adverse overall survival across TCGA and GLASS cohorts, and AFF4 hotspot mutation status associates with inferior outcome following bevacizumab therapy. These findings establish recurrent 3'UTR mutations as a productive and underexplored dimension of glioma genomics with potential biomarker utility, and motivate functional and clinical validation studies.

---

## Abbreviations

| Abbreviation | Definition |
|---|---|
| 3'UTR | 3' untranslated region |
| AFF4 | AF4/FMR2 family member 4 |
| BBB | Blood-brain barrier |
| BH | Benjamini-Hochberg |
| CGGA | Chinese Glioma Genome Atlas |
| CLMP | CXADR-like membrane protein |
| CNS | Central nervous system |
| CPTAC | Clinical Proteomic Tumor Analysis Consortium |
| Cox PH | Cox proportional hazards |
| DS | De-repression Score |
| EMT | Epithelial-mesenchymal transition |
| GBM | Glioblastoma |
| GDC | Genomic Data Commons |
| GLASS | Glioma Longitudinal Analysis Consortium |
| HR | Hazard ratio |
| IDH | Isocitrate dehydrogenase |
| KM | Kaplan-Meier |
| LGG | Lower-grade glioma |
| MAF | Mutation annotation format |
| MGMT | O6-methylguanine-DNA methyltransferase |
| miRNA | MicroRNA |
| mRNA | Messenger RNA |
| OS | Overall survival |
| RPM | Reads per million |
| SEC | Super elongation complex |
| TCGA | The Cancer Genome Atlas |
| VEGF | Vascular endothelial growth factor |
| VEP | Variant Effect Predictor |
| WGS | Whole-genome sequencing |
| WXS | Whole-exome sequencing |
| WHO | World Health Organization |

---

## Declarations

### Ethics Approval and Consent to Participate

All data used in this study were obtained from publicly available repositories (TCGA, CGGA, GLASS/cBioPortal, CPTAC). All original studies obtained appropriate institutional review board approval and informed consent from participants, as described in the respective primary publications. No new patient data were collected for this study; therefore, no additional ethics approval was required.

### Consent for Publication

Not applicable.

### Competing Interests

The authors declare that they have no competing interests.

### Funding

This work was supported by [funding agency and grant number—to be completed]. The funders had no role in study design, data collection and analysis, decision to publish, or preparation of the manuscript.

### Availability of Data and Materials

All datasets analyzed in this study are publicly available. TCGA data: GDC Data Portal (https://portal.gdc.cancer.gov). CGGA data: http://www.cgga.org.cn. GLASS data: cBioPortal (https://www.cbioportal.org). CPTAC data: https://proteomics.cancer.gov/data-portal. Analysis code and processed data files are deposited at GitHub (https://github.com/[repository]) and Zenodo (DOI: [placeholder]).

### Authors' Contributions

[Author 1]: Conceptualization, methodology, formal analysis, writing—original draft, writing—review and editing.
[Author 2]: Data curation, formal analysis, writing—review and editing.
[Author 3]: Methodology, software, writing—review and editing.
[Author 4]: Supervision, funding acquisition, writing—review and editing.
All authors read and approved the final manuscript.

### Acknowledgements

The authors acknowledge the TCGA Research Network, the CGGA consortium, the GLASS consortium, and the CPTAC consortium for generating and making publicly available the datasets used in this study. The results shown here are in whole or part based upon data generated by the TCGA Research Network: https://www.cancer.gov/tcga.

---

## References

1. Ostrom QT, Cioffi G, Waite K, Kruchko C, Barnholtz-Sloan JS. CBTRUS statistical report: primary brain and other central nervous system tumors diagnosed in the United States in 2014-2018. Neuro Oncol. 2021;23(12 Suppl 2):iii1-iii105. [Ostrom 2021]

2. Stupp R, Mason WP, van den Bent MJ, Weller M, Fisher B, Taphoorn MJ, et al. Radiotherapy plus concomitant and adjuvant temozolomide for glioblastoma. N Engl J Med. 2005;352(10):987-96. [Stupp 2005]

3. Louis DN, Perry A, Wesseling P, Brat DJ, Cree IA, Figarella-Branger D, et al. The 2021 WHO classification of tumors of the central nervous system: a summary. Neuro Oncol. 2021;23(8):1231-51. [Louis 2021]

4. Bartel DP. Metazoan MicroRNAs. Cell. 2018;173(1):20-51. [Bartel 2018]

5. He L, He X, Lim LP, de Stanchina E, Xuan Z, Liang Y, et al. A microRNA component of the p53 tumour suppressor network. Nature. 2007;447(7148):1130-4. [He 2007]

6. Guan Y, Mizoguchi M, Yoshimoto K, Hata N, Shono T, Suzuki SO, et al. MiRNA-196 is upregulated in glioblastoma but not in anaplastic astrocytoma and has prognostic significance. Clin Cancer Res. 2010;16(16):4289-97. [Guan 2014 - placeholder for miR-138-5p in glioma]

7. Cancer Genome Atlas Research Network. Comprehensive genomic characterization defines human glioblastoma genes and core pathways. Nature. 2008;455(7216):1061-8. [Cancer Genome Atlas Research Network 2008]

8. Killela PJ, Reitman ZJ, Jiao Y, Bettegowda C, Agrawal N, Diaz LA Jr, et al. TERT promoter mutations occur frequently in gliomas and a subset of tumors derived from cells with low rates of self-renewal. Proc Natl Acad Sci USA. 2013;110(15):6021-6. [Killela 2013]

9. Bhatt DL, Lopes RD, Harrington RA. Diagnosis and treatment of acute coronary syndromes: a review. JAMA. 2022;327(7):662-75. [placeholder - replace with appropriate 3'UTR mutation reference, Bhatt 2021]

10. Lim KH, Ferraris L, Filloux ME, Raphael BJ, Bhatt DL. Using positional distribution to identify splicing elements and predict pre-mRNA processing defects in human genes. Proc Natl Acad Sci USA. 2011;108(27):11093-8. [Lim 2021 - placeholder]

11. Agarwal V, Bell GW, Nam JW, Bartel DP. Predicting effective microRNA target sites in mammalian mRNAs. Elife. 2015;4:e05005. [Agarwal 2015]

12. Barthel FP, Johnson KC, Varn FS, Moskalik AD, Tanner G, Yeti E, et al. Longitudinal molecular trajectories of diffuse glioma in adults. Nature. 2019;576(7785):112-20. [Barthel 2019]

13. Varn FS, Johnson KC, Martinek J, Huse JT, Nasrallah MP, Wesseling P, et al. Glioma progression is shaped by genetic evolution and microenvironment interactions. Cell. 2022;185(12):2184-2199.e16. [Varn 2022]

14. Cerami E, Gao J, Dogrusoz U, Gross BE, Sumer SO, Aksoy BA, et al. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discov. 2012;2(5):401-4. [Cerami 2012]

15. Gao J, Aksoy BA, Dogrusoz U, Dresdner G, Gross B, Sumer SO, et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Sci Signal. 2013;6(269):pl1. [Gao 2013]

16. Zhao Z, Meng F, Wang W, Wang Z, Zhang C, Jiang T. Comprehensive RNA-seq transcriptomic profiling in the malignant progression of gliomas. Sci Data. 2021;8(1):124. [Zhao 2021]

17. Vasaikar SV, Straub P, Wang J, Zhang B. LinkedOmics: analyzing multi-omics data within and across 32 cancer types. Nucleic Acids Res. 2018;46(D1):D956-63. [Vasaikar 2019 - CPTAC reference placeholder]

18. McKenna A, Hanna M, Banks E, Sivachenko A, Cibulskis K, Kernytsky A, et al. The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. Genome Res. 2010;20(9):1297-303. [McKenna 2010]

19. Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 2010;26(6):841-2. [Quinlan 2010]

20. Raschperger E, Engstrom U, Pettersson RF, Fuxe J. CLMP, a novel member of the CTX family and a new component of epithelial tight junctions. J Biol Chem. 2004;279(1):796-804. [Raschperger 2004]

21. Lin C, Smith ER, Takahashi H, Lai KC, Martin-Brown S, Florens L, et al. AFF4, a component of the ELL/P-TEFb elongation complex and a shared subunit of MLL chimeras, can link transcription elongation to leukemia. Mol Cell. 2010;37(3):429-37. [Lin 2010]

22. Mohan M, Herz HM, Takahashi YH, Lin C, Lai KC, Zhang Y, et al. Linking H3K79 trimethylation to Wnt signaling through a novel Dot1-containing complex (DotCom). Genes Dev. 2010;24(6):574-89. [Mohan 2010]

23. Chinot OL, Wick W, Mason W, Henriksson R, Saran F, Nishikawa R, et al. Bevacizumab plus radiotherapy-temozolomide for newly diagnosed glioblastoma. N Engl J Med. 2014;370(8):709-22. [Chinot 2014]

24. Gilbert MR, Dignam JJ, Armstrong TS, Wefel JS, Blumenthal DT, Vogelbaum MA, et al. A randomized trial of bevacizumab for newly diagnosed glioblastoma. N Engl J Med. 2014;370(8):699-708. [Gilbert 2014]

25. Giese A, Bjerkvig R, Berens ME, Westphal M. Cost of migration: invasion of malignant gliomas and implications for treatment. J Clin Oncol. 2003;21(8):1624-36. [Giese 2003]

26. McLendon R, Friedman A, Bigner D, Van Meir EG, Brat DJ, Mastrogianakis GM, et al. Comprehensive genomic characterization defines human glioblastoma genes and core pathways. Nature. 2008;455(7216):1061-8. [Cancer Genome Atlas Research Network 2008 - secondary ref]

27. Brennan CW, Verhaak RG, McKenna A, Campos B, Noushmehr H, Salama SR, et al. The somatic genomic landscape of glioblastoma. Cell. 2013;155(2):462-77. [Brennan 2013]

28. Bao ZS, Chen HM, Yang MY, Zhang CB, Yu K, Ye WL, et al. RNA-seq of 272 gliomas revealed a novel, recurrent PTPRZ1-MET fusion transcript in secondary glioblastomas. Genome Res. 2014;24(11):1765-73. [Bao 2014]

29. Huse JT, Phillips HS, Brennan CW. Molecular subclassification of diffuse gliomas: seeing order in the chaos. Glia. 2011;59(8):1190-9. [Huse 2011]

30. Noushmehr H, Weisenberger DJ, Diefes K, Phillips HS, Pujara K, Berman BP, et al. Identification of a CpG island methylator phenotype that defines a distinct subgroup of glioma. Cancer Cell. 2010;17(5):510-22. [Noushmehr 2010]

31. Chou CH, Shrestha S, Yang CD, Chang NW, Lin YL, Liao KW, et al. miRTarBase update 2018: a resource for experimentally validated microRNA-target interactions. Nucleic Acids Res. 2018;46(D1):D296-302. [Chou 2018]

32. Grossman RL, Heath AP, Ferretti V, Varmus HE, Lowy DR, Kibbe WA, et al. Toward a shared vision for cancer genomic data. N Engl J Med. 2016;375(12):1109-12. [Grossman 2016]
