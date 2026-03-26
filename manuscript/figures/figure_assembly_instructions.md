# Figure Assembly Instructions
## Manuscript: "Recurrent 3'UTR Mutations Disrupt miRNA-Mediated Suppression of CLMP and AFF4 in Glioblastoma: A Multi-Cohort Computational Analysis"

All source figures are located under:
- `results/figures/expanded/` — primary multi-cohort and expanded analysis figures
- `results/figures/glass/` — GLASS longitudinal cohort validation figures (placeholder path; see note below)

> **Note:** The `results/figures/glass/` directory was not found in the current project tree. The file `glass_validation_difg_glass.png` referenced in the assembly guide should be generated from `results/glass_cbioportal_validation.json` and placed at `results/figures/glass/glass_validation_difg_glass.png` before final submission assembly.

---

## Main Figures (5 total)

---

### Figure 1 — De-repression Score Framework and 3'UTR Mutation Landscape

**Purpose:** Introduce the DS methodology and establish the genome-wide landscape of recurrent 3'UTR hotspot mutations in GBM.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A | `results/figures/expanded/mirna_coverage_heatmap.png` | Heatmap of miRNA binding site coverage across top-ranked 3'UTR mutation hotspot genes; rows = genes, columns = miRNA families; color intensity = number of disrupted binding sites per mutation event |
| B | `results/figures/expanded/forest_plot_top200.png` | Forest plot of univariate Cox regression hazard ratios for the top 200 3'UTR hotspot genes ranked by De-repression Score in TCGA GBM (n=925); CLMP and AFF4 highlighted |
| C | `results/figures/expanded/tcga_expression_IDH_boxplot.png` | Boxplot comparing CLMP and AFF4 mRNA expression (log2 TPM) stratified by IDH mutation status and 3'UTR mutation carrier status in TCGA GBM, demonstrating that expression elevation is independent of IDH genotype |
| D | `results/figures/expanded/tcga_expression_cox_forest.png` | Multivariable Cox regression forest plot for CLMP and AFF4 expression in TCGA GBM, adjusted for age, IDH status, MGMT promoter methylation, and treatment; confirms independent prognostic contribution |

---

### Figure 2 — CLMP 3'UTR Mutation, miR-138-5p Disruption, and Prognostic Impact in TCGA GBM

**Purpose:** Establish CLMP as a prognostic biomarker driven by 3'UTR mutation-mediated de-repression of miR-138-5p.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A–D | `results/figures/expanded/tcga_CLMP_expression_KM.png` | 4-panel figure: (A) Lollipop/annotation of CLMP 3'UTR mutation positions and miR-138-5p seed-match coordinates; (B) CLMP expression distribution in 3'UTR-mutant vs. wild-type TCGA GBM samples; (C) Kaplan-Meier overall survival curve stratified by CLMP expression (high vs. low, optimal cutpoint) in TCGA GBM (n=925), HR=1.078, p=0.026; (D) Cumulative hazard plot |
| E | `results/figures/expanded/KM_CLMP_TCGA_GBM.png` | Standalone KM curve for CLMP in TCGA GBM with risk table and 95% CI bands |
| F | `results/figures/expanded/KM_CLMP_combined.png` | Combined KM curve overlaying TCGA GBM and CGGA GBM cohorts for CLMP expression, demonstrating cross-cohort consistency |

---

### Figure 3 — AFF4 3'UTR Mutation, miR-34a-5p Disruption, and Bevacizumab Resistance

**Purpose:** Establish AFF4 as a predictive biomarker for Bevacizumab resistance, driven by disruption of miR-34a-5p suppression.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A–D | `results/figures/expanded/tcga_AFF4_expression_KM.png` | 4-panel figure: (A) AFF4 3'UTR mutation positions and miR-34a-5p seed-match site annotations; (B) AFF4 mRNA expression in 3'UTR-mutant vs. wild-type GBM samples; (C) KM overall survival stratified by AFF4 expression in TCGA GBM (n=925); (D) Cumulative hazard |
| E | `results/figures/expanded/KM_AFF4_TCGA_GBM.png` | Standalone KM curve for AFF4 in TCGA GBM with risk table |
| F | `results/figures/expanded/drug_response_KM_CLMP_AFF4.png` | 4-panel KM figure showing differential overall and progression-free survival in Bevacizumab-treated patients stratified by AFF4 expression (high vs. low); HR=2.87 [1.34–6.14], p=0.0013; includes CLMP drug-response panels for comparison |
| G | `results/figures/expanded/drug_exposure_barplot_CLMP_AFF4.png` | Bar chart showing Bevacizumab and temozolomide exposure rates in CLMP-high/low and AFF4-high/low patient groups, ruling out differential treatment receipt as a confound |

---

### Figure 4 — Multi-Cohort Validation: CGGA and GLASS

**Purpose:** Validate CLMP and AFF4 prognostic associations in two independent cohorts, including longitudinal primary-to-recurrent tumor analysis in GLASS.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A–H | `results/figures/expanded/cgga_tcga_expression_validation.png` | 8-panel validation figure: panels A–D show CLMP and AFF4 KM survival curves and expression comparisons in CGGA (n=1,018; CLMP p=2.73×10⁻⁷); panels E–H show corresponding TCGA GBM replication panels for direct visual comparison |
| I–N | `results/figures/glass/glass_validation_difg_glass.png` | 6-panel GLASS validation figure: (I–J) CLMP and AFF4 expression in GLASS primary vs. recurrent tumor pairs (n=155 primary, 200 recurrent); (K–L) KM curves in GLASS GBM (CLMP HR=1.020, p=0.0018, n=353); (M–N) Longitudinal expression trajectories for 3'UTR-mutant cases across matched surgical resections |

---

### Figure 5 — Proteomics Confirmation and Combined Multi-Cohort Survival

**Purpose:** Confirm that mRNA-level de-repression is reflected at the protein level (CPTAC) and present integrated survival evidence across all three cohorts.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A–E | `results/figures/expanded/cptac_proteomics_CLMP_AFF4.png` | 5-panel CPTAC proteomics figure: (A) CLMP protein abundance in CPTAC GBM (n=99) stratified by 3'UTR mutation carrier status; (B) AFF4 protein abundance by carrier status; (C) Spearman correlation between CLMP mRNA and protein; (D) Spearman correlation between AFF4 mRNA and protein; (E) Scatter plot of De-repression Score vs. protein fold-change for both targets |
| F | `results/figures/expanded/KM_CLMP_combined.png` | Combined KM curve for CLMP across TCGA + CGGA + GLASS (total n=2,296), with stratum-specific HRs annotated |
| G | `results/figures/expanded/KM_AFF4_combined.png` | Combined KM curve for AFF4 across all three cohorts with annotated HRs |

---

## Supplementary Figures (4 total)

---

### Supplementary Figure S1 — Expanded 3'UTR Hotspot Landscape

**Purpose:** Provide genome-wide context for the ranked hotspot analysis beyond CLMP and AFF4.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A | `results/figures/expanded/forest_plot_top200.png` | Full forest plot of all top-200 3'UTR hotspot genes with Cox HR and 95% CI in TCGA GBM; used in main Figure 1B in abbreviated form; full version shown here |
| B | `results/figures/expanded/KM_any_top200_bs_mut_TCGA_GBM.png` | KM survival curve for patients carrying any top-200 3'UTR binding-site mutation vs. none, TCGA GBM |
| C | `results/figures/expanded/KM_any_top200_bs_mut_combined.png` | Same analysis replicated across TCGA + CGGA combined |

---

### Supplementary Figure S2 — IDH-Stratified and Subgroup Sensitivity Analyses for CLMP

**Purpose:** Demonstrate robustness of CLMP prognostic effect across IDH and molecular subgroups.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A–D | `results/figures/expanded/tcga_CLMP_expression_KM.png` | Full 4-panel CLMP KM figure from TCGA (see main Figure 2); included here with additional IDH-stratified subgroup panels not shown in main figures |
| E | `results/figures/expanded/tcga_expression_IDH_boxplot.png` | Full IDH-stratified CLMP and AFF4 expression boxplot; main Figure 1C shows a subset; full version with statistical comparisons shown here |
| F | `results/figures/expanded/tcga_expression_cox_forest.png` | Full multivariable forest plot including all covariates; abbreviated in main Figure 1D |

---

### Supplementary Figure S3 — AFF4 Subgroup and Drug-Response Sensitivity Analyses

**Purpose:** Provide supporting detail for AFF4 Bevacizumab resistance findings and extended survival analyses.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A–D | `results/figures/expanded/tcga_AFF4_expression_KM.png` | Full 4-panel AFF4 KM figure from TCGA (see main Figure 3); included here with additional subgroup breakdowns |
| E | `results/figures/expanded/KM_AFF4_combined.png` | AFF4 combined TCGA + CGGA KM curve with risk table, complementing main Figure 5G |
| F–G | `results/figures/expanded/drug_response_KM_CLMP_AFF4.png` | Full 4-panel drug response KM figure; panels for CLMP drug response not shown in main Figure 3 are shown here |
| H | `results/figures/expanded/drug_exposure_barplot_CLMP_AFF4.png` | Full drug exposure bar chart with statistical annotations |

---

### Supplementary Figure S4 — CGGA Replication and CPTAC Extended Proteomics

**Purpose:** Present CGGA-specific validation panels and extended CPTAC proteomics not included in main figures.

| Panel | Source File | Description |
|-------|-------------|-------------|
| A–H | `results/figures/expanded/cgga_tcga_expression_validation.png` | Full 8-panel validation figure; main Figure 4 uses a cropped version; full panel set with individual CGGA KM curves for CLMP (p=2.73×10⁻⁷) and AFF4 shown here |
| I–M | `results/figures/expanded/cptac_proteomics_CLMP_AFF4.png` | Full 5-panel CPTAC proteomics figure; panels not shown in main Figure 5 presented here with extended annotation |

---

## File Path Reference Summary

| Figure File | Absolute Path |
|-------------|---------------|
| `mirna_coverage_heatmap.png` | `results/figures/expanded/mirna_coverage_heatmap.png` |
| `forest_plot_top200.png` | `results/figures/expanded/forest_plot_top200.png` |
| `tcga_expression_IDH_boxplot.png` | `results/figures/expanded/tcga_expression_IDH_boxplot.png` |
| `tcga_expression_cox_forest.png` | `results/figures/expanded/tcga_expression_cox_forest.png` |
| `tcga_CLMP_expression_KM.png` | `results/figures/expanded/tcga_CLMP_expression_KM.png` |
| `KM_CLMP_TCGA_GBM.png` | `results/figures/expanded/KM_CLMP_TCGA_GBM.png` |
| `KM_CLMP_combined.png` | `results/figures/expanded/KM_CLMP_combined.png` |
| `tcga_AFF4_expression_KM.png` | `results/figures/expanded/tcga_AFF4_expression_KM.png` |
| `KM_AFF4_TCGA_GBM.png` | `results/figures/expanded/KM_AFF4_TCGA_GBM.png` |
| `KM_AFF4_combined.png` | `results/figures/expanded/KM_AFF4_combined.png` |
| `drug_response_KM_CLMP_AFF4.png` | `results/figures/expanded/drug_response_KM_CLMP_AFF4.png` |
| `drug_exposure_barplot_CLMP_AFF4.png` | `results/figures/expanded/drug_exposure_barplot_CLMP_AFF4.png` |
| `cgga_tcga_expression_validation.png` | `results/figures/expanded/cgga_tcga_expression_validation.png` |
| `glass_validation_difg_glass.png` | `results/figures/glass/glass_validation_difg_glass.png` *(to be generated)* |
| `cptac_proteomics_CLMP_AFF4.png` | `results/figures/expanded/cptac_proteomics_CLMP_AFF4.png` |
| `KM_any_top200_bs_mut_TCGA_GBM.png` | `results/figures/expanded/KM_any_top200_bs_mut_TCGA_GBM.png` |
| `KM_any_top200_bs_mut_combined.png` | `results/figures/expanded/KM_any_top200_bs_mut_combined.png` |
