#!/usr/bin/env python3
"""
Script 10: GLASS Cohort Validation
===================================
Downloads GLASS data from cBioPortal (no authentication required) and validates:
1. 3'UTR mutations: CLMP and AFF4 hotspot presence
2. Clinical associations: IDH-stratified survival with CLMP/AFF4
3. RNA-seq expression: CLMP/AFF4 expression analysis
4. Longitudinal analysis: Primary vs recurrent tumor expression

GLASS studies used:
- difg_glass (2022, n=329 patients, 629 samples) — preferred, larger
- difg_glass_2019 (Nature 2019, n=222 patients, 444 samples) — original WGS

Hotspots to validate (hg19 coordinates):
- CLMP: chr11:123073397 T>G (miR-138-5p, 17 GBM cases in TCGA)
- AFF4: chr5:132880996 T>G (miR-34a-5p, 31 GBM cases in TCGA)
"""

import os
import sys
import json
import time
import logging
import requests
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from pathlib import Path
from scipy import stats

# Survival analysis
try:
    from lifelines import KaplanMeierFitter
    from lifelines.statistics import logrank_test
    from lifelines import CoxPHFitter
    HAS_LIFELINES = True
except ImportError:
    HAS_LIFELINES = False
    print("WARNING: lifelines not available, survival analysis skipped")

# ─── Project paths ───────────────────────────────────────────────────────────
PROJECT_DIR = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR-mutations-cancers")
DATA_DIR    = PROJECT_DIR / "data" / "glass"
RESULTS_DIR = PROJECT_DIR / "results" / "glass"
FIGURES_DIR = PROJECT_DIR / "results" / "figures" / "glass"
LOG_DIR     = PROJECT_DIR / "logs"

for d in [DATA_DIR, RESULTS_DIR, FIGURES_DIR, LOG_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# ─── Logging ─────────────────────────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.FileHandler(LOG_DIR / "glass_validation.log"),
        logging.StreamHandler(sys.stdout)
    ]
)
log = logging.getLogger(__name__)

# ─── cBioPortal API ──────────────────────────────────────────────────────────
CBIO_BASE = "https://www.cbioportal.org/api"
HEADERS   = {"Content-Type": "application/json", "Accept": "application/json"}

# GLASS study IDs
GLASS_STUDY = "difg_glass"          # Larger (2022, 329 pts)
GLASS_2019  = "difg_glass_2019"     # Original WGS paper

# Target genes and hotspots (hg19)
TARGET_GENES = {
    "CLMP": {
        "entrez_id": 79827,
        "hotspot_chrom": "11",
        "hotspot_pos": 123073397,
        "hotspot_ref": "T",
        "hotspot_alt": "G",
        "mirna": "hsa-miR-138-5p",
        "tcga_n": 17
    },
    "AFF4": {
        "entrez_id": 27125,
        "hotspot_chrom": "5",
        "hotspot_pos": 132880996,
        "hotspot_ref": "T",
        "hotspot_alt": "G",
        "mirna": "hsa-miR-34a-5p",
        "tcga_n": 31
    }
}

# ─── API helper functions ─────────────────────────────────────────────────────

def cbio_get(endpoint, params=None, retries=3, delay=2):
    """GET request with retry logic."""
    url = f"{CBIO_BASE}/{endpoint}"
    for attempt in range(retries):
        try:
            resp = requests.get(url, params=params, headers=HEADERS, timeout=60)
            if resp.status_code == 200:
                return resp.json()
            else:
                log.warning(f"GET {endpoint} → {resp.status_code}")
        except requests.exceptions.RequestException as e:
            log.warning(f"Attempt {attempt+1} failed: {e}")
            if attempt < retries - 1:
                time.sleep(delay * (attempt + 1))
    return None


def cbio_post(endpoint, body, retries=3, delay=2):
    """POST request with retry logic."""
    url = f"{CBIO_BASE}/{endpoint}"
    for attempt in range(retries):
        try:
            resp = requests.post(url, json=body, headers=HEADERS, timeout=120)
            if resp.status_code == 200:
                if not resp.text.strip():
                    return []  # empty body is a valid empty result
                return resp.json()
            else:
                log.warning(f"POST {endpoint} → {resp.status_code}: {resp.text[:200]}")
        except requests.exceptions.RequestException as e:
            log.warning(f"Attempt {attempt+1} failed: {e}")
            if attempt < retries - 1:
                time.sleep(delay * (attempt + 1))
    return None


def get_sample_list_id(study_id, list_type="all"):
    """Get sample list ID for a study."""
    lists = cbio_get(f"studies/{study_id}/sample-lists")
    if not lists:
        return None
    # Prefer specific list types
    priority = {
        "mutations": ["sequenced", "all"],
        "mrna": ["rna_seq_mrna", "all"],
        "all": ["all", "sequenced"]
    }
    for suffix in priority.get(list_type, ["all"]):
        for sl in lists:
            if sl["sampleListId"].endswith(f"_{suffix}"):
                return sl["sampleListId"]
    return lists[0]["sampleListId"] if lists else None


# ─── Step 1: Get clinical data ────────────────────────────────────────────────

def download_clinical_data(study_id):
    """Download clinical data for patients in a GLASS study."""
    log.info(f"Downloading clinical data for {study_id}...")

    # Get all patients (for count/logging only)
    patients = cbio_get(f"studies/{study_id}/patients?pageSize=10000")
    if not patients:
        log.error("Failed to get patients")
        return None
    log.info(f"  Found {len(patients)} patients")

    # Get patient-level clinical data via GET (cBioPortal v2/v3 correct endpoint)
    clinical = cbio_get(
        f"studies/{study_id}/clinical-data",
        params={"clinicalDataType": "PATIENT", "pageSize": 100000}
    )
    if not clinical:
        log.warning("Patient-level clinical GET failed, got empty result")
        clinical = []
    else:
        log.info(f"  Patient clinical records: {len(clinical)}")

    # Also get sample-level clinical data via GET
    samples = cbio_get(f"studies/{study_id}/samples?pageSize=10000")
    if samples:
        log.info(f"  Found {len(samples)} samples")

        sample_clin = cbio_get(
            f"studies/{study_id}/clinical-data",
            params={"clinicalDataType": "SAMPLE", "pageSize": 100000}
        )
        if sample_clin:
            log.info(f"  Sample clinical records: {len(sample_clin)}")
            clinical.extend(sample_clin)

    if not clinical:
        log.error("No clinical data retrieved")
        return None

    # Convert to DataFrame
    df = pd.DataFrame(clinical)
    log.info(f"  Retrieved {len(df)} clinical attributes")

    # Pivot to wide format
    if "patientId" in df.columns:
        id_col = "patientId"
    else:
        id_col = "sampleId"

    if "clinicalAttributeId" in df.columns and "value" in df.columns:
        wide = df.pivot_table(
            index=id_col,
            columns="clinicalAttributeId",
            values="value",
            aggfunc="first"
        ).reset_index()
    else:
        wide = df

    log.info(f"  Clinical attributes: {list(wide.columns)}")

    # Save
    out_file = DATA_DIR / f"{study_id}_clinical.tsv"
    wide.to_csv(out_file, sep="\t", index=False)
    log.info(f"  Saved to {out_file}")

    return wide


def parse_glass_clinical(df_clin):
    """Extract key clinical fields from GLASS clinical data."""
    # Map common GLASS clinical attribute names
    col_map = {
        "OS_MONTHS": ["OS_MONTHS", "os_months", "OVERALL_SURVIVAL_MONTHS"],
        "OS_STATUS": ["OS_STATUS", "os_status", "OVERALL_SURVIVAL_STATUS", "VITAL_STATUS"],
        "IDH_STATUS": ["IDH_STATUS", "IDH1_STATUS", "IDH_MUTATION_STATUS", "IDH"],
        "TUMOR_TYPE": ["TUMOR_TYPE", "SAMPLE_TYPE", "tumor_type"],
        "TUMOR_TIMEPOINT": ["TUMOR_TIMEPOINT", "SAMPLE_TYPE", "timepoint", "TIME_POINT"],
        "IDH_CODEL_SUBTYPE": ["IDH_CODEL_SUBTYPE", "SUBTYPE", "IDH_SUBTYPE"],
        "GRADE": ["GRADE", "WHO_GRADE", "TUMOR_GRADE"],
        "AGE": ["AGE", "AGE_AT_DIAGNOSIS", "DIAGNOSIS_AGE"]
    }

    result = {}
    for target, candidates in col_map.items():
        for cand in candidates:
            if cand in df_clin.columns:
                result[target] = cand
                break
        if target not in result:
            # Case-insensitive search
            for col in df_clin.columns:
                if any(c.lower() in col.lower() for c in candidates):
                    result[target] = col
                    break

    log.info(f"  Clinical field mapping: {result}")
    return result


# ─── Step 2: Download mutations ───────────────────────────────────────────────

def download_mutations(study_id, gene_info):
    """Download mutations for target genes from GLASS."""
    log.info(f"Downloading mutations for {list(gene_info.keys())} from {study_id}...")

    # Get molecular profile ID for mutations
    profiles = cbio_get(f"studies/{study_id}/molecular-profiles")
    if not profiles:
        log.error("No molecular profiles found")
        return None

    mut_profile = None
    for p in profiles:
        if p.get("molecularAlterationType") == "MUTATION_EXTENDED":
            mut_profile = p["molecularProfileId"]
            break

    if not mut_profile:
        log.error("No mutation profile found")
        return None

    log.info(f"  Using mutation profile: {mut_profile}")

    # Get sample list
    sample_list_id = get_sample_list_id(study_id, "mutations")
    log.info(f"  Sample list: {sample_list_id}")

    all_mutations = []
    for gene_name, info in gene_info.items():
        entrez_id = info["entrez_id"]
        log.info(f"  Querying {gene_name} (Entrez: {entrez_id})...")

        body = {
            "entrezGeneIds": [entrez_id],
            "sampleListId": sample_list_id
        }
        muts = cbio_post(
            f"molecular-profiles/{mut_profile}/mutations/fetch?pageSize=10000",
            body=body
        )

        if muts:
            for m in muts:
                m["query_gene"] = gene_name
            all_mutations.extend(muts)
            log.info(f"    {gene_name}: {len(muts)} mutations")
        else:
            log.warning(f"    {gene_name}: No mutations returned")

    if not all_mutations:
        log.warning("No mutations found for any gene")
        return pd.DataFrame()

    df = pd.DataFrame(all_mutations)
    out_file = DATA_DIR / f"{study_id}_mutations_CLMP_AFF4.tsv"
    df.to_csv(out_file, sep="\t", index=False)
    log.info(f"  Saved {len(df)} mutations to {out_file}")

    return df


def find_hotspot_mutations(df_mut, gene_info):
    """Identify hotspot mutations matching our CLMP/AFF4 3'UTR sites."""
    if df_mut is None or len(df_mut) == 0:
        return {}

    results = {}
    for gene, info in gene_info.items():
        gene_muts = df_mut[df_mut["query_gene"] == gene].copy()

        if len(gene_muts) == 0:
            results[gene] = {"total_muts": 0, "hotspot_muts": 0, "hotspot_samples": []}
            continue

        log.info(f"\n  {gene} mutations ({len(gene_muts)} total):")

        # Show all mutation types
        if "mutationType" in gene_muts.columns:
            type_counts = gene_muts["mutationType"].value_counts()
            log.info(f"    By type: {dict(type_counts)}")

        # Check for 3'UTR variants
        utr_cols = [c for c in gene_muts.columns if "utr" in c.lower() or "3prime" in c.lower()
                    or "consequence" in c.lower() or "variant_class" in c.lower()]

        # Try to find hotspot by position
        hotspot_pos = info["hotspot_pos"]
        hotspot_alt = info["hotspot_alt"]

        hotspot_mask = pd.Series([False] * len(gene_muts), index=gene_muts.index)

        for pos_col in ["startPosition", "start_position", "position", "proteinPosStart"]:
            if pos_col in gene_muts.columns:
                try:
                    pos_match = gene_muts[pos_col].astype(str).str.contains(str(hotspot_pos), na=False)
                    hotspot_mask |= pos_match
                except:
                    pass

        # Also check by alteration
        for alt_col in ["referenceAllele", "tumorSeqAllele2", "alteration"]:
            if alt_col in gene_muts.columns:
                alt_match = gene_muts[alt_col].astype(str) == hotspot_alt
                hotspot_mask_alt = alt_match & hotspot_mask
                if hotspot_mask_alt.sum() > 0:
                    hotspot_mask = hotspot_mask_alt

        hotspot_muts = gene_muts[hotspot_mask]

        # Get all sample IDs with any mutation in this gene
        sample_col = "sampleId" if "sampleId" in gene_muts.columns else "sample_id"
        if sample_col in gene_muts.columns:
            all_mut_samples = gene_muts[sample_col].tolist()
        else:
            all_mut_samples = []

        results[gene] = {
            "total_muts": len(gene_muts),
            "total_samples_mutated": len(set(all_mut_samples)),
            "hotspot_muts": len(hotspot_muts),
            "hotspot_samples": hotspot_muts[sample_col].tolist() if len(hotspot_muts) > 0 and sample_col in hotspot_muts.columns else [],
            "all_mutations": gene_muts
        }

        log.info(f"    Total mutations: {len(gene_muts)}, Hotspot ({hotspot_pos}): {len(hotspot_muts)}")

        # Show all mutations for inspection
        show_cols = [c for c in ["sampleId", "mutationType", "startPosition", "endPosition",
                                  "referenceAllele", "tumorSeqAllele2", "proteinChange",
                                  "mutationStatus", "validationStatus"]
                     if c in gene_muts.columns]
        if show_cols and len(gene_muts) > 0:
            log.info(f"    Mutations:\n{gene_muts[show_cols].to_string()}")

    return results


# ─── Step 3: Download RNA-seq data ───────────────────────────────────────────

def download_rnaseq_expression(study_id, gene_info):
    """Download RNA-seq expression data for CLMP and AFF4 from GLASS."""
    log.info(f"Downloading RNA-seq expression from {study_id}...")

    # Get molecular profiles
    profiles = cbio_get(f"studies/{study_id}/molecular-profiles")
    if not profiles:
        return None

    # Find RNA-seq profile
    rna_profile = None
    for p in profiles:
        if p.get("molecularAlterationType") == "MRNA_EXPRESSION":
            # Prefer TPM over Z-scores
            if "tpm" in p["molecularProfileId"].lower() and "zscore" not in p["molecularProfileId"].lower():
                rna_profile = p["molecularProfileId"]
                break
            elif "rna_seq_mrna" in p["molecularProfileId"] and "zscore" not in p["molecularProfileId"].lower():
                rna_profile = p["molecularProfileId"]

    # Fallback: any MRNA_EXPRESSION profile without z-score
    if not rna_profile:
        for p in profiles:
            if (p.get("molecularAlterationType") == "MRNA_EXPRESSION" and
                "zscore" not in p["molecularProfileId"].lower() and
                "median" not in p["molecularProfileId"].lower()):
                rna_profile = p["molecularProfileId"]
                break

    if not rna_profile:
        log.warning("No suitable RNA-seq profile found")
        return None

    log.info(f"  Using RNA profile: {rna_profile}")

    # Get sample list for RNA-seq
    sample_list_id = get_sample_list_id(study_id, "mrna")
    log.info(f"  Sample list: {sample_list_id}")

    all_expr = []
    for gene_name, info in gene_info.items():
        entrez_id = info["entrez_id"]
        log.info(f"  Querying expression for {gene_name}...")

        body = {
            "entrezGeneIds": [entrez_id],
            "sampleListId": sample_list_id
        }
        expr = cbio_post(
            f"molecular-profiles/{rna_profile}/molecular-data/fetch?pageSize=10000",
            body=body
        )

        if expr:
            for e in expr:
                e["query_gene"] = gene_name
            all_expr.extend(expr)
            log.info(f"    {gene_name}: {len(expr)} samples with expression")
        else:
            log.warning(f"    {gene_name}: No expression data returned")

    if not all_expr:
        return None

    df = pd.DataFrame(all_expr)
    out_file = DATA_DIR / f"{study_id}_expression_CLMP_AFF4.tsv"
    df.to_csv(out_file, sep="\t", index=False)
    log.info(f"  Saved {len(df)} expression values to {out_file}")

    return df


def prepare_expression_matrix(df_expr, df_clin, clin_field_map, study_id):
    """Merge expression with clinical data and get sample metadata."""
    if df_expr is None or len(df_expr) == 0:
        return None

    # Pivot expression: one row per sample, one column per gene
    if "sampleId" not in df_expr.columns:
        log.warning("No sampleId in expression data")
        return None

    expr_wide = df_expr.pivot_table(
        index="sampleId",
        columns="query_gene",
        values="value",
        aggfunc="first"
    ).reset_index()

    log.info(f"  Expression matrix: {expr_wide.shape} (samples × genes)")

    # Get sample metadata (timepoint, IDH status, etc.)
    samples_meta = cbio_get(f"studies/{study_id}/samples?pageSize=10000")
    if samples_meta:
        meta_df = pd.DataFrame(samples_meta)[["sampleId", "patientId"]].drop_duplicates()
    else:
        meta_df = pd.DataFrame({"sampleId": expr_wide["sampleId"].tolist()})
        meta_df["patientId"] = meta_df["sampleId"].str.rsplit("-", n=1).str[0]

    expr_wide = expr_wide.merge(meta_df, on="sampleId", how="left")

    # Get sample-level clinical attributes
    sample_ids = expr_wide["sampleId"].tolist()
    sample_clin = cbio_get(
        f"studies/{study_id}/clinical-data",
        params={"clinicalDataType": "SAMPLE", "pageSize": 100000}
    )

    if sample_clin:
        samp_df = pd.DataFrame(sample_clin)
        if "clinicalAttributeId" in samp_df.columns and "value" in samp_df.columns:
            samp_wide = samp_df.pivot_table(
                index="sampleId",
                columns="clinicalAttributeId",
                values="value",
                aggfunc="first"
            ).reset_index()
            expr_wide = expr_wide.merge(samp_wide, on="sampleId", how="left")
            log.info(f"  Sample clinical attrs: {list(samp_wide.columns)}")

    # Merge patient-level clinical
    patient_ids = expr_wide["patientId"].dropna().tolist()
    if patient_ids:
        pat_clin = cbio_get(
            f"studies/{study_id}/clinical-data",
            params={"clinicalDataType": "PATIENT", "pageSize": 100000}
        )
        if pat_clin:
            pat_df = pd.DataFrame(pat_clin)
            if "clinicalAttributeId" in pat_df.columns:
                pat_wide = pat_df.pivot_table(
                    index="patientId",
                    columns="clinicalAttributeId",
                    values="value",
                    aggfunc="first"
                ).reset_index()
                expr_wide = expr_wide.merge(pat_wide, on="patientId", how="left")

    log.info(f"  Final merged matrix: {expr_wide.shape}")
    log.info(f"  Columns: {list(expr_wide.columns)}")

    return expr_wide


# ─── Step 4: Analysis ─────────────────────────────────────────────────────────

def detect_clinical_columns(df):
    """Auto-detect clinical column names in GLASS data."""
    found = {}

    # OS months
    for c in df.columns:
        if any(k in c.upper() for k in ["OS_MONTHS", "OVERALL_SURVIVAL_MONTH", "SURVIVAL_MONTHS"]):
            found["os_months"] = c
            break

    # OS status
    for c in df.columns:
        if any(k in c.upper() for k in ["OS_STATUS", "VITAL_STATUS", "DECEASED", "DEAD"]):
            found["os_status"] = c
            break

    # IDH status
    for c in df.columns:
        if any(k in c.upper() for k in ["IDH_STATUS", "IDH1_STATUS", "IDH_MUTATION", "IDH_CODEL"]):
            found["idh"] = c
            break

    # Tumor timepoint (primary vs recurrent)
    for c in df.columns:
        if any(k in c.upper() for k in ["TIMEPOINT", "TIME_POINT", "TUMOR_TYPE", "SAMPLE_TYPE"]):
            found["timepoint"] = c
            break

    # Grade
    for c in df.columns:
        if any(k in c.upper() for k in ["GRADE", "WHO_GRADE"]):
            found["grade"] = c
            break

    log.info(f"  Auto-detected clinical columns: {found}")
    return found


def run_survival_analysis_glass(df, gene_name, clin_cols, out_dir):
    """Run KM survival analysis for CLMP or AFF4 expression in GLASS."""
    if not HAS_LIFELINES:
        log.warning("lifelines not available, skipping survival analysis")
        return None

    if gene_name not in df.columns:
        log.warning(f"{gene_name} not in expression data")
        return None

    os_m_col  = clin_cols.get("os_months")
    os_s_col  = clin_cols.get("os_status")

    if not os_m_col or not os_s_col:
        log.warning(f"OS columns not found for {gene_name} survival analysis")
        return None

    df = df.copy()

    # Parse OS months
    df["_os_months"] = pd.to_numeric(df[os_m_col], errors="coerce")

    # Parse event
    if os_s_col in df.columns:
        df["_event"] = df[os_s_col].astype(str).str.upper().isin(
            ["DECEASED", "DEAD", "1", "TRUE", "1:DECEASED", "DIED"]
        ).astype(int)
    else:
        log.warning("Could not parse OS status")
        return None

    df = df.dropna(subset=["_os_months", "_event", gene_name])
    df = df[df["_os_months"] > 0]

    if len(df) < 20:
        log.warning(f"Too few samples for {gene_name} survival (n={len(df)})")
        return None

    # Median split
    median_val = df[gene_name].median()
    df["_expr_group"] = (df[gene_name] > median_val).map({True: "High", False: "Low"})

    high_group = df[df["_expr_group"] == "High"]
    low_group  = df[df["_expr_group"] == "Low"]

    # Log-rank test
    lr = logrank_test(
        high_group["_os_months"], low_group["_os_months"],
        event_observed_A=high_group["_event"],
        event_observed_B=low_group["_event"]
    )

    result = {
        "gene": gene_name,
        "n_total": len(df),
        "n_high": len(high_group),
        "n_low": len(low_group),
        "median_expr": median_val,
        "logrank_p": lr.p_value,
        "high_median_os": high_group["_os_months"].median(),
        "low_median_os": low_group["_os_months"].median()
    }

    # Cox PH (IDH-adjusted if available)
    idh_col = clin_cols.get("idh")
    cox_res = None

    if idh_col and idh_col in df.columns:
        # GLASS uses IDH_CODEL_STATUS: "IDHmut-codel", "IDHmut-non-codel", "IDHwt"
        # Also handle other formats: "MUTANT", "MUT", etc.
        def parse_idh(val):
            v = str(val).upper().strip()
            if any(k in v for k in ["IDHMUT", "IDH MUT", "IDH-MUT", "MUTANT", "MUT-",
                                      "POSITIVE", "IDH1 MUTANT", "IDH-MUTANT"]):
                return 1
            if v in ["MUT", "YES", "TRUE", "1"]:
                return 1
            return 0
        df["_idh_mut"] = df[idh_col].apply(parse_idh)

        # Check IDH variance
        if df["_idh_mut"].nunique() > 1 and df["_idh_mut"].sum() >= 3:
            cox_df = df[["_os_months", "_event", gene_name, "_idh_mut"]].dropna()
            if len(cox_df) >= 20:
                try:
                    cph = CoxPHFitter(penalizer=0.1)
                    cph.fit(cox_df, duration_col="_os_months", event_col="_event")
                    gene_row = cph.summary.loc[gene_name] if gene_name in cph.summary.index else None
                    if gene_row is not None:
                        cox_res = {
                            "hr": float(np.exp(gene_row["coef"])),
                            "hr_lower": float(np.exp(gene_row["coef lower 95%"])),
                            "hr_upper": float(np.exp(gene_row["coef upper 95%"])),
                            "p": float(gene_row["p"]),
                            "n_cox": len(cox_df)
                        }
                        result.update({f"cox_{k}": v for k, v in cox_res.items()})
                        log.info(f"  {gene_name} Cox (IDH-adj): HR={cox_res['hr']:.3f} "
                                 f"[{cox_res['hr_lower']:.3f}-{cox_res['hr_upper']:.3f}], p={cox_res['p']:.4f}")
                except Exception as e:
                    log.warning(f"Cox failed: {e}")

    log.info(f"  {gene_name}: n={len(df)}, logrank p={lr.p_value:.4f}, "
             f"High OS={high_group['_os_months'].median():.1f}m, "
             f"Low OS={low_group['_os_months'].median():.1f}m")

    return {"result": result, "df": df, "high": high_group, "low": low_group, "lr": lr}


def run_longitudinal_analysis(df, gene_name, timepoint_col, out_dir):
    """Compare expression between primary and recurrent tumors in GLASS."""
    if timepoint_col not in df.columns or gene_name not in df.columns:
        return None

    # Get unique timepoint values
    timepoints = df[timepoint_col].dropna().unique()
    log.info(f"  {gene_name} timepoints: {list(timepoints)}")

    # Identify primary and recurrent
    primary_kw = ["primary", "initial", "p0", "initial tumor", "1"]
    recurrent_kw = ["recurrent", "recurrence", "r1", "r2", "r3", "second", "2", "3"]

    primary_vals = [t for t in timepoints if any(k in str(t).lower() for k in primary_kw)]
    recurrent_vals = [t for t in timepoints if any(k in str(t).lower() for k in recurrent_kw)]

    if not primary_vals or not recurrent_vals:
        log.warning(f"  Cannot identify primary/recurrent: {list(timepoints)}")
        return None

    prim = df[df[timepoint_col].isin(primary_vals)][gene_name].dropna()
    recur = df[df[timepoint_col].isin(recurrent_vals)][gene_name].dropna()

    if len(prim) < 5 or len(recur) < 5:
        return None

    stat, pval = stats.mannwhitneyu(prim, recur, alternative="two-sided")

    result = {
        "gene": gene_name,
        "n_primary": len(prim),
        "n_recurrent": len(recur),
        "median_primary": prim.median(),
        "median_recurrent": recur.median(),
        "mw_stat": stat,
        "mw_pval": pval,
        "primary_vals": primary_vals,
        "recurrent_vals": recurrent_vals
    }

    log.info(f"  {gene_name} longitudinal: primary={prim.median():.2f} (n={len(prim)}), "
             f"recurrent={recur.median():.2f} (n={len(recur)}), p={pval:.4f}")

    return {"result": result, "prim": prim, "recur": recur}


# ─── Step 5: Visualization ───────────────────────────────────────────────────

def plot_glass_validation(surv_results, longit_results, mut_results, gene_info,
                          df_expr, clin_cols, figures_dir, study_id):
    """Create comprehensive GLASS validation figure."""

    n_genes = len(gene_info)
    n_rows = 3
    n_cols = 4

    fig = plt.figure(figsize=(20, 15))
    fig.suptitle(f"GLASS Cohort Validation ({study_id})\nCLMP & AFF4 3'UTR Hotspot Mutations",
                 fontsize=14, fontweight='bold', y=0.98)

    gs = gridspec.GridSpec(n_rows, n_cols, figure=fig, hspace=0.45, wspace=0.35)

    panel_idx = 0

    # ── Panel 1-2: KM curves (one per gene) ──
    for gene_name in gene_info.keys():
        ax = fig.add_subplot(gs[0, panel_idx])

        sr = surv_results.get(gene_name)
        if sr and HAS_LIFELINES:
            high = sr["high"]
            low  = sr["low"]
            lr   = sr["lr"]

            kmf_h = KaplanMeierFitter()
            kmf_l = KaplanMeierFitter()

            kmf_h.fit(high["_os_months"], event_observed=high["_event"], label=f"High {gene_name}")
            kmf_l.fit(low["_os_months"],  event_observed=low["_event"],  label=f"Low {gene_name}")

            kmf_h.plot_survival_function(ax=ax, color="#D94F3D", ci_show=True, linewidth=2)
            kmf_l.plot_survival_function(ax=ax, color="#4878CF", ci_show=True, linewidth=2)

            pval = lr.p_value
            pval_str = f"p={pval:.4f}" if pval >= 0.0001 else f"p={pval:.2e}"
            ax.set_title(f"GLASS: {gene_name} Expression\n"
                         f"(n={sr['result']['n_total']}, {pval_str})", fontsize=10)
            ax.set_xlabel("Months")
            ax.set_ylabel("Survival Probability")
            ax.legend(fontsize=8)
        else:
            ax.text(0.5, 0.5, f"KM\n{gene_name}\nNot available",
                    ha="center", va="center", fontsize=10)
            ax.set_title(f"GLASS: {gene_name} KM", fontsize=10)

        panel_idx += 1

    # ── Panel 3-4: Longitudinal expression (primary vs recurrent) ──
    for gene_name in gene_info.keys():
        ax = fig.add_subplot(gs[0, panel_idx])

        lr_res = longit_results.get(gene_name)
        if lr_res:
            prim_log  = np.log2(lr_res["prim"] + 1)
            recur_log = np.log2(lr_res["recur"] + 1)

            bp = ax.boxplot([prim_log, recur_log],
                            labels=["Primary", "Recurrent"],
                            patch_artist=True,
                            boxprops=dict(facecolor="lightblue", alpha=0.7),
                            medianprops=dict(color="red", linewidth=2))

            pval = lr_res["result"]["mw_pval"]
            pval_str = f"p={pval:.4f}" if pval >= 0.0001 else f"p={pval:.2e}"
            ax.set_title(f"GLASS Longitudinal: {gene_name}\n"
                         f"Primary vs Recurrent ({pval_str})", fontsize=10)
            ax.set_ylabel("log2(Expression+1)")
        else:
            ax.text(0.5, 0.5, f"Longitudinal\n{gene_name}\nNot available",
                    ha="center", va="center", fontsize=10)
            ax.set_title(f"Longitudinal: {gene_name}", fontsize=10)

        panel_idx = panel_idx + 1 if panel_idx < n_cols - 1 else panel_idx

    # ── Panel 5: Mutation summary ──
    ax5 = fig.add_subplot(gs[1, 0:2])

    mut_summary = []
    for gene_name, info in gene_info.items():
        mr = mut_results.get(gene_name, {})
        mut_summary.append({
            "Gene": gene_name,
            "TCGA hotspot (n)": info["tcga_n"],
            "GLASS total muts": mr.get("total_muts", 0),
            "GLASS samples mutated": mr.get("total_samples_mutated", 0),
            "GLASS hotspot": mr.get("hotspot_muts", 0),
            "miRNA target": info["mirna"]
        })

    df_ms = pd.DataFrame(mut_summary)

    ax5.axis("off")
    table = ax5.table(
        cellText=df_ms.values,
        colLabels=df_ms.columns,
        cellLoc="center",
        loc="center"
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1.2, 1.8)
    ax5.set_title(f"Mutation Summary: TCGA vs GLASS\n(GLASS study: {study_id})",
                  fontsize=11, fontweight='bold', pad=20)

    # ── Panel 6: IDH-stratified expression ──
    ax6 = fig.add_subplot(gs[1, 2:4])

    idh_col = clin_cols.get("idh")
    if df_expr is not None and idh_col and idh_col in df_expr.columns:
        genes_avail = [g for g in gene_info.keys() if g in df_expr.columns]

        if genes_avail:
            df_plot = df_expr.copy()
            df_plot["IDH_group"] = df_plot[idh_col].astype(str).str.upper().apply(
                lambda x: "IDH-Mut" if any(k in x for k in ["MUTANT", "MUT", "POSITIVE", "YES"])
                          else ("IDH-WT" if any(k in x for k in ["WILDTYPE", "WT", "WILD", "NEGATIVE", "NO"])
                                else "Unknown")
            )
            df_plot = df_plot[df_plot["IDH_group"] != "Unknown"]

            x_pos = 0
            colors = {"IDH-WT": "#D94F3D", "IDH-Mut": "#4878CF"}
            gene_positions = {}

            for g in genes_avail:
                for idh_grp, grp_df in df_plot.groupby("IDH_group"):
                    vals = np.log2(grp_df[g].dropna() + 1)
                    if len(vals) > 0:
                        bp = ax6.boxplot(vals, positions=[x_pos], widths=0.6,
                                         patch_artist=True,
                                         boxprops=dict(facecolor=colors.get(idh_grp, "gray"),
                                                       alpha=0.7),
                                         medianprops=dict(color="black", linewidth=2))
                    if g not in gene_positions:
                        gene_positions[g] = []
                    gene_positions[g].append(x_pos)
                    x_pos += 1
                x_pos += 0.5

            # x-tick labels
            ax6.set_xticks([np.mean(v) for v in gene_positions.values()])
            ax6.set_xticklabels(list(gene_positions.keys()), fontsize=10)
            ax6.set_ylabel("log2(Expression+1)")
            ax6.set_title("GLASS: CLMP/AFF4 Expression by IDH Status", fontsize=10)

            # Legend
            from matplotlib.patches import Patch
            legend_elems = [Patch(facecolor=c, label=g) for g, c in colors.items()]
            ax6.legend(handles=legend_elems, fontsize=8)
    else:
        ax6.text(0.5, 0.5, "IDH-stratified\nexpression\nnot available",
                 ha="center", va="center", fontsize=11)
        ax6.set_title("IDH-Stratified Expression", fontsize=10)

    # ── Panel 7: Correlation between CLMP and AFF4 ──
    ax7 = fig.add_subplot(gs[2, 0:2])

    if df_expr is not None and "CLMP" in df_expr.columns and "AFF4" in df_expr.columns:
        valid = df_expr[["CLMP", "AFF4"]].dropna()
        clmp_log = np.log2(valid["CLMP"] + 1)
        aff4_log = np.log2(valid["AFF4"] + 1)

        r, pval = stats.pearsonr(clmp_log, aff4_log)

        ax7.scatter(clmp_log, aff4_log, alpha=0.4, s=20, color="#6A5ACD")

        # Fit line
        z = np.polyfit(clmp_log, aff4_log, 1)
        p = np.poly1d(z)
        x_line = np.linspace(clmp_log.min(), clmp_log.max(), 100)
        ax7.plot(x_line, p(x_line), "r--", linewidth=2)

        pval_str = f"p={pval:.4f}" if pval >= 0.0001 else f"p={pval:.2e}"
        ax7.set_title(f"CLMP vs AFF4 Expression\nr={r:.3f}, {pval_str}", fontsize=10)
        ax7.set_xlabel("log2(CLMP+1)")
        ax7.set_ylabel("log2(AFF4+1)")
    else:
        ax7.text(0.5, 0.5, "Correlation\nnot available", ha="center", va="center")
        ax7.set_title("CLMP vs AFF4 Correlation", fontsize=10)

    # ── Panel 8: Summary validation table ──
    ax8 = fig.add_subplot(gs[2, 2:4])
    ax8.axis("off")

    val_summary = []
    for gene_name, info in gene_info.items():
        sr = surv_results.get(gene_name)
        lr_res = longit_results.get(gene_name)
        mr = mut_results.get(gene_name, {})

        # KM p-value
        km_p = f"{sr['result']['logrank_p']:.4f}" if sr else "N/A"
        # Cox HR
        cox_hr = f"{sr['result'].get('cox_hr', 'N/A'):.3f}" if (sr and 'cox_hr' in sr.get('result', {})) else "N/A"
        # Longitudinal p
        long_p = f"{lr_res['result']['mw_pval']:.4f}" if lr_res else "N/A"
        # Hotspot in GLASS
        hot = mr.get("hotspot_muts", 0)

        val_summary.append([
            gene_name,
            info["mirna"],
            f"n={info['tcga_n']}",
            f"n={mr.get('total_samples_mutated', 0)}",
            str(hot),
            km_p,
            cox_hr,
            long_p
        ])

    headers = ["Gene", "miRNA", "TCGA\nhotspot", "GLASS\nmutated", "GLASS\nhotspot",
               "GLASS KM\np-value", "GLASS Cox\nHR", "Longitudinal\np-value"]

    t = ax8.table(
        cellText=val_summary,
        colLabels=headers,
        cellLoc="center",
        loc="center"
    )
    t.auto_set_font_size(False)
    t.set_fontsize(8)
    t.scale(1.2, 2.0)
    ax8.set_title("GLASS Validation Summary", fontsize=11, fontweight='bold', pad=20)

    plt.tight_layout(rect=[0, 0, 1, 0.96])

    # Save
    for ext in ["png", "pdf"]:
        out_path = figures_dir / f"glass_validation_{study_id}.{ext}"
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        log.info(f"  Saved figure: {out_path}")

    plt.close(fig)


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    log.info("=" * 70)
    log.info("GLASS COHORT VALIDATION")
    log.info("=" * 70)

    # Use difg_glass (larger, more recent)
    study_id = GLASS_STUDY
    log.info(f"Primary study: {study_id}")

    results = {
        "study_id": study_id,
        "mutations": {},
        "survival": {},
        "longitudinal": {},
        "expression": {}
    }

    # ── 1. Clinical data ──────────────────────────────────────────────────────
    log.info("\n[1/5] Downloading clinical data...")
    df_clin = download_clinical_data(study_id)

    if df_clin is None:
        log.error("Failed to get clinical data. Exiting.")
        return

    clin_cols = detect_clinical_columns(df_clin)

    # ── 2. Mutations ──────────────────────────────────────────────────────────
    log.info("\n[2/5] Downloading mutation data...")
    df_mut = download_mutations(study_id, TARGET_GENES)
    mut_results = find_hotspot_mutations(df_mut, TARGET_GENES) if df_mut is not None else {}
    results["mutations"] = {
        g: {k: v for k, v in mr.items() if k != "all_mutations"}
        for g, mr in mut_results.items()
    }

    # ── 3. RNA-seq expression ─────────────────────────────────────────────────
    log.info("\n[3/5] Downloading RNA-seq expression...")
    df_expr_raw = download_rnaseq_expression(study_id, TARGET_GENES)
    df_expr = None

    if df_expr_raw is not None:
        df_expr = prepare_expression_matrix(df_expr_raw, df_clin, clin_cols, study_id)
        if df_expr is not None:
            out_f = DATA_DIR / f"{study_id}_expr_clinical_merged.tsv"
            df_expr.to_csv(out_f, sep="\t", index=False)
            log.info(f"  Merged expression+clinical: {df_expr.shape}")

            # Update clin_cols from merged df
            clin_cols = detect_clinical_columns(df_expr)

    # ── 4. Survival analysis ──────────────────────────────────────────────────
    log.info("\n[4/5] Running survival analyses...")
    surv_results = {}

    if df_expr is not None:
        for gene_name in TARGET_GENES.keys():
            log.info(f"  {gene_name} survival...")
            sr = run_survival_analysis_glass(df_expr, gene_name, clin_cols, RESULTS_DIR)
            if sr:
                surv_results[gene_name] = sr
                results["survival"][gene_name] = sr["result"]

    # ── 5. Longitudinal analysis ──────────────────────────────────────────────
    log.info("\n[5/5] Running longitudinal analyses...")
    longit_results = {}

    timepoint_col = clin_cols.get("timepoint")
    if df_expr is not None and timepoint_col:
        for gene_name in TARGET_GENES.keys():
            log.info(f"  {gene_name} longitudinal...")
            lr_res = run_longitudinal_analysis(df_expr, gene_name, timepoint_col, RESULTS_DIR)
            if lr_res:
                longit_results[gene_name] = lr_res
                results["longitudinal"][gene_name] = lr_res["result"]

    # ── 6. Save results ───────────────────────────────────────────────────────
    log.info("\nSaving results...")

    out_json = RESULTS_DIR / "glass_validation_results.json"
    with open(out_json, "w") as f:
        # Remove non-serializable objects
        json_safe = {}
        for k, v in results.items():
            if isinstance(v, dict):
                json_safe[k] = {}
                for k2, v2 in v.items():
                    if isinstance(v2, dict):
                        json_safe[k][k2] = {k3: (float(v3) if isinstance(v3, (np.floating, np.integer)) else v3)
                                             for k3, v3 in v2.items() if not isinstance(v3, pd.DataFrame)}
                    else:
                        json_safe[k][k2] = v2
            else:
                json_safe[k] = v
        json.dump(json_safe, f, indent=2, default=str)

    log.info(f"  JSON results: {out_json}")

    # Save TSV summary
    summary_rows = []
    for gene_name in TARGET_GENES.keys():
        mr = results["mutations"].get(gene_name, {})
        sv = results["survival"].get(gene_name, {})
        lo = results["longitudinal"].get(gene_name, {})
        info = TARGET_GENES[gene_name]

        row = {
            "gene": gene_name,
            "mirna": info["mirna"],
            "tcga_hotspot_n": info["tcga_n"],
            "glass_study": study_id,
            "glass_total_mutations": mr.get("total_muts", 0),
            "glass_samples_mutated": mr.get("total_samples_mutated", 0),
            "glass_hotspot_n": mr.get("hotspot_muts", 0),
            "glass_km_p": sv.get("logrank_p", float("nan")),
            "glass_km_high_os": sv.get("high_median_os", float("nan")),
            "glass_km_low_os": sv.get("low_median_os", float("nan")),
            "glass_cox_hr": sv.get("cox_hr", float("nan")),
            "glass_cox_p": sv.get("cox_p", float("nan")),
            "glass_longitudinal_p": lo.get("mw_pval", float("nan")),
            "glass_primary_expr": lo.get("median_primary", float("nan")),
            "glass_recurrent_expr": lo.get("median_recurrent", float("nan"))
        }
        summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows)
    summary_f = RESULTS_DIR / "glass_validation_summary.tsv"
    summary_df.to_csv(summary_f, sep="\t", index=False)
    log.info(f"  Summary TSV: {summary_f}")

    # ── 7. Visualization ──────────────────────────────────────────────────────
    log.info("\nGenerating figures...")
    plot_glass_validation(
        surv_results, longit_results, mut_results,
        TARGET_GENES, df_expr, clin_cols, FIGURES_DIR, study_id
    )

    # ── Final summary ─────────────────────────────────────────────────────────
    log.info("\n" + "=" * 70)
    log.info("GLASS VALIDATION COMPLETE")
    log.info("=" * 70)

    print("\n" + "=" * 60)
    print("GLASS VALIDATION SUMMARY")
    print("=" * 60)
    print(summary_df.to_string(index=False))
    print("=" * 60)

    return results


if __name__ == "__main__":
    main()
