#!/usr/bin/env python3
"""
Script 10: Validate GLASS data availability on cBioPortal API
=============================================================
Checks both GLASS Consortium studies (difg_glass and difg_glass_2019)
for accessible data types relevant to the 3'UTR mutation / miRNA project.

Usage:
    python3 scripts/10_validate_glass_cbioportal.py

Outputs:
    - Console report (PASS/FAIL per check)
    - logs/glass_cbioportal_validation.log
    - results/glass_cbioportal_validation.json

API notes
---------
- allSampleCount=1 in the metadata response is a known cBioPortal quirk;
  use sequencedSampleCount / mrnaRnaSeqSampleCount for real counts.
- Gene-level data must be retrieved via POST .../fetch endpoints, not GET
  with query params.
"""

import json
import logging
import sys
import time
from datetime import datetime
from pathlib import Path

import requests

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE_DIR = Path(__file__).resolve().parent.parent
LOG_DIR  = BASE_DIR / "logs"
RES_DIR  = BASE_DIR / "results"
LOG_DIR.mkdir(parents=True, exist_ok=True)
RES_DIR.mkdir(parents=True, exist_ok=True)

LOG_FILE = LOG_DIR / "glass_cbioportal_validation.log"
OUT_JSON = RES_DIR / "glass_cbioportal_validation.json"

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    handlers=[
        logging.StreamHandler(sys.stdout),
        logging.FileHandler(LOG_FILE, mode="w"),
    ],
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
BASE_URL = "https://www.cbioportal.org/api"

# The two GLASS studies confirmed on cBioPortal
GLASS_STUDIES = {
    "difg_glass": {
        "label":      "GLASS Consortium (Varn et al. Cell 2022 / Malta et al. Cancer Res. 2023)",
        "pmids":      ["35649412", "38117484"],
        "ref_genome": "hg19",
        "expected_sequenced_samples": 629,
        "expected_rna_samples":       355,
        "expected_profiles": {
            "difg_glass_mutations":                        "MUTATION_EXTENDED",
            "difg_glass_cna":                              "COPY_NUMBER_ALTERATION",
            "difg_glass_rna_seq_mrna":                     "MRNA_EXPRESSION",
            "difg_glass_mrna_seq_tpm_all_sample_Zscores":  "MRNA_EXPRESSION",
        },
        # Sample list IDs used for POST fetch spot-checks
        "sequenced_list_id": "difg_glass_sequenced",
        "rna_list_id":       "difg_glass_rna_seq_mrna",
        "mutation_profile":  "difg_glass_mutations",
        "mrna_profile":      "difg_glass_rna_seq_mrna",
    },
    "difg_glass_2019": {
        "label":      "GLASS Consortium Nature 2019 (Barthel & Johnson et al.)",
        "pmids":      ["31748746"],
        "ref_genome": "hg19",
        "expected_sequenced_samples": 444,
        "expected_rna_samples":       79,
        "expected_profiles": {
            "difg_glass_2019_mutations":                               "MUTATION_EXTENDED",
            "difg_glass_2019_rna_seq_mrna":                           "MRNA_EXPRESSION",
            "difg_glass_2019_rna_seq_mrna_median_all_sample_Zscores": "MRNA_EXPRESSION",
            "difg_glass_2019_armlevel_cna":                           "GENERIC_ASSAY",
        },
        "sequenced_list_id": "difg_glass_2019_sequenced",
        "rna_list_id":       "difg_glass_2019_rna_seq_mrna",
        "mutation_profile":  "difg_glass_2019_mutations",
        "mrna_profile":      "difg_glass_2019_rna_seq_mrna",
    },
}

# Probe gene for spot-checks (commonly mutated / expressed in glioma)
PROBE_GENE_SYMBOL = "EGFR"
PROBE_ENTREZ_ID   = 1956


# ---------------------------------------------------------------------------
# HTTP helpers
# ---------------------------------------------------------------------------
def api_get(endpoint: str, params: dict | None = None, timeout: int = 60) -> requests.Response:
    url = f"{BASE_URL}/{endpoint.lstrip('/')}"
    return requests.get(url, params=params, timeout=timeout)


def api_post(endpoint: str, payload: dict, params: dict | None = None, timeout: int = 60) -> requests.Response:
    url = f"{BASE_URL}/{endpoint.lstrip('/')}"
    return requests.post(url, json=payload, params=params, timeout=timeout)


def check(label: str, passed: bool, detail: str = "") -> dict:
    status = "PASS" if passed else "FAIL"
    msg = f"[{status}] {label}"
    if detail:
        msg += f"  |  {detail}"
    (log.info if passed else log.warning)(msg)
    return {"label": label, "status": status, "detail": detail}


# ---------------------------------------------------------------------------
# Validation functions
# ---------------------------------------------------------------------------

def validate_study_reachable(study_id: str, meta: dict) -> list[dict]:
    """Check study metadata endpoint and key field values."""
    results = []
    r = api_get(f"studies/{study_id}")
    ok = r.status_code == 200
    results.append(check(f"{study_id}: study endpoint reachable", ok, f"HTTP {r.status_code}"))
    if not ok:
        return results

    data = r.json()

    results.append(check(f"{study_id}: publicStudy=True",
                         data.get("publicStudy") is True, str(data.get("publicStudy"))))
    results.append(check(f"{study_id}: readPermission=True",
                         data.get("readPermission") is True, str(data.get("readPermission"))))
    results.append(check(f"{study_id}: referenceGenome=hg19",
                         data.get("referenceGenome") == "hg19", str(data.get("referenceGenome"))))

    seq_count = data.get("sequencedSampleCount", 0)
    results.append(check(
        f"{study_id}: sequencedSampleCount >= {meta['expected_sequenced_samples']}",
        seq_count >= meta["expected_sequenced_samples"], f"found {seq_count}",
    ))

    rna_count = data.get("mrnaRnaSeqSampleCount", 0)
    results.append(check(
        f"{study_id}: mrnaRnaSeqSampleCount >= {meta['expected_rna_samples']}",
        rna_count >= meta["expected_rna_samples"], f"found {rna_count}",
    ))

    pmid_field = data.get("pmid", "")
    for pmid in meta["pmids"]:
        results.append(check(
            f"{study_id}: PMID {pmid} in metadata",
            pmid in pmid_field, f"pmid field='{pmid_field}'",
        ))

    return results


def validate_molecular_profiles(study_id: str, meta: dict) -> list[dict]:
    """Verify all expected molecular profiles are present with the correct alteration type."""
    results = []
    r = api_get(f"studies/{study_id}/molecular-profiles")
    ok = r.status_code == 200
    results.append(check(f"{study_id}: /molecular-profiles reachable", ok, f"HTTP {r.status_code}"))
    if not ok:
        return results

    profiles_found = {p["molecularProfileId"]: p["molecularAlterationType"] for p in r.json()}
    log.info("  Profiles: %s", list(profiles_found.keys()))

    for profile_id, expected_type in meta["expected_profiles"].items():
        present    = profile_id in profiles_found
        type_match = profiles_found.get(profile_id) == expected_type if present else False
        results.append(check(
            f"{study_id}: profile '{profile_id}' present, type={expected_type}",
            present and type_match,
            f"found={'yes' if present else 'no'}  type={profiles_found.get(profile_id, 'N/A')}",
        ))

    results.append(check(
        f"{study_id}: at least one MUTATION_EXTENDED profile exists",
        any(v == "MUTATION_EXTENDED" for v in profiles_found.values()),
    ))
    return results


def validate_sample_list(study_id: str) -> list[dict]:
    """Check that standard sample lists exist and contain the expected number of samples."""
    results = []
    r = api_get(f"studies/{study_id}/sample-lists")
    ok = r.status_code == 200
    results.append(check(f"{study_id}: /sample-lists reachable", ok, f"HTTP {r.status_code}"))
    if not ok:
        return results

    list_ids = [sl["sampleListId"] for sl in r.json()]
    log.info("  Sample lists: %s", list_ids)

    for suffix in ["all", "sequenced"]:
        expected_id = f"{study_id}_{suffix}"
        results.append(check(f"{study_id}: sample list '{expected_id}' exists",
                             expected_id in list_ids))

    all_list_id = f"{study_id}_all"
    if all_list_id in list_ids:
        r2 = api_get(f"sample-lists/{all_list_id}/sample-ids")
        if r2.status_code == 200:
            n = len(r2.json())
            results.append(check(f"{study_id}: '{all_list_id}' has >0 sample IDs", n > 0, f"n={n}"))

    return results


def validate_mutation_spot_check(study_id: str, meta: dict) -> list[dict]:
    """
    Use the POST .../mutations/fetch endpoint to retrieve EGFR mutations.
    This is the correct cBioPortal API pattern for gene-level queries.
    """
    results = []
    profile   = meta["mutation_profile"]
    list_id   = meta["sequenced_list_id"]

    payload = {"entrezGeneIds": [PROBE_ENTREZ_ID], "sampleListId": list_id}
    r = api_post(
        f"molecular-profiles/{profile}/mutations/fetch",
        payload=payload,
        params={"pageSize": 5},
    )
    ok = r.status_code == 200
    results.append(check(
        f"{study_id}: POST mutations/fetch for {PROBE_GENE_SYMBOL} (Entrez {PROBE_ENTREZ_ID})",
        ok, f"HTTP {r.status_code}",
    ))
    if ok:
        muts = r.json()
        results.append(check(
            f"{study_id}: {PROBE_GENE_SYMBOL} mutations returned (>=1 record)",
            len(muts) >= 1, f"records={len(muts)}",
        ))
        if muts:
            m = muts[0]
            log.info(
                "  Example mutation: sample=%s  proteinChange=%s  mutationType=%s  chr=%s  pos=%s",
                m.get("sampleId"), m.get("proteinChange"), m.get("mutationType"),
                m.get("chr"), m.get("startPosition"),
            )
    return results


def validate_mrna_spot_check(study_id: str, meta: dict) -> list[dict]:
    """
    Use the POST .../molecular-data/fetch endpoint to retrieve EGFR expression.
    """
    results = []
    profile = meta["mrna_profile"]
    list_id = meta["rna_list_id"]

    payload = {"entrezGeneIds": [PROBE_ENTREZ_ID], "sampleListId": list_id}
    r = api_post(
        f"molecular-profiles/{profile}/molecular-data/fetch",
        payload=payload,
        params={"pageSize": 5},
    )
    ok = r.status_code == 200
    results.append(check(
        f"{study_id}: POST molecular-data/fetch mRNA for {PROBE_GENE_SYMBOL}",
        ok, f"HTTP {r.status_code}",
    ))
    if ok:
        rows = r.json()
        results.append(check(
            f"{study_id}: mRNA expression returned (>=1 row)",
            len(rows) >= 1, f"rows={len(rows)}",
        ))
        if rows:
            log.info("  Example expression: sample=%s  value=%s",
                     rows[0].get("sampleId"), rows[0].get("value"))
    return results


def validate_clinical_data(study_id: str) -> list[dict]:
    """Verify patient, sample, and clinical-attribute data are accessible."""
    results = []
    for entity in ("patients", "samples"):
        r = api_get(f"studies/{study_id}/{entity}", params={"pageSize": 5})
        n = len(r.json()) if r.status_code == 200 else 0
        results.append(check(
            f"{study_id}: clinical {entity} accessible (>=1 record)",
            r.status_code == 200 and n > 0,
            f"HTTP {r.status_code}  records={n}",
        ))

    r = api_get(f"studies/{study_id}/clinical-data",
                params={"pageSize": 5, "clinicalDataType": "SAMPLE"})
    results.append(check(f"{study_id}: /clinical-data reachable",
                         r.status_code == 200, f"HTTP {r.status_code}"))
    return results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    log.info("=" * 70)
    log.info("cBioPortal GLASS Data Validation")
    log.info("Run date : %s", datetime.now().isoformat(timespec="seconds"))
    log.info("API base : %s", BASE_URL)
    log.info("=" * 70)

    # Connectivity check
    r = api_get("studies?pageSize=1")
    if r.status_code != 200:
        log.error("Cannot reach cBioPortal API (HTTP %s). Aborting.", r.status_code)
        return 1
    log.info("API connectivity: OK\n")

    all_results: dict = {}
    total_pass = total_fail = 0

    for study_id, meta in GLASS_STUDIES.items():
        log.info("━" * 60)
        log.info("Study : %s", study_id)
        log.info("Label : %s", meta["label"])
        log.info("━" * 60)

        study_checks: list[dict] = []
        study_checks += validate_study_reachable(study_id, meta)
        study_checks += validate_molecular_profiles(study_id, meta)
        study_checks += validate_sample_list(study_id)
        study_checks += validate_mutation_spot_check(study_id, meta)
        study_checks += validate_mrna_spot_check(study_id, meta)
        study_checks += validate_clinical_data(study_id)

        passes = sum(1 for c in study_checks if c["status"] == "PASS")
        fails  = sum(1 for c in study_checks if c["status"] == "FAIL")
        total_pass += passes
        total_fail += fails

        log.info("")
        log.info("  Study summary: %d PASS  /  %d FAIL  /  %d total", passes, fails, len(study_checks))
        log.info("")

        all_results[study_id] = {
            "label":   meta["label"],
            "checks":  study_checks,
            "summary": {"pass": passes, "fail": fails, "total": len(study_checks)},
        }
        time.sleep(0.5)

    # Overall summary
    log.info("=" * 70)
    log.info("OVERALL: %d PASS  /  %d FAIL  /  %d total checks",
             total_pass, total_fail, total_pass + total_fail)
    log.info("=" * 70)
    log.info("")
    log.info("NOTE: allSampleCount=1 in cBioPortal API metadata is a known quirk.")
    log.info("      Use sequencedSampleCount / mrnaRnaSeqSampleCount for real counts:")
    log.info("      difg_glass      : sequencedSampleCount=629  mrnaRnaSeqSampleCount=355")
    log.info("      difg_glass_2019 : sequencedSampleCount=444  mrnaRnaSeqSampleCount=79")
    log.info("")
    log.info("NOTE: Gene-level data requires POST .../fetch endpoints (not GET with")
    log.info("      entrezGeneId query param). See validate_mutation_spot_check() and")
    log.info("      validate_mrna_spot_check() for the correct request pattern.")

    # Save JSON report
    report = {
        "run_date":     datetime.now().isoformat(timespec="seconds"),
        "api_base_url": BASE_URL,
        "total_pass":   total_pass,
        "total_fail":   total_fail,
        "studies":      all_results,
        "notes": [
            "allSampleCount=1 in /studies metadata is a cBioPortal API quirk; "
            "real counts are in sequencedSampleCount and mrnaRnaSeqSampleCount.",
            "Both studies use reference genome hg19.",
            "difg_glass: 329 patients, 629 WGS/WES sequenced samples (paired primary/recurrent), "
            "355 RNA-seq samples. Imported 2026-01-16.",
            "difg_glass_2019: 222 patients, 444 WGS/WES sequenced samples, "
            "79 RNA-seq samples. Imported 2026-01-07.",
            "Gene-level mutation and expression queries must use POST .../fetch endpoints.",
        ],
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(report, fh, indent=2)
    log.info("JSON report : %s", OUT_JSON)
    log.info("Log file    : %s", LOG_FILE)

    return 0 if total_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
