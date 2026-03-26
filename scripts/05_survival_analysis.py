#!/usr/bin/env python3
"""
Phase 4: 생존 분석 — miR-424/503 Binding Site 변이와 환자 생존 관련성
====================================================================
Phase 2/3에서 발견된 재발 변이 (RASGEF1B, PTCH2, PRKCD 등) 보유 환자와
wild-type 환자 간의 전체 생존(OS)을 비교한다.

입력:
  data/processed/glioma_binding_site_mutations.tsv
  results/derepression_score_all_genes.tsv
  data/clinical/tcga_glioma_clinical.tsv    (다운로드 또는 자동 생성)
  data/clinical/tcga_glioma_idh_status.tsv  (다운로드 또는 자동 생성)

출력:
  results/survival/survival_analysis_results.tsv
  results/survival/survival_summary.tsv
  results/figures/survival/KM_*.png / .pdf
  results/figures/survival/forest_plot_cox_summary.png
  logs/phase4_survival.log

사용법:
  python scripts/05_survival_analysis.py
  python scripts/05_survival_analysis.py --force-download
  python scripts/05_survival_analysis.py --no-plots
"""

import sys
import os
import json
import logging
import argparse
import warnings
import subprocess
import time
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
import requests
from scipy import stats
from scipy.optimize import minimize

warnings.filterwarnings('ignore')

# ──────────────────────────────────────────────
# 경로 설정
# ──────────────────────────────────────────────
BASE        = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers")
CLINICAL_DIR = BASE / "data/clinical"
BINDING_MUTS = BASE / "data/processed/glioma_binding_site_mutations.tsv"
DS_RESULTS   = BASE / "results/derepression_score_all_genes.tsv"
RESULTS_DIR  = BASE / "results/survival"
FIG_DIR      = BASE / "results/figures/survival"
LOGS_DIR     = BASE / "logs"

CLINICAL_TSV   = CLINICAL_DIR / "tcga_glioma_clinical.tsv"
IDH_TSV        = CLINICAL_DIR / "tcga_glioma_idh_status.tsv"

CONDA_PIP = "/home/jaeil/miniforge3/envs/mirna_3utr/bin/pip"

# ──────────────────────────────────────────────
# 로깅 설정
# ──────────────────────────────────────────────
LOGS_DIR.mkdir(parents=True, exist_ok=True)
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / "phase4_survival.log"),
        logging.StreamHandler(),
    ]
)
log = logging.getLogger(__name__)

# ──────────────────────────────────────────────
# 분석 대상 유전자 설정
# ──────────────────────────────────────────────
ANALYSIS_GENES = {
    'RASGEF1B': {
        'cohorts': ['TCGA-LGG', 'TCGA-GBM', 'combined'],
        'idh_adjust': True,
        'note': 'LGG enriched p=0.001; rs746718881; recurrent 47 patients (GBM=11, LGG=36)',
    },
    'PTCH2': {
        'cohorts': ['TCGA-LGG'],
        'idh_adjust': True,
        'note': 'LGG enriched p=0.004; rs1291327933; 9 LGG patients',
    },
    'PRKCD': {
        'cohorts': ['TCGA-GBM'],
        'idh_adjust': False,
        'note': 'GBM trend p=0.102; novel insertions; 3 GBM patients (underpowered)',
    },
    'MTREX': {
        'cohorts': ['TCGA-GBM'],
        'idh_adjust': False,
        'note': '3 patients; Tier1 8mer; exploratory',
    },
    'USP25': {
        'cohorts': ['TCGA-GBM', 'TCGA-LGG'],
        'idh_adjust': False,
        'note': '2 patients; Tier1 8mer',
    },
    'any_binding_site_mut': {
        'cohorts': ['TCGA-LGG', 'TCGA-GBM', 'combined'],
        'idh_adjust': True,
        'note': 'Composite: any miR-424/503 binding site mutation',
    },
}

MIN_EVENTS_FOR_COX = 3   # 각 군 최소 이벤트 수 (Cox PH 실행 조건)
GDC_CASES_URL    = "https://api.gdc.cancer.gov/cases"
GDC_SSM_OCC_URL  = "https://api.gdc.cancer.gov/ssm_occurrences"


# ══════════════════════════════════════════════
# 1. 패키지 자동 설치
# ══════════════════════════════════════════════
def check_and_install_packages():
    """matplotlib, lifelines, seaborn 없으면 자동 설치."""
    pkgs_needed = []
    for pkg in ['matplotlib', 'lifelines', 'seaborn']:
        try:
            __import__(pkg)
        except ImportError:
            pkgs_needed.append(pkg)

    if pkgs_needed:
        log.info(f"필요 패키지 설치 중: {pkgs_needed}")
        try:
            subprocess.run(
                [CONDA_PIP, 'install', '--quiet'] + pkgs_needed,
                check=True, capture_output=True
            )
            log.info("패키지 설치 완료")
        except subprocess.CalledProcessError as e:
            log.warning(f"패키지 설치 실패: {e}. 기본 scipy 구현 사용")

    avail = {}
    for pkg in ['matplotlib', 'lifelines', 'seaborn']:
        try:
            __import__(pkg)
            avail[pkg] = True
        except ImportError:
            avail[pkg] = False
            log.warning(f"  {pkg}: 사용 불가 (scipy fallback 사용)")
    return avail


# ══════════════════════════════════════════════
# 2. 임상 데이터 다운로드 (GDC API)
# ══════════════════════════════════════════════
def _gdc_post(url, payload, max_retries=3):
    """GDC API POST 요청 (재시도 포함)."""
    for attempt in range(max_retries):
        try:
            resp = requests.post(url, json=payload, timeout=60)
            resp.raise_for_status()
            return resp.json()
        except Exception as e:
            log.warning(f"  GDC API 오류 (시도 {attempt+1}/{max_retries}): {e}")
            if attempt < max_retries - 1:
                time.sleep(5)
    raise RuntimeError(f"GDC API 요청 실패: {url}")


def _parse_os(hit):
    """GDC cases hit에서 OS 정보 파싱."""
    demo = hit.get('demographic') or {}
    diags = hit.get('diagnoses') or []

    # diagnoses 배열 → days_to_last_follow_up 최대값 사용
    dtlfu_vals = [
        d['days_to_last_follow_up']
        for d in diags
        if d.get('days_to_last_follow_up') is not None
    ]
    age_vals = [
        d['age_at_diagnosis']
        for d in diags
        if d.get('age_at_diagnosis') is not None
    ]

    dtlfu = max(dtlfu_vals) if dtlfu_vals else None
    age_days = min(age_vals) if age_vals else None   # 첫 진단

    vs  = (demo.get('vital_status') or 'Not Reported').strip()
    dtd = demo.get('days_to_death')

    # OS 엔드포인트 구성
    if vs == 'Dead' and dtd is not None:
        os_days, os_event = float(dtd), 1
    elif vs == 'Alive' and dtlfu is not None:
        os_days, os_event = float(dtlfu), 0
    elif vs == 'Dead' and dtlfu is not None:
        os_days, os_event = float(dtlfu), 1   # fallback
    else:
        os_days, os_event = None, None          # 제외

    return {
        'case_id':    hit.get('case_id'),
        'submitter_id': hit.get('submitter_id'),
        'project_id': (hit.get('project') or {}).get('project_id'),
        'vital_status': vs,
        'days_to_death': dtd,
        'days_to_last_follow_up': dtlfu,
        'age_at_diagnosis_days': age_days,
        'age_at_diagnosis_years': round(age_days / 365.25, 2) if age_days else None,
        'gender': (demo.get('gender') or '').lower(),
        'os_days': os_days,
        'os_event': os_event,
    }


def download_clinical_data(output_path, force=False):
    """GDC API로 TCGA GBM/LGG 임상 데이터 다운로드."""
    if output_path.exists() and not force:
        log.info(f"  임상 데이터 이미 존재: {output_path.name} — 로드만 수행")
        return pd.read_csv(output_path, sep='\t')

    log.info("GDC API에서 TCGA GBM/LGG 임상 데이터 다운로드 중...")
    payload = {
        "filters": {
            "op": "in",
            "content": {
                "field": "project.project_id",
                "value": ["TCGA-GBM", "TCGA-LGG"]
            }
        },
        "fields": ",".join([
            "case_id", "submitter_id", "project.project_id",
            "demographic.vital_status", "demographic.days_to_death",
            "demographic.gender",
            "diagnoses.days_to_last_follow_up",
            "diagnoses.age_at_diagnosis",
        ]),
        "size": 1300,
        "from": 0,
    }

    data = _gdc_post(GDC_CASES_URL, payload)
    hits = data.get('data', {}).get('hits', [])
    log.info(f"  취득: {len(hits)}건 (GBM+LGG)")

    rows = [_parse_os(h) for h in hits]
    df = pd.DataFrame(rows)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, sep='\t', index=False)
    log.info(f"  임상 데이터 저장: {output_path}")

    # 기본 통계
    for proj in ['TCGA-GBM', 'TCGA-LGG']:
        sub = df[df['project_id'] == proj]
        n_dead = (sub['os_event'] == 1).sum()
        log.info(f"  {proj}: {len(sub)}명 (사망 {n_dead}명, 생존 {len(sub)-n_dead}명)")

    return df


def download_idh_status(output_path, force=False):
    """GDC API로 IDH1/IDH2 변이 상태 다운로드."""
    if output_path.exists() and not force:
        log.info(f"  IDH 상태 이미 존재: {output_path.name}")
        return pd.read_csv(output_path, sep='\t')

    log.info("GDC API에서 IDH1/IDH2 변이 상태 다운로드 중...")
    payload = {
        "filters": {
            "op": "and",
            "content": [
                {
                    "op": "in",
                    "content": {
                        "field": "case.project.project_id",
                        "value": ["TCGA-GBM", "TCGA-LGG"]
                    }
                },
                {
                    "op": "in",
                    "content": {
                        "field": "ssm.consequence.transcript.gene.symbol",
                        "value": ["IDH1", "IDH2"]
                    }
                }
            ]
        },
        "fields": ",".join([
            "case.submitter_id",
            "case.project.project_id",
            "ssm.consequence.transcript.gene.symbol",
            "ssm.consequence.transcript.aa_change",
        ]),
        "size": 600,
        "from": 0,
    }

    data = _gdc_post(GDC_SSM_OCC_URL, payload)
    hits = data.get('data', {}).get('hits', [])
    log.info(f"  IDH 변이 건수: {len(hits)}")

    rows = []
    for h in hits:
        case_info = h.get('case') or {}
        ssm = h.get('ssm') or {}
        gene, aa = '', ''
        for csq in ssm.get('consequence', []):
            t = csq.get('transcript') or {}
            g = (t.get('gene') or {}).get('symbol', '')
            a = t.get('aa_change', '')
            if g in ('IDH1', 'IDH2'):
                gene, aa = g, a
                break
        rows.append({
            'submitter_id': case_info.get('submitter_id'),
            'project_id': (case_info.get('project') or {}).get('project_id'),
            'idh_gene': gene,
            'idh_aa_change': aa,
            'idh_mutant': True,
        })

    df = pd.DataFrame(rows).drop_duplicates(subset=['submitter_id'])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, sep='\t', index=False)
    log.info(f"  IDH 상태 저장: {output_path} ({len(df)}명)")

    for proj in ['TCGA-GBM', 'TCGA-LGG']:
        sub = df[df['project_id'] == proj]
        log.info(f"  IDH 변이: {proj} {len(sub)}명")

    return df


# ══════════════════════════════════════════════
# 3. 데이터 로드 및 환자 변이 매트릭스 생성
# ══════════════════════════════════════════════
def build_patient_mutation_matrix(df_bs):
    """
    Binding site 변이 DataFrame → 환자 × 유전자 이진 매트릭스.
    Returns: df_patients (patient_id, project_id, case_id, gene_cols, any_binding_site_mut)
    """
    df = df_bs.copy()
    df['patient_id'] = df['Tumor_Sample_Barcode'].str[:12]

    # case_id: non-null 우선
    # WGS 8개 row는 case_id null → patient_id로 fallback 매칭
    patient_case = (
        df[df['case_id'].notna()]
        .groupby('patient_id')['case_id']
        .first()
        .reset_index()
    )

    # 환자별 프로젝트 (하나의 환자는 하나의 프로젝트)
    patient_proj = (
        df.groupby('patient_id')['project_id']
        .first()
        .reset_index()
    )

    # 환자별 변이 유전자 집합
    patient_genes = (
        df.groupby('patient_id')['Hugo_Symbol']
        .apply(lambda x: set(x.dropna().unique()))
        .reset_index()
        .rename(columns={'Hugo_Symbol': 'mutated_genes'})
    )

    # 합치기
    df_pat = (patient_proj
              .merge(patient_case, on='patient_id', how='left')
              .merge(patient_genes, on='patient_id', how='left'))

    # 유전자별 이진 컬럼
    all_genes = sorted(df['Hugo_Symbol'].dropna().unique())
    for gene in all_genes:
        df_pat[gene] = df_pat['mutated_genes'].apply(
            lambda gs: 1 if (isinstance(gs, set) and gene in gs) else 0
        )
    df_pat['any_binding_site_mut'] = 1   # 이 테이블에 있으면 항상 1

    df_pat = df_pat.drop(columns=['mutated_genes'])
    log.info(f"  환자 변이 매트릭스: {len(df_pat)}명 × {len(all_genes)}유전자")
    return df_pat, all_genes


def merge_clinical_mutation(df_clinical, df_patient_mut, df_idh):
    """
    임상 (1133명) + 변이 매트릭스 (95명) + IDH 상태 3-way merge.
    WT 환자는 유전자 컬럼 = 0으로 채워짐.
    """
    df = df_clinical.copy()

    # 변이 컬럼 (gene cols + any_binding_site_mut) — case_id 제외 (merge key로 별도 사용)
    mut_cols = [c for c in df_patient_mut.columns
                if c not in ('patient_id', 'project_id', 'case_id')]

    # 1차 merge: case_id 기반
    df_pat_case = df_patient_mut[df_patient_mut['case_id'].notna()].copy()
    df = df.merge(
        df_pat_case[['case_id'] + mut_cols],
        on='case_id',
        how='left'
    )

    # 2차 merge: submitter_id 기반 (WGS case_id null 8명)
    df_pat_sub = df_patient_mut[df_patient_mut['case_id'].isna()].copy()
    if len(df_pat_sub) > 0:
        df_pat_sub = df_pat_sub.rename(columns={'patient_id': 'submitter_id_mut'})
        submitter_map = df_pat_sub.set_index('submitter_id_mut')
        for col in mut_cols:
            if col in submitter_map.columns:
                unmatched = df[col].isna()
                df.loc[unmatched, col] = df.loc[unmatched, 'submitter_id'].map(
                    submitter_map[col]
                )

    # WT 채우기 (NaN → 0)
    for col in mut_cols:
        if col in df.columns:
            df[col] = df[col].fillna(0).astype(int)

    # IDH 상태 merge
    df_idh_simple = df_idh[['submitter_id', 'idh_mutant', 'idh_gene']].copy()
    df = df.merge(df_idh_simple, on='submitter_id', how='left')
    df['idh_mutant'] = df['idh_mutant'].fillna(False).astype(bool)

    n_matched = (df['any_binding_site_mut'] == 1).sum()
    log.info(f"  임상 + 변이 merge 완료: 전체 {len(df)}명, 변이 보유 {n_matched}명")
    return df


# ══════════════════════════════════════════════
# 4. 생존 통계 유틸리티
# ══════════════════════════════════════════════
def kaplan_meier_estimator(times, events):
    """
    수동 Kaplan-Meier 추정 (lifelines 없이도 작동).
    Returns: (km_times, km_survival, km_lower, km_upper, km_nar)
    """
    times  = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=int)

    valid = np.isfinite(times) & np.isfinite(events) & (times > 0)
    times, events = times[valid], events[valid]
    n = len(times)
    if n == 0:
        return np.array([0.0]), np.array([1.0]), np.array([1.0]), np.array([1.0]), np.array([0])

    order  = np.argsort(times)
    t_s, e_s = times[order], events[order]

    unique_event_times = np.sort(np.unique(t_s[e_s == 1]))
    km_t, km_S, km_lo, km_hi, km_nar = [0.0], [1.0], [1.0], [1.0], [n]

    S = 1.0
    gw_sum = 0.0
    for t in unique_event_times:
        n_at_risk = int(np.sum(t_s >= t))
        n_events  = int(np.sum((t_s == t) & (e_s == 1)))
        if n_at_risk == 0 or n_events == 0:
            continue
        S_new = S * (1.0 - n_events / n_at_risk)
        denom = n_at_risk * (n_at_risk - n_events)
        if denom > 0:
            gw_sum += n_events / denom
        se_S = (S_new * np.sqrt(gw_sum)) if S_new > 0 else 0.0
        km_t.append(t)
        km_S.append(S_new)
        km_lo.append(max(0.0, S_new - 1.96 * se_S))
        km_hi.append(min(1.0, S_new + 1.96 * se_S))
        km_nar.append(n_at_risk)
        S = S_new

    return (np.array(km_t), np.array(km_S),
            np.array(km_lo), np.array(km_hi),
            np.array(km_nar))


def compute_median_os(times, events):
    """KM 곡선에서 중앙 OS 계산 (도달 안 되면 np.inf)."""
    _, km_S, _, _, _ = kaplan_meier_estimator(times, events)
    km_t, *_ = kaplan_meier_estimator(times, events)
    km_t, km_S = kaplan_meier_estimator(times, events)[:2]
    below = km_S <= 0.5
    if not np.any(below):
        return np.inf
    return float(km_t[below][0])


def _cox_neg_log_partial_likelihood(beta, times, events, X):
    """Breslow tie-breaking Cox partial likelihood (최소화 대상)."""
    order = np.argsort(times)
    t_s, e_s, X_s = times[order], events[order], X[order]
    lpl = 0.0
    for i in range(len(t_s)):
        if e_s[i] == 0:
            continue
        risk_mask = t_s >= t_s[i]
        eta_i     = X_s[i] @ beta
        eta_risk  = X_s[risk_mask] @ beta
        eta_max   = np.max(eta_risk)
        lpl += eta_i - eta_max - np.log(np.sum(np.exp(eta_risk - eta_max)))
    return -lpl


def fit_cox_ph(times, events, X, covariate_names=None):
    """
    Cox PH 모델 적합 (scipy.optimize.minimize BFGS).
    Returns dict: hr, ci_lower, ci_upper, pvalue, converged, n, n_events
    """
    from scipy.stats import norm as _norm

    times  = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=int)
    X      = np.asarray(X, dtype=float)

    valid = (np.isfinite(times) & np.isfinite(events) &
             np.all(np.isfinite(X), axis=1) & (times > 0))
    times, events, X = times[valid], events[valid], X[valid]
    n, p = X.shape

    result = minimize(
        _cox_neg_log_partial_likelihood,
        x0=np.zeros(p),
        args=(times, events, X),
        method='BFGS',
        options={'gtol': 1e-6, 'maxiter': 2000},
    )
    beta = result.x

    # 분산-공분산: Hessian 역행렬
    if hasattr(result, 'hess_inv') and result.hess_inv is not None:
        hess_inv = np.array(result.hess_inv)
        se = np.sqrt(np.maximum(np.diag(hess_inv), 0))
    else:
        se = np.full(p, np.nan)

    z      = beta / (se + 1e-12)
    pvalue = 2 * (1 - _norm.cdf(np.abs(z)))
    hr     = np.exp(beta)
    ci_lo  = np.exp(beta - 1.96 * se)
    ci_hi  = np.exp(beta + 1.96 * se)

    return {
        'beta':    beta,
        'se':      se,
        'hr':      hr,
        'ci_lower': ci_lo,
        'ci_upper': ci_hi,
        'pvalue':   pvalue,
        'covariate_names': covariate_names or [f'X{i}' for i in range(p)],
        'converged': result.success,
        'n':        n,
        'n_events': int(events.sum()),
    }


# ══════════════════════════════════════════════
# 5. 분석 오케스트레이션
# ══════════════════════════════════════════════
def run_gene_survival_analysis(df_full, gene, cohort, idh_adjust=False,
                               use_lifelines=False):
    """
    gene × cohort 한 조합의 생존 분석.
    Returns: result dict (KM data 포함)
    """
    # 코호트 서브셋
    if cohort == 'combined':
        df_sub = df_full[df_full['project_id'].isin(['TCGA-GBM', 'TCGA-LGG'])].copy()
    else:
        df_sub = df_full[df_full['project_id'] == cohort].copy()

    # 유효한 OS 데이터만
    df_valid = df_sub[
        df_sub['os_days'].notna() &
        df_sub['os_event'].notna() &
        (df_sub['os_days'] > 0)
    ].copy()

    result = {
        'gene': gene,
        'cohort': cohort,
        'n_total': len(df_valid),
        'n_mutated': 0, 'n_wildtype': 0,
        'n_mut_events': 0, 'n_wt_events': 0,
        'median_os_mut_days': np.nan, 'median_os_wt_days': np.nan,
        'logrank_pvalue': np.nan, 'logrank_statistic': np.nan,
        'cox_hr_unadj': np.nan, 'cox_hr_unadj_ci_low': np.nan,
        'cox_hr_unadj_ci_high': np.nan, 'cox_pval_unadj': np.nan,
        'cox_hr_adj': np.nan, 'cox_hr_adj_ci_low': np.nan,
        'cox_hr_adj_ci_high': np.nan, 'cox_pval_adj': np.nan,
        'cox_covariates': '', 'sufficient_power': False,
        'note': '',
    }

    if gene not in df_valid.columns:
        result['note'] = f'Gene column not found: {gene}'
        return result

    mut_mask = df_valid[gene] == 1
    df_mut = df_valid[mut_mask]
    df_wt  = df_valid[~mut_mask]

    result['n_mutated']     = len(df_mut)
    result['n_wildtype']    = len(df_wt)
    result['n_mut_events']  = int(df_mut['os_event'].sum())
    result['n_wt_events']   = int(df_wt['os_event'].sum())

    if len(df_mut) < 1 or result['n_mut_events'] < 1:
        result['note'] = f"Insufficient mutated (n={len(df_mut)}, events={result['n_mut_events']})"
        return result

    result['sufficient_power'] = (len(df_mut) >= 5 and result['n_mut_events'] >= 3)
    result['median_os_mut_days'] = compute_median_os(
        df_mut['os_days'].values, df_mut['os_event'].values)
    result['median_os_wt_days']  = compute_median_os(
        df_wt['os_days'].values,  df_wt['os_event'].values)

    # ── Log-rank test ──────────────────────────────
    t_mut = df_mut['os_days'].values.astype(float)
    e_mut = df_mut['os_event'].values.astype(int)
    t_wt  = df_wt['os_days'].values.astype(float)
    e_wt  = df_wt['os_event'].values.astype(int)

    try:
        from scipy.stats import logrank, CensoredData
        x_cd = CensoredData(
            uncensored=t_mut[e_mut == 1],
            right=t_mut[e_mut == 0]
        )
        y_cd = CensoredData(
            uncensored=t_wt[e_wt == 1],
            right=t_wt[e_wt == 0]
        )
        lr = logrank(x=x_cd, y=y_cd)
        result['logrank_pvalue']   = float(lr.pvalue)
        result['logrank_statistic']= float(lr.statistic)
    except Exception as ex:
        log.warning(f"  Log-rank 오류 ({gene},{cohort}): {ex}")

    # ── Cox PH: 비보정 ─────────────────────────────
    if (result['n_mut_events'] >= MIN_EVENTS_FOR_COX and
            result['n_wt_events'] >= MIN_EVENTS_FOR_COX):
        try:
            X_u = df_valid[gene].values.reshape(-1, 1).astype(float)
            cox_u = fit_cox_ph(
                df_valid['os_days'].values,
                df_valid['os_event'].values,
                X_u, [gene]
            )
            result['cox_hr_unadj']       = float(cox_u['hr'][0])
            result['cox_hr_unadj_ci_low']  = float(cox_u['ci_lower'][0])
            result['cox_hr_unadj_ci_high'] = float(cox_u['ci_upper'][0])
            result['cox_pval_unadj']     = float(cox_u['pvalue'][0])
        except Exception as ex:
            log.warning(f"  Cox 비보정 오류 ({gene},{cohort}): {ex}")

    # ── Cox PH: 보정 ──────────────────────────────
    df_cox = df_valid.copy()
    cov_cols  = [gene]
    cov_names = [gene]

    # 나이 표준화
    if 'age_at_diagnosis_years' in df_cox.columns:
        age = df_cox['age_at_diagnosis_years'].values.astype(float)
        age_valid_mask = np.isfinite(age)
        if age_valid_mask.mean() > 0.5:
            mu, sd = np.nanmean(age), max(np.nanstd(age), 1e-6)
            df_cox['age_std'] = np.where(age_valid_mask, (age - mu) / sd, 0.0)
            cov_cols.append('age_std')
            cov_names.append('age')

    # 성별 (female=1)
    if 'gender' in df_cox.columns:
        df_cox['gender_f'] = (df_cox['gender'] == 'female').astype(int)
        cov_cols.append('gender_f')
        cov_names.append('gender_female')

    # IDH 보정 (LGG 코호트 + idh_adjust 플래그)
    if idh_adjust and cohort in ('TCGA-LGG', 'combined') and 'idh_mutant' in df_cox.columns:
        df_cox['idh_int'] = df_cox['idh_mutant'].astype(int)
        cov_cols.append('idh_int')
        cov_names.append('idh_mutant')

    # Combined 코호트: GBM 지표 추가
    if cohort == 'combined':
        df_cox['is_gbm'] = (df_cox['project_id'] == 'TCGA-GBM').astype(int)
        cov_cols.append('is_gbm')
        cov_names.append('cohort_GBM')

    result['cox_covariates'] = '+'.join(cov_names)

    if (len(cov_cols) > 1 and
            result['n_mut_events'] >= MIN_EVENTS_FOR_COX and
            result['n_wt_events'] >= MIN_EVENTS_FOR_COX):
        try:
            X_a = df_cox[cov_cols].fillna(0).values.astype(float)
            cox_a = fit_cox_ph(
                df_cox['os_days'].values,
                df_cox['os_event'].values,
                X_a, cov_names
            )
            result['cox_hr_adj']       = float(cox_a['hr'][0])
            result['cox_hr_adj_ci_low']  = float(cox_a['ci_lower'][0])
            result['cox_hr_adj_ci_high'] = float(cox_a['ci_upper'][0])
            result['cox_pval_adj']     = float(cox_a['pvalue'][0])
        except Exception as ex:
            log.warning(f"  Cox 보정 오류 ({gene},{cohort}): {ex}")

    # KM 데이터 저장 (플로팅용)
    result['_km_data'] = {
        'mut': {'times': t_mut, 'events': e_mut},
        'wt':  {'times': t_wt,  'events': e_wt},
    }
    return result


def run_all_analyses(df_full, genes_override=None, use_lifelines=False):
    """모든 유전자 × 코호트 조합 실행, BH 다중 검정 보정."""
    all_results = []
    km_store    = {}

    target_genes = ANALYSIS_GENES
    if genes_override:
        target_genes = {g: ANALYSIS_GENES[g] for g in genes_override
                        if g in ANALYSIS_GENES}

    for gene, cfg in target_genes.items():
        for cohort in cfg['cohorts']:
            idh_adj = cfg.get('idh_adjust', False)
            log.info(f"  분석: {gene} / {cohort} (IDH보정={idh_adj})")
            res = run_gene_survival_analysis(
                df_full, gene, cohort, idh_adj, use_lifelines)

            lrp = res.get('logrank_pvalue', np.nan)
            hr  = res.get('cox_hr_adj', np.nan)
            lrp_str = f"{lrp:.4f}" if (lrp is not None and lrp == lrp) else 'NA'
            hr_str  = f"{hr:.3f}"  if (hr  is not None and hr  == hr)  else 'NA'
            log.info(f"    n_mut={res['n_mutated']}, events={res['n_mut_events']}, "
                     f"logrank_p={lrp_str}, HR_adj={hr_str}")

            if '_km_data' in res:
                km_store[(gene, cohort)] = res.pop('_km_data')

            all_results.append(res)

    df_res = pd.DataFrame(all_results)

    # Benjamini-Hochberg 보정
    pvals = df_res['logrank_pvalue'].fillna(1.0).values
    try:
        from scipy.stats import false_discovery_control
        adj_pvals = false_discovery_control(pvals, method='bh')
    except (ImportError, AttributeError):
        # 수동 BH 보정
        n = len(pvals)
        order = np.argsort(pvals)
        ranked = np.empty(n)
        ranked[order] = np.arange(1, n + 1)
        adj_pvals = np.minimum(1.0, pvals * n / ranked)
        adj_pvals = np.minimum.accumulate(adj_pvals[order[::-1]])[::-1][np.argsort(order)]

    df_res['logrank_qvalue_bh']  = adj_pvals
    df_res['significant_nominal'] = df_res['logrank_pvalue'] < 0.05
    df_res['significant_fdr25']   = df_res['logrank_qvalue_bh'] < 0.25

    # 중앙 OS를 연으로도 표시
    for col in ('median_os_mut_days', 'median_os_wt_days'):
        df_res[col.replace('_days', '_years')] = (
            df_res[col].apply(
                lambda x: 'NR' if (x != x or np.isinf(x)) else f"{x/365.25:.2f}"
            )
        )

    return df_res, km_store


# ══════════════════════════════════════════════
# 6. 시각화
# ══════════════════════════════════════════════
def _get_km_survival_at(km_times, km_surv, query_time):
    """KM 곡선에서 특정 시점의 S(t) 값 반환 (step function)."""
    idx = np.searchsorted(km_times, query_time, side='right') - 1
    idx = max(0, min(idx, len(km_surv) - 1))
    return km_surv[idx]


def plot_km_curve(km_data, gene, cohort, result, output_dir, has_plots=True):
    """KM 생존 곡선 그리기 (matplotlib)."""
    if not has_plots:
        return

    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.gridspec import GridSpec
        try:
            import seaborn as sns
            sns.set_style('whitegrid')
        except ImportError:
            pass

        t_mut = km_data['mut']['times']
        e_mut = km_data['mut']['events']
        t_wt  = km_data['wt']['times']
        e_wt  = km_data['wt']['events']

        km_t_m, km_S_m, km_lo_m, km_hi_m, _ = kaplan_meier_estimator(t_mut, e_mut)
        km_t_w, km_S_w, km_lo_w, km_hi_w, _ = kaplan_meier_estimator(t_wt, e_wt)

        # 연도 변환
        to_yr = lambda arr: arr / 365.25

        fig = plt.figure(figsize=(10, 7))
        gs  = GridSpec(2, 1, height_ratios=[3, 1], hspace=0.08)
        ax  = fig.add_subplot(gs[0])
        ax2 = fig.add_subplot(gs[1])

        color_mut = '#D32F2F'   # 빨간
        color_wt  = '#1565C0'   # 파란

        n_mut = result['n_mutated']
        n_wt  = result['n_wildtype']

        # KM 곡선
        ax.step(to_yr(km_t_m), km_S_m, where='post',
                color=color_mut, lw=2.5, label=f'Mutated (n={n_mut})')
        ax.fill_between(to_yr(km_t_m), km_lo_m, km_hi_m,
                        step='post', alpha=0.15, color=color_mut)
        ax.step(to_yr(km_t_w), km_S_w, where='post',
                color=color_wt,  lw=2.5, label=f'Wild-type (n={n_wt})')
        ax.fill_between(to_yr(km_t_w), km_lo_w, km_hi_w,
                        step='post', alpha=0.15, color=color_wt)

        # 중도 절단 마크 (|)
        cens_m = t_mut[e_mut == 0]
        cens_w = t_wt[e_wt == 0]
        for tc in cens_m:
            sy = _get_km_survival_at(km_t_m, km_S_m, tc)
            ax.plot(tc / 365.25, sy, '+', color=color_mut,
                    ms=8, mew=1.5, zorder=5)
        for tc in cens_w:
            sy = _get_km_survival_at(km_t_w, km_S_w, tc)
            ax.plot(tc / 365.25, sy, '+', color=color_wt,
                    ms=8, mew=1.5, zorder=5)

        # p값 및 HR 어노테이션
        lrp = result.get('logrank_pvalue', np.nan)
        hr  = result.get('cox_hr_adj', result.get('cox_hr_unadj', np.nan))
        ci_lo = result.get('cox_hr_adj_ci_low', result.get('cox_hr_unadj_ci_low', np.nan))
        ci_hi = result.get('cox_hr_adj_ci_high', result.get('cox_hr_unadj_ci_high', np.nan))
        covs  = result.get('cox_covariates', '')

        if lrp == lrp:
            pstr = f'p = {lrp:.4f}' if lrp >= 0.0001 else 'p < 0.0001'
        else:
            pstr = 'p = N/A'
        ax.text(0.97, 0.22, f'Log-rank {pstr}',
                transform=ax.transAxes, ha='right', va='bottom',
                fontsize=11, fontweight='bold',
                color='#E65100' if (lrp == lrp and lrp < 0.05) else 'black')

        if hr == hr and ci_lo == ci_lo and ci_hi == ci_hi:
            hr_str = f'HR = {hr:.2f} (95% CI: {ci_lo:.2f}–{ci_hi:.2f})'
            adj_note = f' [{covs}]' if covs else ''
            ax.text(0.97, 0.14, hr_str + adj_note,
                    transform=ax.transAxes, ha='right', va='bottom',
                    fontsize=9, style='italic', color='#424242')

        # 중앙 OS
        med_m = result.get('median_os_mut_years', 'NR')
        med_w = result.get('median_os_wt_years', 'NR')
        ax.text(0.97, 0.06, f'Median OS: Mutated={med_m}yr, WT={med_w}yr',
                transform=ax.transAxes, ha='right', va='bottom',
                fontsize=9, color='#757575')

        ax.set_ylim(-0.02, 1.07)
        ax.set_ylabel('Overall Survival Probability', fontsize=12)
        ax.set_xlim(left=0)
        ax.legend(loc='upper right', fontsize=10, framealpha=0.9)
        cohort_label = cohort.replace('TCGA-', '').replace('combined', 'GBM+LGG')
        ax.set_title(f'{gene} binding site mutation — {cohort_label}', fontsize=13, pad=8)
        ax.tick_params(labelbottom=False)

        # At-risk 테이블
        x_ticks_yr = np.arange(0, max(np.max(to_yr(km_t_m)), np.max(to_yr(km_t_w))) + 1, 2)
        ax2.set_xlim(ax.get_xlim())
        ax2.set_yticks([1, 0])
        ax2.set_yticklabels(['Mutated', 'WT'], fontsize=9)
        ax2.set_xlabel('Time (years)', fontsize=12)
        ax2.set_xticks(x_ticks_yr)

        for yr in x_ticks_yr:
            days = yr * 365.25
            n_m = int(np.sum(t_mut >= days))
            n_w = int(np.sum(t_wt  >= days))
            ax2.text(yr, 1, str(n_m), ha='center', va='center',
                     fontsize=8, color=color_mut)
            ax2.text(yr, 0, str(n_w), ha='center', va='center',
                     fontsize=8, color=color_wt)

        ax2.set_ylim(-0.5, 1.5)
        ax2.spines[['top', 'right', 'left']].set_visible(False)
        ax2.set_ylabel('At risk', fontsize=9)
        ax2.tick_params(left=False)

        # 저장
        safe_gene = gene.replace('/', '_').replace(' ', '_')
        safe_coh  = cohort.replace('-', '_')
        stem = f"KM_{safe_gene}_{safe_coh}"
        fig.savefig(output_dir / f"{stem}.png", dpi=300, bbox_inches='tight')
        fig.savefig(output_dir / f"{stem}.pdf", bbox_inches='tight')
        plt.close(fig)
        log.info(f"  KM 저장: {stem}.png/pdf")

    except Exception as ex:
        log.warning(f"  KM 플롯 오류 ({gene},{cohort}): {ex}")


def plot_forest_plot(df_results, output_dir, has_plots=True):
    """Cox HR Forest plot 요약."""
    if not has_plots:
        return
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        # Cox HR가 있는 행만
        df_plt = df_results[df_results['cox_hr_adj'].notna()].copy()
        if len(df_plt) == 0:
            df_plt = df_results[df_results['cox_hr_unadj'].notna()].copy()
            hr_col, lo_col, hi_col, pval_col = (
                'cox_hr_unadj','cox_hr_unadj_ci_low','cox_hr_unadj_ci_high','cox_pval_unadj')
        else:
            hr_col, lo_col, hi_col, pval_col = (
                'cox_hr_adj','cox_hr_adj_ci_low','cox_hr_adj_ci_high','cox_pval_adj')

        df_plt = df_plt.sort_values(['cohort', 'n_mutated'], ascending=[True, False])
        n_rows = len(df_plt)
        if n_rows == 0:
            return

        fig, axes = plt.subplots(1, 2, figsize=(12, max(4, n_rows * 0.55 + 2)),
                                 gridspec_kw={'width_ratios': [2, 3]})

        ax_lab = axes[0]
        ax_for = axes[1]

        for ax in axes:
            ax.set_ylim(-0.5, n_rows - 0.5)
            ax.invert_yaxis()

        # 라벨 패널
        ax_lab.axis('off')
        for i, (_, row) in enumerate(df_plt.iterrows()):
            gene    = row['gene']
            cohort  = row['cohort'].replace('TCGA-', '').replace('combined', 'GBM+LGG')
            n_m     = int(row['n_mutated'])
            n_ev    = int(row['n_mut_events'])
            p_lr    = row['logrank_pvalue']
            p_str   = f'{p_lr:.3f}' if (p_lr == p_lr and p_lr < 1.0) else '-'
            bold    = row.get('significant_nominal', False)
            weight  = 'bold' if bold else 'normal'
            ax_lab.text(0.0, i, f'{gene}  ({cohort})', ha='left', va='center',
                        fontsize=9, fontweight=weight)
            ax_lab.text(1.0, i, f'n={n_m} ev={n_ev}  p={p_str}',
                        ha='right', va='center', fontsize=8, color='#555')

        # Forest plot 패널
        ax_for.axvline(1.0, color='gray', lw=1.0, linestyle='--')
        ax_for.set_xscale('log')

        for i, (_, row) in enumerate(df_plt.iterrows()):
            hr  = row[hr_col]
            lo  = row[lo_col]
            hi  = row[hi_col]
            sig = row.get('significant_nominal', False)
            color = '#C62828' if sig else '#1E88E5'
            ax_for.plot([lo, hi], [i, i], color=color, lw=1.5)
            ax_for.plot(hr, i, 's', color=color, ms=7, zorder=5)

        ax_for.set_xlabel('Hazard Ratio (95% CI, log scale)', fontsize=10)
        ax_for.set_title('Cox PH Hazard Ratios\n(red = nominal p<0.05)', fontsize=10)
        ax_for.yaxis.set_visible(False)

        fig.suptitle('miR-424/503 Binding Site Mutation — Survival Analysis',
                     fontsize=11, y=1.01)
        fig.tight_layout()
        fig.savefig(output_dir / 'forest_plot_cox_summary.png', dpi=300, bbox_inches='tight')
        fig.savefig(output_dir / 'forest_plot_cox_summary.pdf', bbox_inches='tight')
        plt.close(fig)
        log.info("  Forest plot 저장 완료")

    except Exception as ex:
        log.warning(f"  Forest plot 오류: {ex}")


# ══════════════════════════════════════════════
# 7. 결과 저장 및 요약 출력
# ══════════════════════════════════════════════
def save_results(df_results, output_dir):
    """결과 TSV 저장."""
    output_dir.mkdir(parents=True, exist_ok=True)

    # 전체 결과
    out_all = output_dir / 'survival_analysis_results.tsv'
    save_cols = [c for c in df_results.columns if not c.startswith('_')]
    df_results[save_cols].to_csv(out_all, sep='\t', index=False)
    log.info(f"  전체 결과 저장: {out_all}")

    # 요약 (p<0.05)
    df_sig = df_results[df_results['logrank_pvalue'] < 0.05]
    out_sig = output_dir / 'survival_summary.tsv'
    df_sig[save_cols].to_csv(out_sig, sep='\t', index=False)
    log.info(f"  유의 결과 저장: {out_sig} ({len(df_sig)}건)")


def print_final_summary(df_results):
    """콘솔 최종 요약."""
    print("\n" + "="*80)
    print("Phase 4: 생존 분석 결과 요약")
    print("="*80)

    print(f"\n{'유전자':<20} {'코호트':<12} {'n_mut':>5} {'이벤트':>4} "
          f"{'중앙OS_mut':>12} {'중앙OS_WT':>12} {'LR_p':>8} {'HR_adj':>8} "
          f"{'HR_CI':>18} {'Cox_p':>8}")
    print("-"*110)

    for _, row in df_results.iterrows():
        if row['n_mutated'] < 1:
            continue
        gene   = row['gene']
        cohort = row['cohort'].replace('TCGA-', '').replace('combined', 'GBM+LGG')
        n_m    = row['n_mutated']
        n_ev   = row['n_mut_events']
        m_m    = row.get('median_os_mut_years', 'NR')
        m_w    = row.get('median_os_wt_years',  'NR')
        lrp    = row['logrank_pvalue']
        hr     = row.get('cox_hr_adj', row.get('cox_hr_unadj', np.nan))
        ci_lo  = row.get('cox_hr_adj_ci_low',  row.get('cox_hr_unadj_ci_low', np.nan))
        ci_hi  = row.get('cox_hr_adj_ci_high', row.get('cox_hr_unadj_ci_high', np.nan))
        cp     = row.get('cox_pval_adj', row.get('cox_pval_unadj', np.nan))

        lrp_str = f"{lrp:.4f}" if (lrp == lrp) else "N/A"
        hr_str  = f"{hr:.3f}"  if (hr == hr)   else "N/A"
        ci_str  = (f"[{ci_lo:.2f}–{ci_hi:.2f}]"
                   if (ci_lo == ci_lo and ci_hi == ci_hi) else "N/A")
        cp_str  = f"{cp:.4f}"  if (cp == cp)   else "N/A"
        sig = "★" if (lrp == lrp and lrp < 0.05) else ""

        print(f"{gene+sig:<20} {cohort:<12} {n_m:>5} {n_ev:>4} "
              f"{str(m_m):>12} {str(m_w):>12} {lrp_str:>8} {hr_str:>8} "
              f"{ci_str:>18} {cp_str:>8}")

    print("\n★: Log-rank p < 0.05")
    n_sig = (df_results['logrank_pvalue'] < 0.05).sum()
    n_fdr = (df_results['logrank_qvalue_bh'] < 0.25).sum()
    print(f"\n유의 결과 (nominal p<0.05): {n_sig}건")
    print(f"유의 결과 (FDR q<0.25):     {n_fdr}건")
    print("="*80)


# ══════════════════════════════════════════════
# 8. 메인
# ══════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(
        description='Phase 4: miR-424/503 Binding Site Mutation Survival Analysis'
    )
    parser.add_argument('--force-download', action='store_true',
                        help='임상 데이터 강제 재다운로드')
    parser.add_argument('--no-plots', action='store_true',
                        help='KM/Forest 플롯 생성 건너뜀')
    parser.add_argument('--genes', nargs='+', default=None,
                        help='분석 유전자 지정 (기본: 모든 ANALYSIS_GENES)')
    args = parser.parse_args()

    log.info("="*60)
    log.info("Phase 4 시작: 생존 분석")
    log.info("="*60)

    # 출력 디렉토리 생성
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    CLINICAL_DIR.mkdir(parents=True, exist_ok=True)

    # ── 1. 패키지 설치 ──────────────────────────
    log.info("패키지 확인 중...")
    avail = check_and_install_packages()
    has_plots = avail.get('matplotlib', False) and not args.no_plots
    if not has_plots:
        log.info("  시각화 비활성화 (matplotlib 없거나 --no-plots)")

    # ── 2. 임상 데이터 다운로드 ─────────────────
    log.info("임상 데이터 로드 중...")
    df_clinical = download_clinical_data(CLINICAL_TSV, force=args.force_download)
    log.info(f"  임상 데이터: {len(df_clinical)}명")

    # ── 3. IDH 상태 다운로드 ────────────────────
    log.info("IDH 상태 로드 중...")
    df_idh = download_idh_status(IDH_TSV, force=args.force_download)
    log.info(f"  IDH 변이 보유자: {len(df_idh)}명")

    # ── 4. Binding site 변이 로드 ───────────────
    log.info("Binding site 변이 로드 중...")
    if not BINDING_MUTS.exists():
        log.error(f"Binding site 변이 파일이 없습니다: {BINDING_MUTS}")
        log.error("먼저 Phase 2(03_process_tcga_maf.py)를 실행하세요.")
        sys.exit(1)
    df_bs = pd.read_csv(BINDING_MUTS, sep='\t', low_memory=False)
    log.info(f"  변이 수: {len(df_bs):,}개, 유전자: {df_bs['Hugo_Symbol'].nunique()}개")

    # ── 5. 환자 변이 매트릭스 생성 ──────────────
    log.info("환자 × 유전자 변이 매트릭스 구성 중...")
    df_patient_mut, all_genes = build_patient_mutation_matrix(df_bs)

    # ── 6. 데이터 3-way Merge ───────────────────
    log.info("임상 + 변이 + IDH 데이터 통합 중...")
    df_full = merge_clinical_mutation(df_clinical, df_patient_mut, df_idh)

    # 검증 출력
    n_gbm = (df_full['project_id'] == 'TCGA-GBM').sum()
    n_lgg = (df_full['project_id'] == 'TCGA-LGG').sum()
    n_mut = (df_full['any_binding_site_mut'] == 1).sum()
    n_idh = df_full['idh_mutant'].sum()
    log.info(f"  통합 데이터: GBM={n_gbm}명, LGG={n_lgg}명")
    log.info(f"  변이 보유자: {n_mut}명, IDH 변이자: {n_idh}명")

    # OS 유효 데이터 통계
    n_valid_os = (df_full['os_days'].notna() & df_full['os_event'].notna()).sum()
    log.info(f"  OS 유효 데이터: {n_valid_os}명")

    # ── 7. 생존 분석 실행 ───────────────────────
    log.info("="*60)
    log.info("생존 분석 실행 중...")
    log.info("="*60)
    df_results, km_store = run_all_analyses(
        df_full,
        genes_override=args.genes,
        use_lifelines=avail.get('lifelines', False)
    )

    # ── 8. 시각화 ───────────────────────────────
    if has_plots:
        log.info("KM 곡선 생성 중...")
        for (gene, cohort), km_data in km_store.items():
            res_row = df_results[
                (df_results['gene'] == gene) &
                (df_results['cohort'] == cohort)
            ]
            if len(res_row) > 0:
                plot_km_curve(km_data, gene, cohort,
                              res_row.iloc[0].to_dict(),
                              FIG_DIR, has_plots=True)

        log.info("Forest plot 생성 중...")
        plot_forest_plot(df_results, FIG_DIR, has_plots=True)

    # ── 9. 결과 저장 ────────────────────────────
    save_results(df_results, RESULTS_DIR)

    # ── 10. 최종 요약 출력 ──────────────────────
    print_final_summary(df_results)

    log.info("Phase 4 완료!")
    log.info(f"  결과 저장 위치: {RESULTS_DIR}")
    log.info(f"  KM 플롯:       {FIG_DIR}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
