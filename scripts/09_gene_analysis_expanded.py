#!/usr/bin/env python3
"""
Script 09: 확대 분석 — 유전자 수준 De-repression Score + 생존 분석
==================================================================
Top 200 miRNA binding site 변이를 이용한 유전자 수준 분석:
1. 각 유전자의 De-repression Score 계산 (multi-miRNA bonus 적용)
2. GBM vs LGG Fisher's exact test
3. BH FDR 보정
4. 상위 후보 유전자 자동 선별 → 생존 분석 (KM + Cox)
5. 히트맵, Forest plot, KM 곡선 생성

입력:
  data/processed/glioma_binding_site_mutations_top200.tsv  (Script 08 결과)
  data/binding_sites/expanded/binding_site_db_top200.tsv
  data/clinical/tcga_glioma_clinical.tsv
  data/clinical/tcga_glioma_idh_status.tsv
  results/derepression_score_all_genes.tsv                 (기존 miR-424/503 결과, 비교용)

출력:
  results/expanded/derepression_score_top200.tsv
  results/expanded/priority_genes_top200.tsv
  results/expanded/survival/survival_analysis_results_top200.tsv
  results/figures/expanded/KM_*.png/pdf
  results/figures/expanded/forest_plot_top200.png/pdf
  results/figures/expanded/mirna_coverage_heatmap.png
  logs/script09_expanded_analysis.log

사용법:
  python scripts/09_gene_analysis_expanded.py
  python scripts/09_gene_analysis_expanded.py --no-plots
  python scripts/09_gene_analysis_expanded.py --top-genes 20  # 생존 분석 대상 수
"""

import os
import sys
import logging
import argparse
import warnings
import math
import subprocess
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')

# matplotlib 백엔드 설정 (서버 환경)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ──────────────────────────────────────────────
# 경로 설정
# ──────────────────────────────────────────────
BASE          = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers")

BS_MUTS_TOP200  = BASE / "data/processed/glioma_binding_site_mutations_top200.tsv"
EXPANDED_DB     = BASE / "data/binding_sites/expanded/binding_site_db_top200.tsv"
CLINICAL_TSV    = BASE / "data/clinical/tcga_glioma_clinical.tsv"
IDH_TSV         = BASE / "data/clinical/tcga_glioma_idh_status.tsv"
PREV_DS_TSV     = BASE / "results/derepression_score_all_genes.tsv"
TOP200_TSV      = BASE / "data/mirna_expression/top200_glioma_mirnas.tsv"

RESULTS_DIR   = BASE / "results/expanded"
FIG_DIR       = BASE / "results/figures/expanded"
SURV_DIR      = RESULTS_DIR / "survival"
LOGS_DIR      = BASE / "logs"

for d in [RESULTS_DIR, FIG_DIR, SURV_DIR, LOGS_DIR]:
    d.mkdir(parents=True, exist_ok=True)

OUT_DS_TSV    = RESULTS_DIR / "derepression_score_top200.tsv"
OUT_PRI_TSV   = RESULTS_DIR / "priority_genes_top200.tsv"
OUT_SURV_TSV  = SURV_DIR / "survival_analysis_results_top200.tsv"

# ── DS 계산 가중치 (기존 Phase 3과 동일) ──
TIER_WEIGHT      = {"Tier1": 3.0, "Tier2": 2.0, "Tier3": 1.0}
SITE_TYPE_WEIGHT = {"8mer": 1.5, "7mer-m8": 1.2, "7mer-A1": 1.0, "6mer": 0.7}

# ──────────────────────────────────────────────
# 로깅
# ──────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / "script09_expanded_analysis.log"),
        logging.StreamHandler(),
    ]
)
log = logging.getLogger(__name__)


# ══════════════════════════════════════════════
# 1. 데이터 로드
# ══════════════════════════════════════════════
def load_all_data():
    """모든 입력 데이터 로드."""
    # binding site 변이
    log.info(f"Binding site 변이 로드: {BS_MUTS_TOP200}")
    df_bs = pd.read_csv(BS_MUTS_TOP200, sep='\t', low_memory=False)
    log.info(f"  변이: {len(df_bs)}개, 컬럼: {len(df_bs.columns)}개")

    # 확대 DB (site 정보)
    log.info(f"확대 DB 로드: {EXPANDED_DB}")
    df_db = pd.read_csv(EXPANDED_DB, sep='\t', low_memory=False)
    log.info(f"  DB 레코드: {len(df_db)}개")

    # miRNA 목록
    df_top200 = None
    if TOP200_TSV.exists():
        df_top200 = pd.read_csv(TOP200_TSV, sep='\t')
        log.info(f"  Top 200 miRNA: {len(df_top200)}개")

    # hit 컬럼 (miRNA 키) 추출
    mirna_keys = sorted(set(
        col.replace('_hit', '')
        for col in df_bs.columns
        if col.endswith('_hit') and not col.startswith('mir424') and not col.startswith('mir503')
    ))
    # mir424/mir503 이외의 _hit 컬럼이 없으면 any로 동작
    all_hit_cols = [c for c in df_bs.columns if c.endswith('_hit')]
    if not mirna_keys and all_hit_cols:
        mirna_keys = [c.replace('_hit', '') for c in all_hit_cols]
    log.info(f"  분석 대상 miRNA 키: {len(mirna_keys)}개")

    # 샘플 수 (patient_id 기준)
    if 'Tumor_Sample_Barcode' in df_bs.columns:
        df_bs['patient_id'] = df_bs['Tumor_Sample_Barcode'].str[:12]
    elif 'patient_id' not in df_bs.columns:
        df_bs['patient_id'] = 'unknown'

    return df_bs, df_db, mirna_keys, df_top200


def load_clinical_idh():
    """임상 + IDH 데이터 로드."""
    if not CLINICAL_TSV.exists():
        log.error(f"임상 데이터 없음: {CLINICAL_TSV}")
        log.error("먼저 Phase 4를 실행하세요: python scripts/05_survival_analysis.py")
        return None, None

    df_clin = pd.read_csv(CLINICAL_TSV, sep='\t')
    log.info(f"임상 데이터: {len(df_clin)}명")

    df_idh = None
    if IDH_TSV.exists():
        df_idh = pd.read_csv(IDH_TSV, sep='\t')
        log.info(f"IDH 데이터: {len(df_idh)}명")

    return df_clin, df_idh


# ══════════════════════════════════════════════
# 2. 유전자별 집계 및 DS 계산
# ══════════════════════════════════════════════
def get_total_samples(df_bs):
    """전체 코호트 샘플 수 추정 (기존 Phase 3와 동일하게 임상 데이터 기준)."""
    if CLINICAL_TSV.exists():
        df_clin = pd.read_csv(CLINICAL_TSV, sep='\t', usecols=['project_id'] if 'project_id' in
                               pd.read_csv(CLINICAL_TSV, sep='\t', nrows=1).columns else ['submitter_id'])
        if 'project_id' in df_clin.columns:
            n_gbm = (df_clin['project_id'] == 'TCGA-GBM').sum()
            n_lgg = (df_clin['project_id'] == 'TCGA-LGG').sum()
            return n_gbm, n_lgg, n_gbm + n_lgg
    # fallback: 변이 데이터에서 추정
    if 'project_id' in df_bs.columns:
        n_gbm = df_bs[df_bs['project_id']=='TCGA-GBM']['patient_id'].nunique()
        n_lgg = df_bs[df_bs['project_id']=='TCGA-LGG']['patient_id'].nunique()
    else:
        n_gbm = n_lgg = 300
    return n_gbm, n_lgg, n_gbm + n_lgg


def aggregate_by_gene(df_bs, df_db, mirna_keys):
    """유전자별 변이 집계 및 miRNA 타겟팅 정보 수집."""
    log.info("유전자별 집계 중...")

    n_gbm_total, n_lgg_total, n_total = get_total_samples(df_bs)
    log.info(f"  코호트 전체: GBM={n_gbm_total}, LGG={n_lgg_total}, 합계={n_total}")

    # 변이 유전자 목록
    gene_col = 'Hugo_Symbol' if 'Hugo_Symbol' in df_bs.columns else df_bs.columns[0]
    sample_col = 'patient_id'

    # DB에서 유전자별 binding site 정보 사전 구축
    db_gene_info = {}
    for gene, grp in df_db.groupby('gene'):
        # 각 유전자에 대해 miRNA별 best site 정보
        mirna_sites = defaultdict(list)
        for _, row in grp.iterrows():
            mirna_sites[row['mirna_key']].append({
                'site_type':     row.get('site_type', ''),
                'tier':          row.get('tier', ''),
                'ts_score':      row.get('ts_score', 0),
                'context_score': row.get('context_score', None),
            })
        db_gene_info[gene] = mirna_sites

    gene_records = []
    all_genes = df_bs[gene_col].dropna().unique()

    for gene in all_genes:
        grp = df_bs[df_bs[gene_col] == gene]

        n_mut_total   = grp[sample_col].nunique()
        n_mut_gbm     = grp[grp.get('project_id', pd.Series()) == 'TCGA-GBM'][sample_col].nunique() \
                        if 'project_id' in grp.columns else 0
        n_mut_lgg     = grp[grp.get('project_id', pd.Series()) == 'TCGA-LGG'][sample_col].nunique() \
                        if 'project_id' in grp.columns else 0
        rate_total    = n_mut_total / n_total if n_total > 0 else 0
        rate_gbm      = n_mut_gbm   / n_gbm_total if n_gbm_total > 0 else 0
        rate_lgg      = n_mut_lgg   / n_lgg_total if n_lgg_total > 0 else 0

        # 해당 유전자를 타겟하는 miRNA 목록
        targeting_mirnas = []
        best_site_type   = ''
        best_tier        = ''
        best_ts_score    = 0
        best_ctx         = None
        best_weight      = 0.0

        gene_db = db_gene_info.get(gene, {})
        for mk in mirna_keys:
            hit_col = f'{mk}_hit'
            if hit_col in grp.columns and grp[hit_col].any():
                targeting_mirnas.append(mk)

        # DB에서 best binding site 정보 획득
        for mk in targeting_mirnas:
            sites = gene_db.get(mk, [])
            for s in sites:
                tw = TIER_WEIGHT.get(s['tier'], 1.0)
                sw = SITE_TYPE_WEIGHT.get(s['site_type'], 0.7)
                w  = tw * sw
                if w > best_weight:
                    best_weight    = w
                    best_site_type = s['site_type']
                    best_tier      = s['tier']
                    best_ts_score  = int(s.get('ts_score', 0))
                    ctx = s.get('context_score', None)
                    try:
                        ctx_v = float(ctx)
                        best_ctx = ctx_v if not (math.isnan(ctx_v)) else None
                    except (TypeError, ValueError):
                        pass

        n_targeting_mirnas = len(targeting_mirnas)
        n_binding_sites    = sum(len(gene_db.get(mk, [])) for mk in targeting_mirnas)

        rec = {
            'gene':             gene,
            'n_mut_total':      n_mut_total,
            'n_mut_gbm':        n_mut_gbm,
            'n_mut_lgg':        n_mut_lgg,
            'rate_total':       rate_total,
            'rate_gbm':         rate_gbm,
            'rate_lgg':         rate_lgg,
            'n_targeting_mirnas': n_targeting_mirnas,
            'targeting_mirnas': ','.join(sorted(targeting_mirnas)),
            'best_site_type':   best_site_type,
            'best_tier':        best_tier,
            'best_ts_score':    best_ts_score,
            'best_context_score': best_ctx,
            'n_binding_sites':  n_binding_sites,
        }
        gene_records.append(rec)

    df_genes = pd.DataFrame(gene_records)
    log.info(f"  집계 완료: {len(df_genes)}개 유전자")
    return df_genes, n_gbm_total, n_lgg_total, n_total


def calculate_ds_expanded(df_genes):
    """
    확대 DS 계산:
    DS = mut_rate × tier_weight × site_type_weight × |context_score|
         × multi_mirna_bonus × site_bonus × 1000

    multi_mirna_bonus = 1.0 + 0.3 × log2(n_targeting_mirnas)
    (n=1: 1.0, n=2: 1.3, n=4: 1.6, n=8: 1.9)
    """
    log.info("De-repression Score (확대) 계산 중...")
    ds_vals = []

    for _, row in df_genes.iterrows():
        mut_rate   = float(row.get('rate_total', 0))
        tier       = row.get('best_tier', '')
        site_type  = row.get('best_site_type', '')
        ctx_raw    = row.get('best_context_score', None)
        n_sites    = int(row.get('n_binding_sites', 1))
        n_mirnas   = int(row.get('n_targeting_mirnas', 1))

        tw = TIER_WEIGHT.get(tier, 1.0)
        sw = SITE_TYPE_WEIGHT.get(site_type, 0.7)

        # context score
        try:
            ctx_val = abs(float(ctx_raw))
            if math.isnan(ctx_val) or ctx_val == 0:
                ctx_val = 0.1
        except (TypeError, ValueError):
            ctx_val = 0.1

        # multi_mirna_bonus
        if n_mirnas <= 0:
            n_mirnas = 1
        multi_bonus = 1.0 + 0.3 * math.log2(n_mirnas)

        # site_bonus (binding site 수)
        site_bonus = 1.0 + 0.1 * min(n_sites - 1, 5)

        ds = mut_rate * tw * sw * ctx_val * multi_bonus * site_bonus * 1000
        ds_vals.append(round(ds, 4))

    df_genes['derepression_score'] = ds_vals
    df_genes = df_genes.sort_values('derepression_score', ascending=False).reset_index(drop=True)
    log.info(f"  DS 계산 완료: max={max(ds_vals):.2f}, median={pd.Series(ds_vals).median():.4f}")
    return df_genes


def run_fisher_tests(df_genes, n_gbm, n_lgg):
    """GBM vs LGG 비율 Fisher's exact test."""
    log.info("Fisher's exact test (GBM vs LGG) 실행 중...")
    pvals, gbm_enr, lgg_enr = [], [], []

    for _, row in df_genes.iterrows():
        a = int(row['n_mut_gbm'])
        b = int(row['n_mut_lgg'])
        c = n_gbm - a
        d = n_lgg - b
        if (a + b + c + d) == 0 or (a + b == 0):
            pvals.append(1.0)
            gbm_enr.append(False)
            lgg_enr.append(False)
            continue
        _, p = stats.fisher_exact([[a, b], [c, d]])
        pvals.append(p)
        rate_g = a / n_gbm if n_gbm > 0 else 0
        rate_l = b / n_lgg if n_lgg > 0 else 0
        gbm_enr.append(rate_g > rate_l and p < 0.05)
        lgg_enr.append(rate_l > rate_g and p < 0.05)

    df_genes['fisher_pval']  = pvals
    df_genes['gbm_enriched'] = gbm_enr
    df_genes['lgg_enriched'] = lgg_enr

    # BH 보정
    try:
        q_vals = stats.false_discovery_control(np.array(pvals), method='bh')
    except Exception:
        from statsmodels.stats.multitest import multipletests
        _, q_vals, _, _ = multipletests(pvals, method='fdr_bh')
    df_genes['fisher_qval'] = q_vals

    n_gbm_spec = sum(gbm_enr)
    n_lgg_spec = sum(lgg_enr)
    log.info(f"  GBM 특이 (p<0.05): {n_gbm_spec}개, LGG 특이 (p<0.05): {n_lgg_spec}개")
    return df_genes


# ══════════════════════════════════════════════
# 3. 생존 분석 후보 선정 및 실행
# ══════════════════════════════════════════════
def select_survival_candidates(df_genes, top_n=30, min_mut=3):
    """
    생존 분석 자동 후보 선정:
    DS 상위 top_n AND n_mut_total ≥ min_mut
    + any_top200_bs_hit (복합 지표)
    """
    # DS 상위 top_n 중 n_mut ≥ min_mut인 유전자
    df_sorted = df_genes.sort_values('derepression_score', ascending=False)
    df_candidates = df_sorted[df_sorted['n_mut_total'] >= min_mut].head(top_n).copy()

    log.info(f"생존 분석 후보: DS 상위 {top_n} 중 n_mut≥{min_mut}인 {len(df_candidates)}개 유전자")
    for _, r in df_candidates.iterrows():
        log.info(f"    {r['gene']:<20} DS={r['derepression_score']:8.2f}  "
                 f"n_mut={r['n_mut_total']:3d}  "
                 f"({r['targeting_mirnas'][:40]}...)" if len(r.get('targeting_mirnas','')) > 40
                 else f"    {r['gene']:<20} DS={r['derepression_score']:8.2f}  "
                      f"n_mut={r['n_mut_total']:3d}  ({r['targeting_mirnas']})")

    analysis_config = {}
    for _, row in df_candidates.iterrows():
        gene = row['gene']
        # LGG enriched이면 LGG 포함, GBM enriched이면 GBM 포함
        cohorts = ['combined']
        if row.get('lgg_enriched', False) or row.get('rate_lgg', 0) > row.get('rate_gbm', 0):
            cohorts = ['TCGA-LGG', 'combined']
        if row.get('gbm_enriched', False) or row.get('rate_gbm', 0) > row.get('rate_lgg', 0):
            cohorts = ['TCGA-GBM', 'combined']
        if row.get('n_mut_gbm', 0) > 0 and row.get('n_mut_lgg', 0) > 0:
            cohorts = ['TCGA-LGG', 'TCGA-GBM', 'combined']
        analysis_config[gene] = {
            'cohorts': cohorts,
            'idh_adjust': True,  # 기본적으로 IDH 보정
            'n_mut': int(row['n_mut_total']),
            'ds':    float(row['derepression_score']),
        }

    # any_top200_bs_hit 복합 지표 추가
    analysis_config['any_top200_bs_mut'] = {
        'cohorts': ['TCGA-LGG', 'TCGA-GBM', 'combined'],
        'idh_adjust': True,
        'n_mut': int(df_genes['n_mut_total'].sum()),
        'ds':    0.0,
    }

    return df_candidates, analysis_config


def run_survival_analyses(df_bs, df_clin, df_idh, analysis_config):
    """
    분석 설정에 따라 KM + Log-rank + Cox 실행.
    05_survival_analysis.py의 핵심 로직 재사용.
    """
    log.info("생존 분석 실행 중...")

    # 05_survival_analysis.py에서 필요한 함수들을 여기서 인라인 구현
    # (import 오류 방지를 위해 독립 구현)

    import warnings as _w
    _w.filterwarnings('ignore')
    from scipy.optimize import minimize as scipy_minimize

    # OS 데이터 준비
    df_clin = df_clin.copy()
    df_clin['os_event'] = (df_clin['vital_status'] == 'Dead').astype(int)
    df_clin['os_days']  = np.where(
        df_clin['vital_status'] == 'Dead',
        pd.to_numeric(df_clin.get('days_to_death', pd.Series()), errors='coerce'),
        pd.to_numeric(df_clin.get('days_to_last_follow_up', pd.Series()), errors='coerce')
    )

    # IDH 상태
    if df_idh is not None and 'submitter_id' in df_idh.columns:
        idh_set = set(df_idh['submitter_id'])
        df_clin['idh_mutant'] = df_clin.get('submitter_id', pd.Series()).isin(idh_set).astype(int)
    else:
        df_clin['idh_mutant'] = 0

    # 환자 변이 매트릭스 구성
    df_bs['patient_id_12'] = df_bs['Tumor_Sample_Barcode'].str[:12] \
        if 'Tumor_Sample_Barcode' in df_bs.columns else df_bs.get('patient_id', '')

    # 유전자별 변이 보유 환자 set
    gene_col = 'Hugo_Symbol' if 'Hugo_Symbol' in df_bs.columns else df_bs.columns[0]
    patient_gene_mut = {}  # gene → set of patient_ids
    for gene, grp in df_bs.groupby(gene_col):
        patient_gene_mut[gene] = set(grp['patient_id_12'])
    patient_any_mut = set(df_bs['patient_id_12'])

    # 임상 데이터의 patient_id 컬럼 확인
    if 'submitter_id' in df_clin.columns:
        df_clin['patient_id'] = df_clin['submitter_id']
    elif 'patient_id' not in df_clin.columns:
        log.warning("임상 데이터에 submitter_id/patient_id 컬럼 없음")
        return pd.DataFrame()

    # OS 유효 데이터만
    df_os = df_clin[df_clin['os_days'].notna() & (df_clin['os_days'] > 0)].copy()
    log.info(f"  OS 유효 데이터: {len(df_os)}명")

    results = []
    km_store = {}

    for gene, config in analysis_config.items():
        for cohort in config['cohorts']:
            # 코호트 필터
            if cohort == 'combined':
                df_c = df_os[df_os['project_id'].fillna('').str.contains('GBM|LGG')].copy()
            else:
                df_c = df_os[df_os['project_id'].fillna('') == cohort].copy()

            if len(df_c) == 0:
                continue

            # 변이 상태 부여
            if gene == 'any_top200_bs_mut':
                df_c['mut_status'] = df_c['patient_id'].isin(patient_any_mut).astype(int)
            else:
                gene_patients = patient_gene_mut.get(gene, set())
                df_c['mut_status'] = df_c['patient_id'].isin(gene_patients).astype(int)

            n_mut = df_c['mut_status'].sum()
            n_wt  = (df_c['mut_status'] == 0).sum()

            if n_mut < 2 or n_wt < 5:
                log.info(f"    {gene}/{cohort}: n_mut={n_mut} — 건너뜀 (샘플 부족)")
                continue

            times  = df_c['os_days'].values.astype(float)
            events = df_c['os_event'].values.astype(int)
            mut_st = df_c['mut_status'].values.astype(int)

            # Log-rank test
            try:
                from scipy.stats import logrank
                res_lr = logrank(
                    x=times[mut_st == 1], y=times[mut_st == 0],
                    alternative='two-sided',
                )
                lr_p  = float(res_lr.pvalue)
                lr_stat = float(res_lr.statistic)
            except Exception:
                try:
                    t_mut = times[mut_st == 1]
                    e_mut = events[mut_st == 1]
                    t_wt  = times[mut_st == 0]
                    e_wt  = events[mut_st == 0]
                    # simple log-rank approximation
                    from scipy.stats import chi2
                    # Using Mantel-Cox approach
                    combined = np.concatenate([t_mut, t_wt])
                    ev_combined = np.concatenate([e_mut, e_wt])
                    grp = np.concatenate([np.ones(len(t_mut)), np.zeros(len(t_wt))])
                    unique_times = np.unique(combined[ev_combined == 1])
                    O1 = E1 = V = 0
                    for t in unique_times:
                        n1 = np.sum(t_mut >= t)
                        n0 = np.sum(t_wt  >= t)
                        d1 = np.sum((t_mut == t) & (e_mut == 1))
                        d0 = np.sum((t_wt  == t) & (e_wt  == 1))
                        n  = n1 + n0
                        d  = d1 + d0
                        if n < 2 or d == 0:
                            continue
                        e1 = d * n1 / n
                        E1 += e1
                        O1 += d1
                        V  += d * n1 * n0 / (n * n) * (n - d) / (n - 1) if n > 1 else 0
                    if V > 0:
                        lr_stat = (O1 - E1) ** 2 / V
                        lr_p    = 1 - chi2.cdf(lr_stat, df=1)
                    else:
                        lr_stat, lr_p = 0.0, 1.0
                except Exception as e2:
                    log.warning(f"    {gene}/{cohort}: Log-rank 실패: {e2}")
                    lr_stat, lr_p = 0.0, 1.0

            # KM 중앙 OS
            def km_median(t_arr, e_arr):
                if len(t_arr) == 0:
                    return np.nan
                order  = np.argsort(t_arr)
                t_s    = t_arr[order]
                e_s    = e_arr[order]
                S      = 1.0
                prev_t = -1
                times_km   = [0]
                surv_km    = [1.0]
                for i, t in enumerate(t_s):
                    if t == prev_t:
                        continue
                    n_risk  = len(t_s) - i
                    n_ev    = np.sum((t_s == t) & (e_s == 1))
                    if n_ev > 0:
                        S = S * (1 - n_ev / n_risk)
                        times_km.append(t)
                        surv_km.append(S)
                    prev_t = t
                times_km  = np.array(times_km)
                surv_km   = np.array(surv_km)
                cross_50  = np.where(surv_km <= 0.5)[0]
                if len(cross_50) == 0:
                    return np.inf
                return times_km[cross_50[0]]

            n_mut_ev = events[mut_st == 1].sum()
            n_wt_ev  = events[mut_st == 0].sum()
            med_mut  = km_median(times[mut_st == 1], events[mut_st == 1])
            med_wt   = km_median(times[mut_st == 0], events[mut_st == 0])

            # Cox PH (covariates: mut_status + age + gender + IDH if LGG/combined)
            # lifelines.CoxPHFitter 사용 (BFGS보다 안정적)
            try:
                from lifelines import CoxPHFitter as _CoxPH
                _lifelines_ok = True
            except ImportError:
                _lifelines_ok = False

            def fit_cox_lifelines(df_sub, duration_col, event_col, mut_col):
                """lifelines CoxPHFitter로 Cox PH 실행."""
                try:
                    cph = _CoxPH(penalizer=0.1)
                    cph.fit(df_sub, duration_col=duration_col, event_col=event_col,
                            show_progress=False)
                    summ = cph.summary
                    if mut_col not in summ.index:
                        return None, None, None, None
                    row = summ.loc[mut_col]
                    hr     = float(np.exp(row['coef']))
                    ci_lo  = float(np.exp(row['coef lower 95%']))
                    ci_hi  = float(np.exp(row['coef upper 95%']))
                    pv     = float(row['p'])
                    return hr, ci_lo, ci_hi, pv
                except Exception:
                    return None, None, None, None

            cox_hr = cox_ci_lo = cox_ci_hi = cox_p = None
            sufficient_power = (n_mut_ev >= 3 and n_wt_ev >= 3)

            if sufficient_power and _lifelines_ok:
                # Cox 데이터프레임 구성
                cox_df = pd.DataFrame({
                    'duration': times,
                    'event':    events,
                    'mut':      mut_st.astype(float),
                })
                if 'age_at_diagnosis' in df_c.columns:
                    age_vals = pd.to_numeric(df_c['age_at_diagnosis'], errors='coerce')
                    cox_df['age'] = age_vals.fillna(age_vals.median()).values
                if 'gender' in df_c.columns:
                    cox_df['female'] = (df_c['gender'] == 'female').astype(float).values
                if config.get('idh_adjust') and 'idh_mutant' in df_c.columns:
                    idh_vals = df_c['idh_mutant'].fillna(0).astype(float)
                    if idh_vals.std() > 0:   # 분산 없으면 제외
                        cox_df['idh_mut'] = idh_vals.values
                if cohort == 'combined' and 'project_id' in df_c.columns:
                    is_gbm = (df_c['project_id'] == 'TCGA-GBM').astype(float)
                    if is_gbm.std() > 0:
                        cox_df['is_gbm'] = is_gbm.values

                cox_hr, cox_ci_lo, cox_ci_hi, cox_p = fit_cox_lifelines(
                    cox_df, 'duration', 'event', 'mut'
                )

            # KM 데이터 저장 (플롯용)
            km_store[(gene, cohort)] = {
                'times_mut':  times[mut_st == 1],
                'events_mut': events[mut_st == 1],
                'times_wt':   times[mut_st == 0],
                'events_wt':  events[mut_st == 0],
            }

            rec = {
                'gene':               gene,
                'cohort':             cohort,
                'n_total':            len(df_c),
                'n_mutated':          int(n_mut),
                'n_wildtype':         int(n_wt),
                'n_mut_events':       int(n_mut_ev),
                'n_wt_events':        int(n_wt_ev),
                'median_os_mut_days': float(med_mut) if not math.isinf(med_mut) else None,
                'median_os_wt_days':  float(med_wt)  if not math.isinf(med_wt)  else None,
                'median_os_mut_years': round(med_mut / 365.25, 2) if not math.isinf(med_mut) else None,
                'median_os_wt_years':  round(med_wt  / 365.25, 2) if not math.isinf(med_wt)  else None,
                'logrank_pvalue':     lr_p,
                'logrank_statistic':  lr_stat,
                'cox_hr_adj':         cox_hr,
                'cox_hr_ci_low':      cox_ci_lo,
                'cox_hr_ci_high':     cox_ci_hi,
                'cox_pval_adj':       cox_p,
                'sufficient_power':   sufficient_power,
                'ds': config.get('ds', 0.0),
            }
            log.info(f"    {gene:20s} / {cohort:12s}: "
                     f"n_mut={n_mut}, events={n_mut_ev}, "
                     f"LR_p={lr_p:.4f}" + (f", HR={cox_hr:.3f}" if cox_hr else ""))
            results.append(rec)

    if not results:
        return pd.DataFrame(), km_store

    df_res = pd.DataFrame(results)

    # BH 보정
    pvals_arr = df_res['logrank_pvalue'].fillna(1.0).values
    try:
        q_vals = stats.false_discovery_control(pvals_arr, method='bh')
    except Exception:
        q_vals = pvals_arr
    df_res['logrank_qval_bh']     = q_vals
    df_res['significant_nominal'] = df_res['logrank_pvalue'] < 0.05
    df_res['significant_fdr25']   = df_res['logrank_qval_bh'] < 0.25

    return df_res, km_store


# ══════════════════════════════════════════════
# 4. 시각화
# ══════════════════════════════════════════════
def plot_km_curve(km_data, gene, cohort, n_mut, n_wt, lr_p, cox_hr, out_dir):
    """KM 생존 곡선 생성."""
    def _km_curve(t_arr, e_arr):
        if len(t_arr) == 0:
            return np.array([0, 0]), np.array([1.0, 1.0])
        order = np.argsort(t_arr)
        t_s, e_s = t_arr[order], e_arr[order]
        S, times_km, surv_km = 1.0, [0], [1.0]
        for i, t in enumerate(t_s):
            n_risk = len(t_s) - i
            n_ev   = np.sum((t_s == t) & (e_s == 1))
            if n_ev > 0:
                S = S * (1 - n_ev / n_risk)
            times_km.append(t)
            surv_km.append(S)
        return np.array(times_km), np.array(surv_km)

    t_mut = km_data['times_mut']
    e_mut = km_data['events_mut']
    t_wt  = km_data['times_wt']
    e_wt  = km_data['events_wt']

    fig, ax = plt.subplots(figsize=(8, 5))
    for t_arr, e_arr, color, label, n in [
        (t_mut, e_mut, 'red',   f'Mutated (n={n_mut})',  n_mut),
        (t_wt,  e_wt,  'blue',  f'Wild-type (n={n_wt})', n_wt),
    ]:
        if len(t_arr) == 0:
            continue
        times_km, surv_km = _km_curve(t_arr, e_arr)
        ax.step(times_km / 365.25, surv_km, where='post', color=color, label=label, lw=1.8)
        # censoring ticks
        cens = t_arr[e_arr == 0]
        ax.scatter(cens / 365.25,
                   [surv_km[np.searchsorted(times_km, c, side='right') - 1] for c in cens],
                   marker='|', color=color, s=30, zorder=5, alpha=0.6)

    p_str  = f"p={lr_p:.4f}" if lr_p is not None else "p=NA"
    hr_str = f"HR={cox_hr:.2f}" if cox_hr is not None else ""
    title  = f"{gene} — {cohort}\n{p_str}  {hr_str}"
    ax.set_title(title, fontsize=12, fontweight='bold')
    ax.set_xlabel("Time (years)", fontsize=11)
    ax.set_ylabel("Survival Probability", fontsize=11)
    ax.set_ylim(-0.05, 1.05)
    ax.legend(loc='upper right', fontsize=10)
    ax.axhline(0.5, color='gray', linestyle='--', alpha=0.4)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    safe_gene   = gene.replace('/', '_')
    safe_cohort = cohort.replace('-', '_')
    for ext in ['png', 'pdf']:
        out_path = out_dir / f"KM_{safe_gene}_{safe_cohort}.{ext}"
        plt.savefig(out_path, dpi=150 if ext == 'png' else None, bbox_inches='tight')
    plt.close(fig)


def plot_forest_plot(df_res, out_dir):
    """Cox HR Forest plot."""
    df_plot = df_res[
        df_res['cox_hr_adj'].notna() &
        df_res['cox_hr_ci_low'].notna() &
        (df_res['cox_hr_ci_high'] < 20)
    ].copy().sort_values('logrank_pvalue')

    if len(df_plot) == 0:
        log.warning("Forest plot 데이터 없음 — 건너뜀")
        return

    df_plot = df_plot.head(25)
    fig, ax = plt.subplots(figsize=(9, max(4, len(df_plot) * 0.35 + 1)))

    y_pos = range(len(df_plot), 0, -1)
    for i, (_, row) in enumerate(df_plot.iterrows()):
        y    = list(y_pos)[i]
        hr   = row['cox_hr_adj']
        lo   = row['cox_hr_ci_low']
        hi   = row['cox_hr_ci_high']
        p    = row['logrank_pvalue']
        gene = row['gene']
        coh  = row['cohort']
        color = 'red' if p < 0.05 else 'steelblue'
        ax.plot([lo, hi], [y, y], color=color, lw=1.5)
        ax.plot(hr, y, 'o', color=color, ms=6, zorder=5)
        label = f"{gene} ({coh[:3]})"
        ax.text(-0.1, y, label, ha='right', va='center', fontsize=7.5,
                transform=ax.get_yaxis_transform())
        ax.text(1.01, y, f"p={p:.3f}", ha='left', va='center', fontsize=7,
                transform=ax.get_yaxis_transform())

    ax.axvline(1.0, color='black', linestyle='--', alpha=0.5, lw=1)
    ax.set_xlabel("Hazard Ratio (95% CI)", fontsize=11)
    ax.set_title("Cox PH — Top 200 miRNA Binding Site Mutations\n(IDH/age/gender adjusted)",
                 fontsize=11, fontweight='bold')
    ax.set_yticks([])
    ax.set_xlim(left=0.01)
    ax.set_xscale('log')
    plt.tight_layout()
    for ext in ['png', 'pdf']:
        plt.savefig(out_dir / f"forest_plot_top200.{ext}",
                    dpi=150 if ext == 'png' else None, bbox_inches='tight')
    plt.close(fig)
    log.info("  Forest plot 저장 완료")


def plot_mirna_coverage_heatmap(df_bs, mirna_keys, top_genes, out_dir):
    """유전자 × miRNA hit 히트맵 (상위 유전자들)."""
    if not top_genes or not mirna_keys:
        return

    gene_col = 'Hugo_Symbol' if 'Hugo_Symbol' in df_bs.columns else df_bs.columns[0]
    top_gene_list = top_genes[:30]

    # 각 (gene, mirna) 쌍의 변이 수 행렬
    hit_matrix = {}
    for gene in top_gene_list:
        hit_matrix[gene] = {}
        for mk in mirna_keys:
            hit_col = f'{mk}_hit'
            if hit_col in df_bs.columns:
                n = int(df_bs[(df_bs[gene_col] == gene) & (df_bs[hit_col] == True)].shape[0])
            else:
                n = 0
            if n > 0:
                hit_matrix[gene][mk] = n

    # 실제 hit 있는 miRNA만 컬럼으로 사용
    mirna_with_hits = sorted(set(
        mk for gene_hits in hit_matrix.values() for mk in gene_hits.keys()
    ))
    if not mirna_with_hits:
        return

    mat = np.zeros((len(top_gene_list), len(mirna_with_hits)))
    for i, gene in enumerate(top_gene_list):
        for j, mk in enumerate(mirna_with_hits):
            mat[i, j] = hit_matrix.get(gene, {}).get(mk, 0)

    fig, ax = plt.subplots(figsize=(max(8, len(mirna_with_hits) * 0.4 + 2),
                                    max(6, len(top_gene_list) * 0.3 + 1)))
    im = ax.imshow(mat, aspect='auto', cmap='YlOrRd')
    ax.set_xticks(range(len(mirna_with_hits)))
    ax.set_xticklabels(mirna_with_hits, rotation=90, fontsize=6)
    ax.set_yticks(range(len(top_gene_list)))
    ax.set_yticklabels(top_gene_list, fontsize=8)
    ax.set_title("Binding Site Mutation Coverage\n(Top Genes × miRNA)", fontsize=11)
    plt.colorbar(im, ax=ax, label='n mutations')
    plt.tight_layout()
    plt.savefig(out_dir / "mirna_coverage_heatmap.png", dpi=150, bbox_inches='tight')
    plt.close(fig)
    log.info("  miRNA coverage 히트맵 저장 완료")


# ══════════════════════════════════════════════
# main
# ══════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(description="Script 09: 확대 유전자 분석 + 생존 분석")
    parser.add_argument('--no-plots',   action='store_true', help='플롯 생성 건너뜀')
    parser.add_argument('--top-genes',  type=int, default=30, help='생존 분석 대상 최대 유전자 수')
    parser.add_argument('--min-mut',    type=int, default=3,  help='생존 분석 최소 변이 환자 수')
    parser.add_argument('--force',      action='store_true',  help='기존 결과 재실행')
    args = parser.parse_args()

    log.info("=" * 70)
    log.info("Script 09: Top 200 miRNA 확대 유전자 분석 + 생존 분석")
    log.info("=" * 70)

    # ── 데이터 로드 ──
    if not BS_MUTS_TOP200.exists():
        log.error(f"필요 파일 없음: {BS_MUTS_TOP200}")
        log.error("먼저 Script 08을 실행하세요.")
        return 1

    df_bs, df_db, mirna_keys, df_top200 = load_all_data()
    df_clin, df_idh = load_clinical_idh()

    # ── 유전자 집계 ──
    df_genes, n_gbm, n_lgg, n_total = aggregate_by_gene(df_bs, df_db, mirna_keys)

    # ── DS 계산 ──
    df_genes = calculate_ds_expanded(df_genes)

    # ── Fisher test ──
    df_genes = run_fisher_tests(df_genes, n_gbm, n_lgg)

    # ── 저장 ──
    df_genes.to_csv(OUT_DS_TSV, sep='\t', index=False)
    log.info(f"  DS 결과 저장: {OUT_DS_TSV} ({len(df_genes)}개 유전자)")

    # Priority genes
    df_pri = df_genes[df_genes['n_mut_total'] >= 2].sort_values(
        'derepression_score', ascending=False
    ).reset_index(drop=True)
    df_pri.to_csv(OUT_PRI_TSV, sep='\t', index=False)
    log.info(f"  우선순위 유전자 저장: {OUT_PRI_TSV} ({len(df_pri)}개)")

    # ── 생존 분석 ──
    if df_clin is not None:
        df_cand, analysis_config = select_survival_candidates(
            df_genes, top_n=args.top_genes, min_mut=args.min_mut
        )
        df_surv, km_store = run_survival_analyses(df_bs, df_clin, df_idh, analysis_config)
        if len(df_surv) > 0:
            df_surv.to_csv(OUT_SURV_TSV, sep='\t', index=False)
            log.info(f"  생존 분석 결과 저장: {OUT_SURV_TSV} ({len(df_surv)}건)")
        else:
            df_surv = pd.DataFrame()
    else:
        log.warning("임상 데이터 없음 — 생존 분석 건너뜀")
        df_surv = pd.DataFrame()
        km_store = {}

    # ── 시각화 ──
    if not args.no_plots:
        top_genes_list = df_genes.head(30)['gene'].tolist()

        # KM curves
        for (gene, cohort), km_data in km_store.items():
            row_res = df_surv[(df_surv['gene'] == gene) & (df_surv['cohort'] == cohort)]
            if row_res.empty:
                continue
            r = row_res.iloc[0]
            plot_km_curve(
                km_data, gene, cohort,
                int(r.get('n_mutated', 0)), int(r.get('n_wildtype', 0)),
                r.get('logrank_pvalue'), r.get('cox_hr_adj'),
                FIG_DIR,
            )
        log.info(f"  KM 곡선: {len(km_store)}개 저장")

        # Forest plot
        if len(df_surv) > 0:
            plot_forest_plot(df_surv, FIG_DIR)

        # miRNA coverage heatmap
        plot_mirna_coverage_heatmap(df_bs, mirna_keys, top_genes_list, FIG_DIR)

    # ── 최종 요약 출력 ──
    log.info("")
    log.info("=" * 70)
    log.info("Script 09 완료: 확대 분석 결과 요약")
    log.info("=" * 70)
    log.info(f"  분석 유전자 수: {len(df_genes)}개")
    log.info(f"  DS 상위 10개:")
    log.info(f"  {'유전자':<20} {'DS':>8} {'n_mut':>6} {'n_miRNA':>8} {'GBM%':>6} {'LGG%':>6}")
    log.info("  " + "-" * 60)
    for _, r in df_genes.head(10).iterrows():
        log.info(f"  {r['gene']:<20} {r['derepression_score']:8.2f} "
                 f"{r['n_mut_total']:6d} {r['n_targeting_mirnas']:8d} "
                 f"{r['rate_gbm']*100:6.1f} {r['rate_lgg']*100:6.1f}")

    if len(df_surv) > 0:
        n_sig = (df_surv['logrank_pvalue'] < 0.05).sum()
        n_fdr = (df_surv.get('logrank_qval_bh', pd.Series(1)) < 0.25).sum()
        log.info("")
        log.info(f"  생존 분석 결과: {len(df_surv)}건")
        log.info(f"  유의 (p<0.05):   {n_sig}건")
        log.info(f"  유의 (FDR<0.25): {n_fdr}건")

        sig_df = df_surv[df_surv['logrank_pvalue'] < 0.05].sort_values('logrank_pvalue')
        if len(sig_df) > 0:
            log.info("")
            log.info(f"  {'유전자':<22} {'코호트':<12} {'n_mut':>5} {'이벤트':>6} "
                     f"{'중앙OS(변이)':>12} {'중앙OS(WT)':>10} {'LR_p':>8}")
            log.info("  " + "-" * 80)
            for _, r in sig_df.iterrows():
                med_m = f"{r.get('median_os_mut_years','NR')}" if r.get('median_os_mut_years') else "NR"
                med_w = f"{r.get('median_os_wt_years','NR')}"  if r.get('median_os_wt_years')  else "NR"
                log.info(f"  {r['gene']:<22} {r['cohort']:<12} {r['n_mutated']:>5} "
                         f"{r['n_mut_events']:>6} {med_m:>12} {med_w:>10} "
                         f"{r['logrank_pvalue']:>8.4f} ★")

    # 기존 miR-424/503 분석 결과와 비교
    if PREV_DS_TSV.exists():
        df_prev = pd.read_csv(PREV_DS_TSV, sep='\t')
        prev_genes = set(df_prev['gene'])
        new_genes  = set(df_genes['gene']) - prev_genes
        log.info("")
        log.info(f"  기존 miR-424/503 분석 대비 신규 유전자: {len(new_genes)}개")
        if new_genes:
            new_top = df_genes[df_genes['gene'].isin(new_genes)].head(10)
            for _, r in new_top.iterrows():
                log.info(f"    ★ {r['gene']:<20} DS={r['derepression_score']:.2f}  "
                         f"n_mut={r['n_mut_total']}  miRNA={r['targeting_mirnas'][:50]}")

    log.info("")
    log.info(f"  출력 파일:")
    log.info(f"    {OUT_DS_TSV}")
    log.info(f"    {OUT_PRI_TSV}")
    if len(df_surv) > 0:
        log.info(f"    {OUT_SURV_TSV}")
    log.info(f"    {FIG_DIR}/")
    return 0


if __name__ == '__main__':
    sys.exit(main())
