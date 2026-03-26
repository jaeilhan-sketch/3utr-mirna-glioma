#!/usr/bin/env python3
"""
Phase 3: 유전자 수준 de-repression 후보 분석
============================================
Phase 2에서 생성된 binding site 변이 테이블을 분석하여:
1. 유전자별 변이 빈도 및 재발율 계산
2. De-repression score 계산 (미R-424/503 억압 해제 가능성)
3. GBM/LGG 차등 분석
4. 우선순위 유전자 목록 생성

입력:
  data/processed/glioma_binding_site_mutations.tsv
  data/binding_sites/binding_site_db_final.tsv
  data/binding_sites/gene_summary.tsv

출력:
  results/priority_genes_final.tsv
  results/derepression_score_all_genes.tsv
  results/GBM_priority_genes.tsv
  results/LGG_priority_genes.tsv
  results/gene_level_summary.tsv

사용법:
  /home/jaeil/miniforge3/envs/mirna_3utr/bin/python scripts/04_gene_level_analysis.py
"""

import sys
import logging
import argparse
import warnings
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings('ignore')

# ──────────────────────────────────────────────
# 경로 설정
# ──────────────────────────────────────────────
BASE = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers")

BINDING_SITE_MUTS    = BASE / "data/processed/glioma_binding_site_mutations.tsv"
ALL_3UTR_MUTS        = BASE / "data/processed/glioma_all_3utr_mutations.tsv"
BINDING_DB_TSV       = BASE / "data/binding_sites/binding_site_db_final.tsv"
GENE_SUMMARY_TSV     = BASE / "data/binding_sites/gene_summary.tsv"

RESULTS_DIR = BASE / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

LOGS_DIR = BASE / "logs"
LOGS_DIR.mkdir(parents=True, exist_ok=True)

# ──────────────────────────────────────────────
# 로깅
# ──────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / "phase3_gene_analysis.log"),
        logging.StreamHandler()
    ]
)
log = logging.getLogger(__name__)

# ──────────────────────────────────────────────
# 샘플 수 (전체 코호트 크기: 변이율 계산용)
# ──────────────────────────────────────────────
# GDC에서 확인된 실제 사례 수 (Phase 2에서 다운로드한 파일 기준)
# WXS MAF: GBM ~464, LGG ~530 (모두 완료 시)
# WGS VCF: GBM ~202, LGG ~269 (모두 완료 시)
N_CASES_EXPECTED = {
    'TCGA-GBM': {'wxs': 464, 'wgs': 202, 'total': 617},
    'TCGA-LGG': {'wxs': 530, 'wgs': 269, 'total': 516},
}

# De-repression score 가중치
# Tier1 (8mer/7mer-m8): 가장 강한 억압 → 변이 시 가장 큰 효과
TIER_WEIGHT = {'Tier1': 3.0, 'Tier2': 2.0, 'Tier3': 1.0}
SITE_TYPE_WEIGHT = {'8mer': 1.5, '7mer-m8': 1.2, '7mer-A1': 1.0, '6mer': 0.7}


# ──────────────────────────────────────────────
# 데이터 로드
# ──────────────────────────────────────────────
def load_data():
    """Phase 2 결과 및 binding site DB 로드"""
    log.info("데이터 로드 중...")

    # Binding site 변이
    if not BINDING_SITE_MUTS.exists():
        log.error(f"입력 파일 없음: {BINDING_SITE_MUTS}")
        log.error("먼저 03_process_tcga_maf.py를 실행하세요.")
        sys.exit(1)

    df_bs_muts = pd.read_csv(BINDING_SITE_MUTS, sep='\t', low_memory=False)
    log.info(f"  Binding site 변이: {len(df_bs_muts):,}개")

    # 전체 3'UTR 변이 (분모 계산용)
    df_all_muts = pd.DataFrame()
    if ALL_3UTR_MUTS.exists():
        df_all_muts = pd.read_csv(ALL_3UTR_MUTS, sep='\t', low_memory=False)
        log.info(f"  전체 3'UTR 변이: {len(df_all_muts):,}개")

    # Binding site DB
    df_binding_db = pd.read_csv(BINDING_DB_TSV, sep='\t')
    log.info(f"  Binding site DB: {len(df_binding_db):,}개")

    # Gene summary
    df_gene_summary = pd.DataFrame()
    if GENE_SUMMARY_TSV.exists():
        df_gene_summary = pd.read_csv(GENE_SUMMARY_TSV, sep='\t')
        log.info(f"  Gene summary: {len(df_gene_summary):,}개 유전자")

    return df_bs_muts, df_all_muts, df_binding_db, df_gene_summary


# ──────────────────────────────────────────────
# 실제 샘플 수 계산
# ──────────────────────────────────────────────
def get_actual_sample_counts(df_all_muts, df_bs_muts):
    """실제 처리된 샘플 수 계산"""
    sample_counts = {'TCGA-GBM': 0, 'TCGA-LGG': 0}
    for df in [df_all_muts, df_bs_muts]:
        if df.empty or 'project_id' not in df.columns:
            continue
        tsb_col = 'Tumor_Sample_Barcode' if 'Tumor_Sample_Barcode' in df.columns else None
        if tsb_col:
            for proj in ['TCGA-GBM', 'TCGA-LGG']:
                n = df[df['project_id']==proj][tsb_col].nunique()
                sample_counts[proj] = max(sample_counts[proj], n)
        elif 'source_file' in df.columns:
            for proj in ['TCGA-GBM', 'TCGA-LGG']:
                n = df[df['project_id']==proj]['source_file'].nunique()
                sample_counts[proj] = max(sample_counts[proj], n)
    log.info(f"  실제 처리된 샘플 수: GBM={sample_counts['TCGA-GBM']}, LGG={sample_counts['TCGA-LGG']}")
    return sample_counts


# ──────────────────────────────────────────────
# 유전자 수준 변이 빈도 집계
# ──────────────────────────────────────────────
def aggregate_by_gene(df_bs_muts, sample_counts):
    """
    binding site 변이를 유전자별로 집계
    - n_samples_mutated: 해당 유전자의 binding site에 변이가 있는 환자 수
    - mutation_rate: 변이 환자 / 전체 환자
    - mirna_targets: miR-424, miR-503 또는 양쪽
    """
    if df_bs_muts.empty:
        log.warning("Binding site 변이 데이터 없음 - 빈 DataFrame 반환")
        return pd.DataFrame()

    # 유전자 컬럼 통일
    gene_col = 'Hugo_Symbol' if 'Hugo_Symbol' in df_bs_muts.columns else 'gene'
    if gene_col not in df_bs_muts.columns:
        log.error(f"유전자 컬럼({gene_col})이 없습니다. 컬럼: {list(df_bs_muts.columns[:10])}")
        return pd.DataFrame()

    # sample ID 컬럼
    sample_col = None
    for col in ['Tumor_Sample_Barcode', 'case_id', 'source_file']:
        if col in df_bs_muts.columns:
            sample_col = col
            break

    log.info(f"유전자별 집계 (gene_col={gene_col}, sample_col={sample_col})...")

    records = []
    for gene, grp in df_bs_muts.groupby(gene_col):
        if pd.isna(gene) or gene == '':
            continue

        rec = {'gene': gene}

        # 전체 (GBM + LGG 합산)
        if sample_col:
            n_samples = grp[sample_col].nunique()
        else:
            n_samples = len(grp)

        n_total = sum(sample_counts.values()) or 1
        rec['n_mut_total'] = n_samples
        rec['rate_total'] = n_samples / n_total
        rec['n_variants_total'] = len(grp)

        # 프로젝트별
        for proj in ['TCGA-GBM', 'TCGA-LGG']:
            g_proj = grp[grp['project_id'] == proj] if 'project_id' in grp.columns else grp
            if sample_col:
                n_proj = g_proj[sample_col].nunique()
            else:
                n_proj = len(g_proj)
            n_proj_total = sample_counts.get(proj, 1) or 1
            label = 'gbm' if proj == 'TCGA-GBM' else 'lgg'
            rec[f'n_mut_{label}'] = n_proj
            rec[f'rate_{label}'] = n_proj / n_proj_total
            rec[f'n_variants_{label}'] = len(g_proj)

        # miRNA 타겟 분류
        has_424 = grp['mir424_hit'].any() if 'mir424_hit' in grp.columns else False
        has_503 = grp['mir503_hit'].any() if 'mir503_hit' in grp.columns else False
        if has_424 and has_503:
            rec['mirna_target'] = 'both'
        elif has_424:
            rec['mirna_target'] = 'miR-424'
        elif has_503:
            rec['mirna_target'] = 'miR-503'
        else:
            rec['mirna_target'] = 'unknown'

        # 최우선 site_type (가장 강한 binding site)
        for mirna_label in ['mir424', 'mir503']:
            col_st = f'{mirna_label}_site_type'
            col_tier = f'{mirna_label}_tier'
            col_score = f'{mirna_label}_ts_score'
            if col_st in grp.columns:
                types = grp[col_st].dropna().value_counts()
                rec[f'{mirna_label}_best_site_type'] = types.index[0] if len(types) > 0 else ''
            if col_tier in grp.columns:
                tiers = grp[col_tier].dropna().value_counts()
                rec[f'{mirna_label}_best_tier'] = tiers.index[0] if len(tiers) > 0 else ''
            if col_score in grp.columns:
                scores = pd.to_numeric(grp[col_score], errors='coerce').dropna()
                rec[f'{mirna_label}_mean_ts_score'] = scores.mean() if len(scores) > 0 else None

        # VAF 통계
        if 'tumor_vaf' in grp.columns:
            vafs = pd.to_numeric(grp['tumor_vaf'], errors='coerce').dropna()
            rec['mean_tumor_vaf'] = vafs.mean() if len(vafs) > 0 else None
            rec['max_tumor_vaf'] = vafs.max() if len(vafs) > 0 else None

        # Variant type 분포
        if 'Variant_Type' in grp.columns:
            vt = grp['Variant_Type'].value_counts()
            rec['snp_count'] = vt.get('SNP', 0)
            rec['indel_count'] = vt.get('DEL', 0) + vt.get('INS', 0)

        records.append(rec)

    df_gene = pd.DataFrame(records)
    log.info(f"  집계 완료: {len(df_gene):,}개 유전자")
    return df_gene


# ──────────────────────────────────────────────
# De-repression Score 계산
# ──────────────────────────────────────────────
def calculate_derepression_score(df_gene, df_binding_db):
    """
    De-repression Score (DS) 계산:
    DS = mutation_rate × tier_weight × site_type_weight × |context_score|

    높은 DS = 더 많은 환자에서, 더 강한 binding site에 변이 → 더 높은 de-repression 가능성
    """
    log.info("De-repression Score 계산 중...")

    if df_gene.empty:
        return df_gene

    # Binding DB에서 유전자별 최강 binding site 정보 추출
    gene_bs_info = {}
    for gene, grp in df_binding_db.groupby('gene'):
        # 최강 site: tier 가장 낮은 (1 = 가장 강함), context_score 가장 낮은 (음수 = 억압 강함)
        best_idx = grp['tier'].idxmin() if 'tier' in grp.columns else grp.index[0]
        best_row = grp.loc[best_idx]
        # context_score: NaN / 빈 문자열인 경우 기본값 -0.1 사용
        ctx_raw = best_row.get('context_score')
        try:
            ctx_val = float(ctx_raw)
            if pd.isna(ctx_val) or ctx_val == 0:
                ctx_val = -0.1
        except (TypeError, ValueError):
            ctx_val = -0.1
        gene_bs_info[gene] = {
            'best_tier': int(best_row.get('tier', 3)),
            'best_site_type': str(best_row.get('site_type', '7mer-A1')),
            'best_context_score': ctx_val,
            'n_binding_sites': len(grp),
            'is_dual_target': bool(best_row.get('is_dual_target', False)),
        }

    # DS 계산
    ds_list = []
    for _, row in df_gene.iterrows():
        gene = row['gene']
        bs_info = gene_bs_info.get(gene, {
            'best_tier': 2, 'best_site_type': '7mer-A1',
            'best_context_score': -0.1, 'n_binding_sites': 1, 'is_dual_target': False
        })

        # 변이율 (분자)
        mut_rate = float(row.get('rate_total', 0) or 0)

        # Tier 가중치
        tier_w = TIER_WEIGHT.get(f"Tier{bs_info['best_tier']}", 1.0)

        # Site type 가중치
        st_w = SITE_TYPE_WEIGHT.get(bs_info['best_site_type'], 1.0)

        # Context score 크기 (억압 강도: 더 음수 = 더 강한 억압)
        # NaN 안전 처리: best_context_score가 NaN이면 기본값 0.1 사용
        ctx_raw_val = bs_info['best_context_score']
        try:
            ctx_score = abs(float(ctx_raw_val))
            if pd.isna(ctx_score) or ctx_score == 0:
                ctx_score = 0.1
        except (TypeError, ValueError):
            ctx_score = 0.1

        # 듀얼 타겟 보너스 (두 miRNA 모두의 타겟 → 더 강한 억압)
        dual_bonus = 1.5 if bs_info['is_dual_target'] and row.get('mirna_target') == 'both' else 1.0

        # Multi-binding-site 보너스 (binding site가 많을수록 더 강한 억압)
        n_sites = int(bs_info['n_binding_sites'])
        site_bonus = 1.0 + 0.1 * min(n_sites - 1, 5)  # 최대 1.5배

        # De-repression Score
        ds = mut_rate * tier_w * st_w * ctx_score * dual_bonus * site_bonus

        ds_list.append({
            'gene': gene,
            'derepression_score': round(ds * 1000, 4),  # 읽기 쉽게 1000배
            'mut_rate': round(mut_rate, 5),
            'tier_weight': tier_w,
            'site_type_weight': st_w,
            'context_score_abs': round(ctx_score, 3),
            'dual_bonus': dual_bonus,
            'site_bonus': round(site_bonus, 2),
            'n_binding_sites': n_sites,
            'is_dual_target': bs_info['is_dual_target'],
        })

    df_ds = pd.DataFrame(ds_list)
    if df_ds.empty:
        return df_gene

    # 유전자 집계 테이블과 merge
    df_result = df_gene.merge(df_ds, on='gene', how='left')

    # 순위 정렬
    df_result = df_result.sort_values('derepression_score', ascending=False)
    df_result['rank_overall'] = range(1, len(df_result) + 1)

    # GBM 특이적 순위
    r_gbm = df_result['rate_gbm'] if 'rate_gbm' in df_result.columns else pd.Series(0, index=df_result.index)
    r_lgg = df_result['rate_lgg'] if 'rate_lgg' in df_result.columns else pd.Series(0, index=df_result.index)
    tw  = df_result['tier_weight'] if 'tier_weight' in df_result.columns else pd.Series(1, index=df_result.index)
    sw  = df_result['site_type_weight'] if 'site_type_weight' in df_result.columns else pd.Series(1, index=df_result.index)
    cs  = df_result['context_score_abs'] if 'context_score_abs' in df_result.columns else pd.Series(0.1, index=df_result.index)

    df_result['ds_gbm'] = (r_gbm.fillna(0) * tw.fillna(1) * sw.fillna(1) * cs.fillna(0.1) * 1000).round(4)
    df_result['ds_lgg'] = (r_lgg.fillna(0) * tw.fillna(1) * sw.fillna(1) * cs.fillna(0.1) * 1000).round(4)

    df_result['rank_gbm'] = df_result['ds_gbm'].fillna(0).rank(ascending=False, method='min').astype('Int64')
    df_result['rank_lgg'] = df_result['ds_lgg'].fillna(0).rank(ascending=False, method='min').astype('Int64')

    log.info(f"  DS 계산 완료: {len(df_result):,}개 유전자")
    return df_result


# ──────────────────────────────────────────────
# 우선순위 유전자 필터링
# ──────────────────────────────────────────────
def get_priority_genes(df_scored, min_mut_rate=0.01, min_ds=0.0, top_n=100,
                       mandatory_genes=None):
    """
    우선순위 유전자 선별 기준:
    1. 전체 코호트의 최소 min_mut_rate에서 변이 발생
    2. Derepression Score 내림차순
    3. Tier1 또는 Tier2 binding site 내 변이
    4. mandatory_genes: 변이 없어도 항상 포함 (PLAGL1, LRRC58 등 관심 유전자)
    """
    if df_scored.empty:
        return pd.DataFrame()

    mandatory_genes = mandatory_genes or []
    df_priority = df_scored.copy()

    # 관심 유전자 분리 (필터에서 제외)
    mandatory_mask = df_priority['gene'].isin(mandatory_genes) if 'gene' in df_priority.columns else pd.Series(False, index=df_priority.index)
    df_mandatory = df_priority[mandatory_mask].copy()
    df_rest = df_priority[~mandatory_mask].copy()

    # 일반 필터링 적용
    rate_col = 'rate_total' if 'rate_total' in df_rest.columns else None
    ds_col = 'derepression_score' if 'derepression_score' in df_rest.columns else None

    if rate_col:
        df_rest = df_rest[df_rest[rate_col] >= min_mut_rate]

    # Tier1/2 우선
    tier_cols = [c for c in df_rest.columns if 'tier' in c.lower() and 'best' in c.lower()]
    if tier_cols:
        high_tier_mask = pd.Series(False, index=df_rest.index)
        for col in tier_cols:
            high_tier_mask = high_tier_mask | df_rest[col].isin(['Tier1', 'Tier2', '1', '2'])
        df_rest = df_rest[high_tier_mask]

    if ds_col:
        df_rest = df_rest.sort_values(ds_col, ascending=False)

    df_rest = df_rest.head(top_n)

    # 관심 유전자 표시
    df_mandatory['is_gene_of_interest'] = True
    df_rest['is_gene_of_interest'] = False

    # 통합 (관심 유전자를 앞에)
    df_result = pd.concat([df_mandatory, df_rest], ignore_index=True)
    df_result = df_result.drop_duplicates(subset=['gene'] if 'gene' in df_result.columns else None)

    log.info(f"  우선순위 유전자: {len(df_result):,}개 "
             f"(관심 유전자 {len(df_mandatory)}개 포함, min_rate={min_mut_rate}, top={top_n})")
    return df_result


def ensure_genes_of_interest(df_gene, df_binding_db, genes_of_interest, df_all_muts, sample_counts):
    """
    관심 유전자를 집계 테이블에 강제 포함
    변이가 없는 경우에도 binding site 정보와 함께 표시
    """
    if not genes_of_interest:
        return df_gene

    existing_genes = set(df_gene['gene'].values) if not df_gene.empty and 'gene' in df_gene.columns else set()
    missing_genes = [g for g in genes_of_interest if g not in existing_genes]

    if not missing_genes:
        log.info(f"관심 유전자 모두 이미 집계에 포함됨: {genes_of_interest}")
        return df_gene

    log.info(f"관심 유전자 강제 추가 (변이 없음): {missing_genes}")

    n_total = max(sum(sample_counts.values()), 1)

    new_records = []
    for gene in missing_genes:
        # binding site 정보
        bs_rows = df_binding_db[df_binding_db['gene'] == gene] if not df_binding_db.empty else pd.DataFrame()

        # 전체 3'UTR 변이 확인 (binding site 밖)
        n_all_3utr = 0
        gene_col_all = 'Hugo_Symbol' if 'Hugo_Symbol' in df_all_muts.columns else 'gene'
        if not df_all_muts.empty and gene_col_all in df_all_muts.columns:
            n_all_3utr = (df_all_muts[gene_col_all] == gene).sum()

        # miRNA 타겟 분류
        has_424 = not bs_rows[bs_rows['mirna'].str.contains('424', na=False)].empty if not bs_rows.empty else False
        has_503 = not bs_rows[bs_rows['mirna'].str.contains('503', na=False)].empty if not bs_rows.empty else False
        mirna_target = 'both' if (has_424 and has_503) else ('miR-424' if has_424 else ('miR-503' if has_503 else 'unknown'))

        # 최강 binding site 정보
        best_site_type_424 = best_site_type_503 = best_tier_424 = best_tier_503 = ''
        if not bs_rows.empty:
            for mirna_kw, prefix in [('424', 'mir424'), ('503', 'mir503')]:
                sub = bs_rows[bs_rows['mirna'].str.contains(mirna_kw, na=False)]
                if not sub.empty:
                    best_row = sub.loc[sub['tier'].idxmin()]
                    if prefix == 'mir424':
                        best_site_type_424 = str(best_row['site_type'])
                        best_tier_424 = f"Tier{int(best_row['tier'])}"
                    else:
                        best_site_type_503 = str(best_row['site_type'])
                        best_tier_503 = f"Tier{int(best_row['tier'])}"

        rec = {
            'gene': gene,
            'n_mut_total': 0,
            'rate_total': 0.0,
            'n_variants_total': 0,
            'n_mut_gbm': 0, 'rate_gbm': 0.0, 'n_variants_gbm': 0,
            'n_mut_lgg': 0, 'rate_lgg': 0.0, 'n_variants_lgg': 0,
            'mirna_target': mirna_target,
            'mir424_best_site_type': best_site_type_424,
            'mir424_best_tier': best_tier_424,
            'mir503_best_site_type': best_site_type_503,
            'mir503_best_tier': best_tier_503,
            'n_3utr_variants_total': n_all_3utr,  # binding site 밖 3'UTR 변이
            'note': f'관심 유전자 (binding site 내 변이 없음, 전체 3UTR 변이: {n_all_3utr}개)',
        }
        new_records.append(rec)
        log.info(f"  {gene}: binding site 변이 0개, 전체 3'UTR 변이 {n_all_3utr}개, "
                 f"miRNA: {mirna_target}, best site: {best_site_type_424}/{best_site_type_503}")

    df_new = pd.DataFrame(new_records)
    if df_gene.empty:
        return df_new
    return pd.concat([df_gene, df_new], ignore_index=True)


# ──────────────────────────────────────────────
# 통계 검정 (GBM vs LGG 차등 분석)
# ──────────────────────────────────────────────
def compare_gbm_lgg(df_bs_muts, df_gene_agg, sample_counts):
    """
    Fisher's exact test: GBM vs LGG에서 각 유전자의 변이율 차이 검정
    """
    if df_bs_muts.empty or df_gene_agg.empty:
        return df_gene_agg

    log.info("GBM vs LGG 비교 검정 (Fisher's exact test)...")

    gene_col = 'Hugo_Symbol' if 'Hugo_Symbol' in df_bs_muts.columns else 'gene'
    sample_col = None
    for col in ['Tumor_Sample_Barcode', 'case_id', 'source_file']:
        if col in df_bs_muts.columns:
            sample_col = col
            break

    n_gbm = sample_counts.get('TCGA-GBM', 1) or 1
    n_lgg = sample_counts.get('TCGA-LGG', 1) or 1

    pvals = []
    for _, row in df_gene_agg.iterrows():
        gene = row['gene']
        gene_muts = df_bs_muts[df_bs_muts[gene_col] == gene] if gene_col in df_bs_muts.columns else pd.DataFrame()

        if gene_muts.empty or sample_col is None:
            pvals.append(1.0)
            continue

        n_gbm_mut = gene_muts[gene_muts['project_id']=='TCGA-GBM'][sample_col].nunique()
        n_lgg_mut = gene_muts[gene_muts['project_id']=='TCGA-LGG'][sample_col].nunique()

        # 2x2 contingency table: [mutated, not mutated] × [GBM, LGG]
        contingency = [
            [n_gbm_mut, n_gbm - n_gbm_mut],
            [n_lgg_mut, n_lgg - n_lgg_mut],
        ]
        # 음수 방지
        contingency = [[max(0, v) for v in row_] for row_ in contingency]

        try:
            _, pval = stats.fisher_exact(contingency)
        except Exception:
            pval = 1.0

        pvals.append(pval)

    df_gene_agg['fisher_pval'] = pvals

    # Benjamini-Hochberg 보정
    from scipy.stats import false_discovery_control
    if len(pvals) > 0:
        try:
            adj_pvals = false_discovery_control(pvals, method='bh')
        except Exception:
            # 구버전 scipy fallback
            sorted_pvals = sorted(enumerate(pvals), key=lambda x: x[1])
            n = len(pvals)
            adj = [1.0] * n
            for rank, (idx, p) in enumerate(sorted_pvals, 1):
                adj[idx] = min(1.0, p * n / rank)
            # 단조 증가 보장
            cummin = 1.0
            for idx, _ in reversed(sorted_pvals):
                adj[idx] = min(adj[idx], cummin)
                cummin = adj[idx]
            adj_pvals = adj

        df_gene_agg['fisher_qval'] = adj_pvals
        df_gene_agg['gbm_enriched'] = (
            (df_gene_agg.get('rate_gbm', pd.Series(0)) >
             df_gene_agg.get('rate_lgg', pd.Series(0))) &
            (df_gene_agg['fisher_pval'] < 0.05)
        )
        df_gene_agg['lgg_enriched'] = (
            (df_gene_agg.get('rate_lgg', pd.Series(0)) >
             df_gene_agg.get('rate_gbm', pd.Series(0))) &
            (df_gene_agg['fisher_pval'] < 0.05)
        )

    sig_gbm = (df_gene_agg.get('gbm_enriched', pd.Series(False))).sum()
    sig_lgg = (df_gene_agg.get('lgg_enriched', pd.Series(False))).sum()
    log.info(f"  GBM 특이적 유전자: {sig_gbm}개, LGG 특이적 유전자: {sig_lgg}개 (p<0.05)")

    return df_gene_agg


# ──────────────────────────────────────────────
# 최종 결과 저장
# ──────────────────────────────────────────────
def save_results(df_scored, df_priority):
    """결과 파일 저장"""
    log.info("결과 저장 중...")

    # 전체 scored 결과
    all_out = RESULTS_DIR / "derepression_score_all_genes.tsv"
    df_scored.to_csv(all_out, sep='\t', index=False)
    log.info(f"  전체 유전자 DS: {all_out} ({len(df_scored)}개)")

    # 우선순위 유전자
    priority_out = RESULTS_DIR / "priority_genes_final.tsv"
    df_priority.to_csv(priority_out, sep='\t', index=False)
    log.info(f"  우선순위 유전자: {priority_out} ({len(df_priority)}개)")

    # GBM/LGG 특이 유전자
    for label, ds_col, enrich_col in [
        ('GBM', 'ds_gbm', 'gbm_enriched'),
        ('LGG', 'ds_lgg', 'lgg_enriched'),
    ]:
        df_sub = df_scored.copy()
        if enrich_col in df_sub.columns:
            df_sub = df_sub[df_sub[enrich_col] == True]
        if ds_col in df_sub.columns:
            df_sub = df_sub.sort_values(ds_col, ascending=False)
        out_path = RESULTS_DIR / f"{label}_priority_genes.tsv"
        df_sub.head(50).to_csv(out_path, sep='\t', index=False)
        log.info(f"  {label} 특이 유전자: {out_path} ({len(df_sub)}개)")


# ──────────────────────────────────────────────
# 결과 요약 출력
# ──────────────────────────────────────────────
def print_final_summary(df_priority, df_scored):
    """최종 결과 요약"""
    print("\n" + "=" * 70)
    print("Phase 3: De-repression 후보 유전자 분석 결과")
    print("=" * 70)

    if not df_scored.empty:
        print(f"\n[전체 유전자 분석]")
        print(f"  분석된 유전자 수: {len(df_scored):,}개")
        ds_col = 'derepression_score' if 'derepression_score' in df_scored.columns else None
        if ds_col:
            print(f"  De-repression Score (DS) 분포:")
            print(f"    Max: {df_scored[ds_col].max():.4f}")
            print(f"    Median: {df_scored[ds_col].median():.4f}")

    if not df_priority.empty:
        print(f"\n[우선순위 유전자 Top 20]")
        print(f"{'순위':>4} {'유전자':>12} {'DS':>8} {'전체 변이율':>12} {'GBM%':>8} {'LGG%':>8} {'miRNA':>12}")
        print("-" * 70)

        ds_col = 'derepression_score' if 'derepression_score' in df_priority.columns else None
        rate_col = 'rate_total' if 'rate_total' in df_priority.columns else None
        rate_gbm = 'rate_gbm' if 'rate_gbm' in df_priority.columns else None
        rate_lgg = 'rate_lgg' if 'rate_lgg' in df_priority.columns else None
        mirna_col = 'mirna_target' if 'mirna_target' in df_priority.columns else None

        for i, (_, row) in enumerate(df_priority.head(20).iterrows(), 1):
            gene = row.get('gene', '')
            ds = row[ds_col] if ds_col else 0
            rate = row[rate_col]*100 if rate_col else 0
            r_gbm = row[rate_gbm]*100 if rate_gbm else 0
            r_lgg = row[rate_lgg]*100 if rate_lgg else 0
            mirna = row[mirna_col] if mirna_col else ''
            print(f"  {i:>3}. {gene:>12}  {ds:>7.3f}  {rate:>11.2f}%  {r_gbm:>7.1f}%  {r_lgg:>7.1f}%  {mirna:>12}")

    print("\n" + "=" * 70)
    print(f"결과 저장 위치: {RESULTS_DIR}")
    print("=" * 70)


# ──────────────────────────────────────────────
# 메인
# ──────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(description='Phase 3 Gene-level De-repression Analysis')
    parser.add_argument('--min-rate', type=float, default=0.0,
                        help='최소 변이율 (기본값: 0.0 = 모든 binding site 변이 포함)')
    parser.add_argument('--top-n', type=int, default=100,
                        help='상위 N개 유전자 출력 (기본값: 100)')
    parser.add_argument('--genes-of-interest', nargs='+',
                        default=['PLAGL1', 'LRRC58'],
                        help='항상 포함할 관심 유전자 목록 (기본: PLAGL1 LRRC58)')
    args = parser.parse_args()

    log.info("Phase 3 시작: De-repression 후보 유전자 분석")
    log.info(f"관심 유전자 (항상 포함): {args.genes_of_interest}")

    # 1. 데이터 로드
    df_bs_muts, df_all_muts, df_binding_db, df_gene_summary = load_data()

    # 2. 실제 샘플 수
    sample_counts = get_actual_sample_counts(df_all_muts, df_bs_muts)

    # 3. 유전자별 집계
    df_gene = aggregate_by_gene(df_bs_muts, sample_counts)

    # 4. 관심 유전자 강제 포함 (변이 없어도)
    df_gene = ensure_genes_of_interest(df_gene, df_binding_db, args.genes_of_interest,
                                       df_all_muts, sample_counts)

    if df_gene.empty:
        log.warning("분석할 데이터가 없습니다. Phase 2를 먼저 완료하세요.")
        sys.exit(0)

    # 5. De-repression Score 계산
    df_scored = calculate_derepression_score(df_gene, df_binding_db)

    # 6. GBM vs LGG 비교 검정
    df_scored = compare_gbm_lgg(df_bs_muts, df_scored, sample_counts)

    # 7. 우선순위 유전자 선별
    df_priority = get_priority_genes(df_scored, min_mut_rate=args.min_rate, top_n=args.top_n,
                                     mandatory_genes=args.genes_of_interest)

    # 8. 결과 저장
    save_results(df_scored, df_priority)

    # 9. 요약 출력
    print_final_summary(df_priority, df_scored)

    log.info("Phase 3 완료!")
    return 0


if __name__ == '__main__':
    sys.exit(main())
