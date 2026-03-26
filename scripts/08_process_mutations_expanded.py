#!/usr/bin/env python3
"""
Script 08: 확대 DB 기반 변이 재분류 (N miRNA 지원)
===================================================
기존 처리된 3'UTR 변이 (glioma_all_3utr_mutations.tsv, ~196K변이)에
확대 binding site DB (top 200 miRNA)를 적용하여 binding site hit을 재분류.

WXS/WGS 전체를 다시 처리하지 않고 기존 결과를 재사용 (속도 최적화).
통합 BED 1회 bedtools intersect → N개 miRNA hit 컬럼 동적 생성.

입력:
  data/processed/glioma_all_3utr_mutations.tsv        (기존 Phase 2 결과)
  data/binding_sites/expanded/all_top200_mirna_hg38.bed
  data/binding_sites/expanded/binding_site_db_top200.tsv

출력:
  data/processed/glioma_binding_site_mutations_top200.tsv
  data/processed/glioma_bs_summary_by_mirna.tsv

사용법:
  python scripts/08_process_mutations_expanded.py
  python scripts/08_process_mutations_expanded.py --filter-dbsnp
"""

import os
import sys
import logging
import argparse
import warnings
import subprocess
import tempfile
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

# ──────────────────────────────────────────────
# 경로 설정
# ──────────────────────────────────────────────
BASE           = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers")
BEDTOOLS       = "/home/jaeil/miniforge3/envs/mirna_3utr/bin/bedtools"

ALL_3UTR_MUTS  = BASE / "data/processed/glioma_all_3utr_mutations.tsv"
UNIFIED_BED    = BASE / "data/binding_sites/expanded/all_top200_mirna_hg38.bed"
EXPANDED_DB    = BASE / "data/binding_sites/expanded/binding_site_db_top200.tsv"
PROCESSED_DIR  = BASE / "data/processed"
LOGS_DIR       = BASE / "logs"

OUT_BS_MUTS    = PROCESSED_DIR / "glioma_binding_site_mutations_top200.tsv"
OUT_SUMMARY    = PROCESSED_DIR / "glioma_bs_summary_by_mirna.tsv"

TIER_WEIGHT      = {"Tier1": 3.0, "Tier2": 2.0, "Tier3": 1.0}
SITE_TYPE_WEIGHT = {"8mer": 1.5, "7mer-m8": 1.2, "7mer-A1": 1.0, "6mer": 0.7}

# ──────────────────────────────────────────────
# 로깅
# ──────────────────────────────────────────────
LOGS_DIR.mkdir(parents=True, exist_ok=True)
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / "script08_process_mutations_expanded.log"),
        logging.StreamHandler(),
    ]
)
log = logging.getLogger(__name__)


# ══════════════════════════════════════════════
# 1. 입력 데이터 검증
# ══════════════════════════════════════════════
def check_inputs():
    missing = []
    for f, name in [
        (ALL_3UTR_MUTS, "전체 3'UTR 변이"),
        (UNIFIED_BED,   "통합 BED"),
        (EXPANDED_DB,   "확대 DB TSV"),
    ]:
        if not f.exists():
            missing.append(f"{name}: {f}")
    if missing:
        for m in missing:
            log.error(f"필요 파일 없음: {m}")
        if not ALL_3UTR_MUTS.exists():
            log.error("먼저 Phase 2를 실행하세요: python scripts/03_process_tcga_maf.py")
        if not UNIFIED_BED.exists():
            log.error("먼저 Script 07을 실행하세요: python scripts/07_build_expanded_binding_site_db.py")
        sys.exit(1)


# ══════════════════════════════════════════════
# 2. 3'UTR 변이 로드
# ══════════════════════════════════════════════
def load_3utr_mutations(filter_dbsnp=False):
    """기존 glioma_all_3utr_mutations.tsv 로드."""
    log.info(f"3'UTR 변이 로드 중: {ALL_3UTR_MUTS}")
    df = pd.read_csv(ALL_3UTR_MUTS, sep='\t', low_memory=False)
    log.info(f"  로드된 변이: {len(df):,}개")

    # dbSNP 필터링 (선택적)
    if filter_dbsnp:
        before = len(df)
        mask_dbsnp = df['dbSNP_RS'].notna() & (df['dbSNP_RS'] != '') & (df['dbSNP_RS'] != 'None')
        df = df[~mask_dbsnp].copy()
        log.info(f"  dbSNP 제거: {before - len(df):,}개 → 남은 변이: {len(df):,}개")

    # BED 형식 필요 컬럼 확인
    req_cols = ['Chromosome', 'Start_Position', 'End_Position']
    missing = [c for c in req_cols if c not in df.columns]
    if missing:
        log.error(f"필요 컬럼 없음: {missing}")
        sys.exit(1)

    df['Chromosome'] = df['Chromosome'].astype(str)
    # chr 접두사 정규화
    df['Chromosome'] = df['Chromosome'].apply(
        lambda x: x if x.startswith('chr') else f'chr{x}'
    )

    # BED 0-based start (MAF는 1-based)
    df['bed_start_0'] = df['Start_Position'].astype(int) - 1
    df['bed_end_0']   = df['End_Position'].astype(int)

    # 고유 인덱스 부여
    df = df.reset_index(drop=True)
    df['_mut_idx'] = df.index

    return df


# ══════════════════════════════════════════════
# 3. Bedtools intersect: 통합 BED와 1회 교차
# ══════════════════════════════════════════════
def run_bedtools_intersect(df_muts, unified_bed):
    """
    통합 BED (all_top200_mirna_hg38.bed, col4=GENE:FAMILY:MIRNA_KEY)와
    변이 BED를 1회 bedtools intersect 실행.

    반환: dict {mut_idx → list of (gene, ts_family, mirna_key, ts_score, strand, col4)}
    """
    log.info(f"bedtools intersect 실행 중 (통합 BED: {unified_bed.name})...")

    with tempfile.NamedTemporaryFile(mode='w', suffix='.bed',
                                     delete=False, dir='/tmp') as tmp_q:
        for _, row in df_muts.iterrows():
            tmp_q.write(
                f"{row['Chromosome']}\t{row['bed_start_0']}\t"
                f"{row['bed_end_0']}\t{row['_mut_idx']}\n"
            )
        tmp_q_path = tmp_q.name

    try:
        cmd = [
            BEDTOOLS, 'intersect',
            '-a', tmp_q_path,
            '-b', str(unified_bed),
            '-wa', '-wb',
        ]
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if result.returncode != 0:
            log.error(f"bedtools 오류: {result.stderr[:500]}")
            sys.exit(1)

        # 결과 파싱: A 컬럼 4개 + B 컬럼 6개 (chrom,start,end,col4,score,strand)
        hits = defaultdict(list)  # mut_idx → [hit_info, ...]
        n_hits = 0
        for line in result.stdout.strip().split('\n'):
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 8:
                continue
            mut_idx  = int(parts[3])
            # B 컬럼: parts[4]=chrom, parts[5]=start, parts[6]=end, parts[7]=col4, parts[8]=score, parts[9]=strand
            if len(parts) < 8:
                continue
            col4     = parts[7] if len(parts) > 7 else ''
            ts_score = parts[8] if len(parts) > 8 else '0'
            strand   = parts[9] if len(parts) > 9 else '.'

            # col4 형식: GENE:FAMILY:MIRNA_KEY
            col4_parts = col4.split(':')
            if len(col4_parts) >= 3:
                gene     = col4_parts[0]
                ts_fam   = col4_parts[1]
                mirna_key = col4_parts[2]
            elif len(col4_parts) == 2:
                gene      = col4_parts[0]
                ts_fam    = col4_parts[1]
                mirna_key = ts_fam.replace('/', '_').replace('-', '_').lower()
            else:
                gene = ts_fam = mirna_key = col4

            try:
                ts_score_int = int(ts_score)
            except ValueError:
                ts_score_int = 0

            hits[mut_idx].append({
                'gene':      gene,
                'ts_family': ts_fam,
                'mirna_key': mirna_key,
                'ts_score':  ts_score_int,
                'strand':    strand,
            })
            n_hits += 1

        log.info(f"  총 intersect 결과: {n_hits:,}행, 영향받은 변이: {len(hits):,}개")
        return hits

    finally:
        try:
            os.unlink(tmp_q_path)
        except Exception:
            pass


# ══════════════════════════════════════════════
# 4. DB에서 site_type/tier 정보 조회
# ══════════════════════════════════════════════
def build_site_info_map(expanded_db_path):
    """
    binding_site_db_top200.tsv에서 (gene, mirna_key) → best site_type, tier, context_score 매핑.
    """
    log.info("확대 DB에서 site 정보 로드 중...")
    df_db = pd.read_csv(expanded_db_path, sep='\t', low_memory=False)

    # 각 (gene, mirna_key) 조합에서 best (가장 강한) site 선택
    # 기준: tier_weight 내림차순 → site_type_weight 내림차순
    df_db['_tw'] = df_db['tier'].map(TIER_WEIGHT).fillna(1.0)
    df_db['_sw'] = df_db['site_type'].map(SITE_TYPE_WEIGHT).fillna(0.7)
    df_db['_qs'] = df_db['_tw'] * df_db['_sw']

    site_map = {}  # (gene, mirna_key) → {site_type, tier, ts_score, context_score}
    for (gene, mirna_key), grp in df_db.groupby(['gene', 'mirna_key']):
        best = grp.nlargest(1, '_qs').iloc[0]
        ctx = best.get('context_score', None)
        try:
            ctx_val = float(ctx)
            if pd.isna(ctx_val):
                ctx_val = None
        except (TypeError, ValueError):
            ctx_val = None
        site_map[(gene, mirna_key)] = {
            'site_type':     best['site_type'],
            'tier':          best['tier'],
            'ts_score':      int(best['ts_score']),
            'context_score': ctx_val,
            'n_sites':       len(grp),
        }

    log.info(f"  site_info 항목: {len(site_map)}개")
    return site_map


# ══════════════════════════════════════════════
# 5. Hit 컬럼 생성 (N miRNA 동적)
# ══════════════════════════════════════════════
def annotate_hits(df_muts, hits_map, site_info_map):
    """
    각 변이에 대해:
    - {mirna_key}_hit: bool
    - {mirna_key}_site_type: str
    - {mirna_key}_tier: str
    - {mirna_key}_ts_score: int
    - best_mirna: 가장 강한 miRNA key
    - n_mirna_hits: 몇 개 miRNA에 hit
    - any_top200_bs_hit: bool
    컬럼을 추가한다.
    """
    log.info("Hit 컬럼 생성 중...")

    # 모든 hit miRNA key 수집
    all_mirna_keys = set()
    for hit_list in hits_map.values():
        for h in hit_list:
            all_mirna_keys.add(h['mirna_key'])
    log.info(f"  hit 발생한 miRNA 수: {len(all_mirna_keys)}개")

    # 기본값 컬럼 초기화
    for mk in sorted(all_mirna_keys):
        df_muts[f'{mk}_hit']       = False
        df_muts[f'{mk}_site_type'] = ''
        df_muts[f'{mk}_tier']      = ''
        df_muts[f'{mk}_ts_score']  = 0
        df_muts[f'{mk}_gene']      = ''

    df_muts['best_mirna']     = ''
    df_muts['n_mirna_hits']   = 0
    df_muts['any_top200_bs_hit'] = False

    # 각 변이의 hit 정보 기록
    for mut_idx, hit_list in hits_map.items():
        # 해당 변이의 유전자 (Hugo_Symbol과 비교)
        hugo = df_muts.loc[mut_idx, 'Hugo_Symbol'] if 'Hugo_Symbol' in df_muts.columns else ''

        best_score = -1.0
        best_mk    = ''

        seen_mirna_keys = set()
        for h in hit_list:
            mk    = h['mirna_key']
            gene  = h['gene']

            seen_mirna_keys.add(mk)
            df_muts.at[mut_idx, f'{mk}_hit']  = True
            df_muts.at[mut_idx, f'{mk}_gene'] = gene

            # site_info_map에서 상세 정보 조회
            si = site_info_map.get((gene, mk), site_info_map.get((hugo, mk), {}))
            site_type = si.get('site_type', h.get('site_type', ''))
            tier      = si.get('tier', '')
            ts_score  = si.get('ts_score', h.get('ts_score', 0))

            df_muts.at[mut_idx, f'{mk}_site_type'] = site_type
            df_muts.at[mut_idx, f'{mk}_tier']      = tier
            df_muts.at[mut_idx, f'{mk}_ts_score']  = ts_score

            # best miRNA 계산 (tier × site_type weight 기준)
            tw = TIER_WEIGHT.get(tier, 1.0)
            sw = SITE_TYPE_WEIGHT.get(site_type, 0.7)
            score = tw * sw
            if score > best_score:
                best_score = score
                best_mk    = mk

        df_muts.at[mut_idx, 'best_mirna']       = best_mk
        df_muts.at[mut_idx, 'n_mirna_hits']     = len(seen_mirna_keys)
        df_muts.at[mut_idx, 'any_top200_bs_hit'] = True

    log.info(f"  binding site hit 변이: {df_muts['any_top200_bs_hit'].sum():,}개")
    return df_muts, sorted(all_mirna_keys)


# ══════════════════════════════════════════════
# 6. 저장
# ══════════════════════════════════════════════
def save_results(df_muts, all_mirna_keys):
    """Binding site hit 변이 저장 및 miRNA별 요약 생성."""

    # ── Binding site 변이만 추출 ──
    df_bs = df_muts[df_muts['any_top200_bs_hit'] == True].copy()
    df_bs = df_bs.drop(columns=['bed_start_0', 'bed_end_0', '_mut_idx'], errors='ignore')

    df_bs.to_csv(OUT_BS_MUTS, sep='\t', index=False)
    log.info(f"  Binding site 변이 저장: {OUT_BS_MUTS} ({len(df_bs)}행)")

    # ── miRNA별 요약 ──
    summary_rows = []
    for mk in all_mirna_keys:
        hit_col = f'{mk}_hit'
        if hit_col not in df_bs.columns:
            continue
        sub = df_bs[df_bs[hit_col] == True]
        if sub.empty:
            continue
        n_gbm = (sub.get('project_id', pd.Series()) == 'TCGA-GBM').sum() if 'project_id' in sub.columns else 0
        n_lgg = (sub.get('project_id', pd.Series()) == 'TCGA-LGG').sum() if 'project_id' in sub.columns else 0
        summary_rows.append({
            'mirna_key':       mk,
            'n_mut_total':     len(sub),
            'n_genes':         sub['Hugo_Symbol'].nunique() if 'Hugo_Symbol' in sub.columns else 0,
            'n_samples':       sub['Tumor_Sample_Barcode'].str[:12].nunique() if 'Tumor_Sample_Barcode' in sub.columns else 0,
            'n_gbm':           n_gbm,
            'n_lgg':           n_lgg,
            'top_gene':        sub['Hugo_Symbol'].value_counts().index[0] if 'Hugo_Symbol' in sub.columns and len(sub) > 0 else '',
        })

    df_summary = pd.DataFrame(summary_rows).sort_values('n_mut_total', ascending=False)
    df_summary.to_csv(OUT_SUMMARY, sep='\t', index=False)
    log.info(f"  miRNA별 요약 저장: {OUT_SUMMARY} ({len(df_summary)}개 miRNA)")

    return df_bs, df_summary


# ══════════════════════════════════════════════
# main
# ══════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(description="Script 08: 확대 DB 변이 재분류")
    parser.add_argument('--filter-dbsnp', action='store_true',
                        help='dbSNP에 등록된 변이 제거')
    parser.add_argument('--force', action='store_true',
                        help='기존 결과 무시하고 재실행')
    args = parser.parse_args()

    log.info("=" * 70)
    log.info("Script 08: 확대 DB 기반 변이 재분류 (Top 200 miRNA)")
    log.info("=" * 70)

    # 기존 결과 체크
    if OUT_BS_MUTS.exists() and not args.force:
        log.info(f"기존 결과 존재: {OUT_BS_MUTS}")
        log.info("재실행하려면 --force 옵션 사용")
        df = pd.read_csv(OUT_BS_MUTS, sep='\t', nrows=5)
        log.info(f"  컬럼 수: {len(df.columns)}")
        return 0

    check_inputs()

    # ── Step 1: 3'UTR 변이 로드 ──
    df_muts = load_3utr_mutations(filter_dbsnp=args.filter_dbsnp)

    # ── Step 2: Bedtools intersect ──
    hits_map = run_bedtools_intersect(df_muts, UNIFIED_BED)
    if not hits_map:
        log.error("Bedtools 결과 없음. BED 파일과 변이 좌표를 확인하세요.")
        return 1

    # ── Step 3: Site info 맵 구축 ──
    site_info_map = build_site_info_map(EXPANDED_DB)

    # ── Step 4: Hit 컬럼 생성 ──
    df_muts, all_mirna_keys = annotate_hits(df_muts, hits_map, site_info_map)

    # ── Step 5: 저장 ──
    df_bs, df_summary = save_results(df_muts, all_mirna_keys)

    # ── 요약 출력 ──
    log.info("")
    log.info("=" * 70)
    log.info("Script 08 완료: 변이 재분류 결과")
    log.info("=" * 70)
    log.info(f"  입력 3'UTR 변이: {len(df_muts):,}개")
    log.info(f"  Binding site hit 변이: {len(df_bs):,}개")
    log.info(f"  Hit miRNA 수: {len(all_mirna_keys)}개")
    log.info(f"  Hit 유전자 수: {df_bs['Hugo_Symbol'].nunique() if 'Hugo_Symbol' in df_bs.columns else 'N/A'}개")
    log.info("")
    log.info(f"  상위 10개 miRNA (변이 수 기준):")
    for _, r in df_summary.head(10).iterrows():
        log.info(f"    {r['mirna_key']:<30} mut={r['n_mut_total']:4d}  "
                 f"genes={r['n_genes']:4d}  samples={r['n_samples']:4d}")
    log.info("")
    log.info("다음 단계: python scripts/09_gene_analysis_expanded.py")
    return 0


if __name__ == '__main__':
    sys.exit(main())
