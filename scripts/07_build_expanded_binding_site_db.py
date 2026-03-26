#!/usr/bin/env python3
"""
Script 07: Top 200 Glioma miRNA 확대 Binding Site DB 구축
=========================================================
Script 06에서 선별한 Top 200 miRNA의 TargetScan 결합 예측을
hg38으로 liftOver하여 확대 Binding Site DB를 구축한다.

입력:
  data/mirna_expression/top200_glioma_mirnas.tsv  (Script 06 결과)
  data/binding_sites/ts_target_locations_hg19.bed.zip
  data/binding_sites/ts_context_scores.zip
  ref/liftOver, ref/hg19ToHg38.over.chain.gz
  ref/gencode_v47_3utr_merged.bed

출력:
  data/binding_sites/expanded/binding_site_db_top200.tsv
  data/binding_sites/expanded/all_top200_mirna_hg38.bed       (통합 BED)
  data/binding_sites/expanded/{mirna_key}_hg38.bed            (개별 BED들)
  data/binding_sites/expanded/db_stats.tsv                    (miRNA별 통계)

사용법:
  python scripts/07_build_expanded_binding_site_db.py
  python scripts/07_build_expanded_binding_site_db.py --force-rebuild
"""

import os
import sys
import zipfile
import subprocess
import tempfile
import logging
import argparse
import warnings
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

# ──────────────────────────────────────────────
# 경로 설정
# ──────────────────────────────────────────────
BASE          = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers")
TOP200_TSV    = BASE / "data/mirna_expression/top200_glioma_mirnas.tsv"
TS_BED_ZIP    = BASE / "data/binding_sites/ts_target_locations_hg19.bed.zip"
TS_CTX_ZIP    = BASE / "data/binding_sites/ts_context_scores.zip"
GENCODE_3UTR  = BASE / "ref/gencode_v47_3utr_merged.bed"
LIFTOVER_BIN  = BASE / "ref/liftOver"
LIFTOVER_CHAIN = BASE / "ref/hg19ToHg38.over.chain.gz"
BEDTOOLS      = "/home/jaeil/miniforge3/envs/mirna_3utr/bin/bedtools"

EXPANDED_DIR  = BASE / "data/binding_sites/expanded"
LOGS_DIR      = BASE / "logs"
EXPANDED_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

OUT_DB_TSV    = EXPANDED_DIR / "binding_site_db_top200.tsv"
OUT_UNIFIED   = EXPANDED_DIR / "all_top200_mirna_hg38.bed"
OUT_STATS     = EXPANDED_DIR / "db_stats.tsv"

# TargetScan site type 색상 코드 → 종류
SITE_TYPE_MAP = {
    "128,0,128":   "8mer",
    "30,144,255":  "7mer-m8",
    "255,0,0":     "7mer-A1",
    "128,128,128": "6mer",
}
TIER_MAP = {
    "8mer":    "Tier1",
    "7mer-m8": "Tier1",
    "7mer-A1": "Tier2",
    "6mer":    "Tier3",
}
TIER_WEIGHT = {"Tier1": 3.0, "Tier2": 2.0, "Tier3": 1.0}
SITE_TYPE_WEIGHT = {"8mer": 1.5, "7mer-m8": 1.2, "7mer-A1": 1.0, "6mer": 0.7}

# ──────────────────────────────────────────────
# 로깅
# ──────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / "script07_build_expanded_db.log"),
        logging.StreamHandler(),
    ]
)
log = logging.getLogger(__name__)


# ══════════════════════════════════════════════
# 1. Top200 miRNA 로드
# ══════════════════════════════════════════════
def load_top200():
    """Script 06에서 생성된 top200 miRNA 목록 로드."""
    if not TOP200_TSV.exists():
        log.error(f"파일 없음: {TOP200_TSV}")
        log.error("먼저 Script 06을 실행하세요: python scripts/06_get_mirna_expression.py")
        sys.exit(1)

    df = pd.read_csv(TOP200_TSV, sep='\t')
    log.info(f"Top 200 miRNA 로드: {len(df)}개")

    # TargetScan 예측 있는 miRNA만 필터링 (has_ts_pred == True)
    df_with_pred = df[df['has_ts_pred'] == True].copy()
    df_no_pred   = df[df['has_ts_pred'] != True].copy()
    log.info(f"  TargetScan 예측 있음: {len(df_with_pred)}개")
    log.info(f"  TargetScan 예측 없음: {len(df_no_pred)}개 (건너뜀)")

    # ts_family가 있는 것만 사용
    df_valid = df_with_pred[df_with_pred['ts_family'].notna() &
                            (df_with_pred['ts_family'] != '')].copy()
    log.info(f"  유효한 TS family 있음: {len(df_valid)}개")

    # mirna_key → (mirna_id, ts_family) 매핑
    family_to_keys = defaultdict(list)
    for _, row in df_valid.iterrows():
        family_to_keys[row['ts_family']].append({
            'mirna_key': row['mirna_key'],
            'mirna_id':  row['mirna_id'],
            'mean_rpm':  row.get('mean_rpm', 0),
            'rank':      row.get('rank_top200', 999),
        })

    log.info(f"  고유 TS 패밀리 수: {len(family_to_keys)}개")
    return df_valid, family_to_keys


# ══════════════════════════════════════════════
# 2. TargetScan BED 파싱
# ══════════════════════════════════════════════
def parse_targetscan_bed(family_to_keys):
    """
    ts_target_locations_hg19.bed.zip에서 target families에 해당하는
    결합 부위를 추출한다.
    반환: list of record dicts (hg19 좌표 포함)
    """
    log.info("TargetScan BED 파싱 중...")
    target_families = set(family_to_keys.keys())

    records = []
    total_lines = 0
    matched = 0

    with zipfile.ZipFile(TS_BED_ZIP) as zf:
        bname = zf.namelist()[0]
        log.info(f"  파일: {bname}")
        with zf.open(bname) as f:
            for line in f:
                total_lines += 1
                line = line.decode().strip()
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) < 9:
                    continue

                chrom, start, end, name, score, strand = parts[0], parts[1], parts[2], parts[3], parts[4], parts[5]
                item_rgb = parts[8] if len(parts) > 8 else ""

                if ':' not in name:
                    continue
                gene_name    = name.split(':')[0]
                mirna_family = name.split(':')[1]

                if mirna_family not in target_families:
                    continue

                # site_type 결정
                site_type = SITE_TYPE_MAP.get(item_rgb, "unknown")
                if len(parts) >= 11:
                    block_size = parts[10].rstrip(',')
                    if block_size == '8':
                        site_type = '8mer'
                    elif block_size == '7':
                        site_type = '7mer-m8' if item_rgb == "30,144,255" else '7mer-A1'
                    elif block_size == '6':
                        site_type = '6mer'

                tier = TIER_MAP.get(site_type, 'Tier3')

                # 이 패밀리에 속하는 모든 miRNA 키를 레코드로 생성
                for mirna_info in family_to_keys[mirna_family]:
                    records.append({
                        'chrom_hg19':   chrom,
                        'start_hg19':   int(start),
                        'end_hg19':     int(end),
                        'gene':         gene_name,
                        'ts_family':    mirna_family,
                        'mirna_id':     mirna_info['mirna_id'],
                        'mirna_key':    mirna_info['mirna_key'],
                        'mirna_rank':   mirna_info['rank'],
                        'ts_score':     int(score),
                        'strand':       strand,
                        'site_type':    site_type,
                        'tier':         tier,
                        'item_rgb':     item_rgb,
                    })
                    matched += 1

        log.info(f"  총 라인: {total_lines:,} | 매칭: {matched:,}개 레코드")

    df = pd.DataFrame(records)
    if df.empty:
        log.error("매칭된 binding site 없음! ts_family 이름 확인 필요.")
        return df

    log.info(f"  고유 유전자: {df['gene'].nunique():,}개")
    log.info(f"  고유 miRNA: {df['mirna_key'].nunique()}개")
    log.info(f"  site_type 분포: {df['site_type'].value_counts().to_dict()}")
    return df


# ══════════════════════════════════════════════
# 3. Context Scores 파싱
# ══════════════════════════════════════════════
def parse_context_scores(df_sites):
    """
    ts_context_scores.zip에서 해당 miRNA들의 context score를 추출.
    컬럼: Gene ID, Gene Symbol, Transcript ID, Gene Tax ID,
          miRNA, Site Type, UTR_start, UTR_end, context++ score, ...
    Species ID=9606 (human)만 사용.
    반환: dict {(gene_symbol, mirna_id): context_score}
    """
    log.info("Context scores 파싱 중...")

    # 조회할 (gene, mirna_id) 쌍
    target_gene_mirna = set(
        zip(df_sites['gene'], df_sites['mirna_id'])
    )
    target_mirna_ids  = set(df_sites['mirna_id'])

    ctx_map = {}  # (gene, mirna_id) → context_score
    n_read = 0

    with zipfile.ZipFile(TS_CTX_ZIP) as zf:
        cname = zf.namelist()[0]
        log.info(f"  파일: {cname}")
        with zf.open(cname) as f:
            header_line = f.readline().decode().strip().split('\t')
            # 컬럼 인덱스 찾기
            # Gene ID, Gene Symbol, Transcript ID, Gene Tax ID, miRNA,
            # Site Type, UTR_start, UTR_end, context++ score, ...
            try:
                gene_sym_idx  = header_line.index('Gene Symbol') if 'Gene Symbol' in header_line else 1
                mirna_idx     = header_line.index('miRNA') if 'miRNA' in header_line else 4
                tax_idx       = header_line.index('Gene Tax ID') if 'Gene Tax ID' in header_line else 3
                ctx_idx       = 8   # context++ score
            except ValueError:
                gene_sym_idx, mirna_idx, tax_idx, ctx_idx = 1, 4, 3, 8
            log.info(f"  컬럼: {header_line[:10]}")

            for line in f:
                n_read += 1
                parts = line.decode().strip().split('\t')
                if len(parts) <= ctx_idx:
                    continue

                tax_id   = parts[tax_idx] if len(parts) > tax_idx else ''
                if tax_id != '9606':   # human only
                    continue

                mirna_id  = parts[mirna_idx] if len(parts) > mirna_idx else ''
                gene_sym  = parts[gene_sym_idx] if len(parts) > gene_sym_idx else ''

                if mirna_id not in target_mirna_ids:
                    continue

                ctx_str = parts[ctx_idx] if len(parts) > ctx_idx else 'NULL'
                try:
                    ctx_val = float(ctx_str)
                except (ValueError, TypeError):
                    ctx_val = None

                key = (gene_sym, mirna_id)
                if key not in ctx_map and ctx_val is not None:
                    ctx_map[key] = ctx_val

            if n_read % 1000000 == 0:
                log.info(f"  읽은 줄: {n_read:,}")

    log.info(f"  총 읽은 줄: {n_read:,} | context score 매핑: {len(ctx_map)}개")
    return ctx_map


# ══════════════════════════════════════════════
# 4. hg19 → hg38 LiftOver
# ══════════════════════════════════════════════
def liftover_bed_df(df, label):
    """
    DataFrame의 hg19 좌표를 hg38으로 liftOver.
    기존 01_build_binding_site_db.py의 패턴 재사용.
    """
    log.info(f"LiftOver hg19→hg38: {label} ({len(df)}개 레코드)...")

    with tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False) as tmp_in:
        for i, row in df.iterrows():
            tmp_in.write(
                f"{row['chrom_hg19']}\t{row['start_hg19']}\t{row['end_hg19']}\t"
                f"{i}\t{row['ts_score']}\t{row['strand']}\n"
            )
        tmp_in_path = tmp_in.name

    tmp_out_path   = tmp_in_path + '.out'
    tmp_unmap_path = tmp_in_path + '.unmap'

    cmd = [str(LIFTOVER_BIN), tmp_in_path, str(LIFTOVER_CHAIN),
           tmp_out_path, tmp_unmap_path]
    result = subprocess.run(cmd, capture_output=True, text=True)

    hg38_coords = {}
    if os.path.exists(tmp_out_path):
        with open(tmp_out_path) as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 4:
                    idx = int(parts[3])
                    hg38_coords[idx] = {
                        'chrom':  parts[0],
                        'start':  int(parts[1]),
                        'end':    int(parts[2]),
                        'strand': parts[5] if len(parts) > 5 else '.',
                    }

    unmapped = 0
    if os.path.exists(tmp_unmap_path):
        with open(tmp_unmap_path) as f:
            unmapped = sum(1 for l in f if not l.startswith('#'))

    success_rate = len(hg38_coords) / len(df) * 100 if len(df) > 0 else 0
    log.info(f"  {label}: {len(hg38_coords)}/{len(df)} liftOver 성공 "
             f"({success_rate:.1f}%), {unmapped}개 매핑 불가")

    # cleanup
    for fp in [tmp_in_path, tmp_out_path, tmp_unmap_path]:
        try:
            os.unlink(fp)
        except Exception:
            pass

    return hg38_coords


def apply_hg38_coords(df, hg38_map):
    """liftOver 결과를 DataFrame에 적용."""
    df = df.copy()
    df['chrom']  = df.index.map(lambda i: hg38_map.get(i, {}).get('chrom', 'NA'))
    df['start']  = df.index.map(lambda i: hg38_map.get(i, {}).get('start', -1))
    df['end']    = df.index.map(lambda i: hg38_map.get(i, {}).get('end', -1))
    return df[df['chrom'] != 'NA'].reset_index(drop=True)


# ══════════════════════════════════════════════
# 5. 3'UTR 교차 검증 (bedtools intersect)
# ══════════════════════════════════════════════
def intersect_with_3utr(df_sites):
    """
    hg38 결합 부위가 실제 GENCODE 3'UTR 내에 있는지 확인.
    반환: 3'UTR 내에 있는 레코드만 포함한 DataFrame.
    """
    if not GENCODE_3UTR.exists():
        log.warning(f"  3'UTR BED 없음: {GENCODE_3UTR} — 교차 검증 생략")
        return df_sites

    log.info(f"3'UTR 교차 검증 중 ({len(df_sites)}개 sites)...")

    # 임시 BED 작성 (chrom, start, end, index)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.bed',
                                     delete=False, dir='/tmp') as tmp_a:
        for i, row in df_sites.iterrows():
            tmp_a.write(f"{row['chrom']}\t{row['start']}\t{row['end']}\t{i}\n")
        tmp_a_path = tmp_a.name

    tmp_out = tmp_a_path + '.intersect'
    try:
        cmd = [BEDTOOLS, 'intersect', '-a', tmp_a_path,
               '-b', str(GENCODE_3UTR), '-u', '-wa']
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if result.returncode != 0:
            log.warning(f"  bedtools 오류: {result.stderr[:200]}")
            return df_sites

        valid_indices = set()
        for line in result.stdout.strip().split('\n'):
            parts = line.split('\t')
            if len(parts) >= 4:
                try:
                    valid_indices.add(int(parts[3]))
                except ValueError:
                    pass

        df_valid = df_sites[df_sites.index.isin(valid_indices)].copy()
        log.info(f"  3'UTR 내 sites: {len(df_valid)}/{len(df_sites)} "
                 f"({len(df_valid)/len(df_sites)*100:.1f}%)")
        return df_valid.reset_index(drop=True)

    except Exception as e:
        log.warning(f"  교차 검증 실패: {e} — 전체 사용")
        return df_sites
    finally:
        for fp in [tmp_a_path, tmp_out]:
            try:
                os.unlink(fp)
            except Exception:
                pass


# ══════════════════════════════════════════════
# 6. DB 저장 (TSV + BED 파일들)
# ══════════════════════════════════════════════
def save_db(df_db, df_top200):
    """확대 DB를 TSV와 BED 파일로 저장."""
    log.info("DB 저장 중...")

    # 중복 제거 (같은 chrom:start:end:mirna_key)
    df_db = df_db.drop_duplicates(
        subset=['chrom', 'start', 'end', 'gene', 'mirna_key']
    ).copy()
    log.info(f"  중복 제거 후: {len(df_db)}개 레코드")

    # 주요 컬럼 선택 및 정렬
    out_cols = [
        'chrom', 'start', 'end', 'gene', 'ts_family', 'mirna_id', 'mirna_key',
        'mirna_rank', 'strand', 'site_type', 'tier', 'ts_score', 'context_score',
    ]
    for col in out_cols:
        if col not in df_db.columns:
            df_db[col] = ''
    df_db = df_db[out_cols].sort_values(['chrom', 'start', 'mirna_key']).reset_index(drop=True)

    # ── TSV 저장 ──
    df_db.to_csv(OUT_DB_TSV, sep='\t', index=False)
    log.info(f"  DB TSV 저장: {OUT_DB_TSV} ({len(df_db)}행)")

    # ── 통합 BED 저장 (col4: GENE:FAMILY:MIRNA_KEY) ──
    with open(OUT_UNIFIED, 'w') as f_bed:
        for _, row in df_db.iterrows():
            col4 = f"{row['gene']}:{row['ts_family']}:{row['mirna_key']}"
            f_bed.write(
                f"{row['chrom']}\t{row['start']}\t{row['end']}\t"
                f"{col4}\t{row['ts_score']}\t{row['strand']}\n"
            )
    log.info(f"  통합 BED 저장: {OUT_UNIFIED}")

    # ── 개별 miRNA BED 저장 ──
    n_saved = 0
    for mirna_key, grp in df_db.groupby('mirna_key'):
        out_bed = EXPANDED_DIR / f"{mirna_key}_hg38.bed"
        with open(out_bed, 'w') as f_bed:
            for _, row in grp.iterrows():
                col4 = f"{row['gene']}:{row['ts_family']}"
                f_bed.write(
                    f"{row['chrom']}\t{row['start']}\t{row['end']}\t"
                    f"{col4}\t{row['ts_score']}\t{row['strand']}\n"
                )
        n_saved += 1
    log.info(f"  개별 BED 파일: {n_saved}개 저장")

    # ── 통계 저장 ──
    stats_rows = []
    for mirna_key, grp in df_db.groupby('mirna_key'):
        mirna_id = grp['mirna_id'].iloc[0]
        ts_family = grp['ts_family'].iloc[0]
        top200_row = df_top200[df_top200['mirna_key'] == mirna_key]
        mean_rpm = top200_row['mean_rpm'].values[0] if len(top200_row) > 0 else 0
        rank     = top200_row['rank_top200'].values[0] if len(top200_row) > 0 else 999
        stats_rows.append({
            'mirna_key':        mirna_key,
            'mirna_id':         mirna_id,
            'ts_family':        ts_family,
            'mean_rpm_glioma':  mean_rpm,
            'rank_top200':      rank,
            'n_binding_sites':  len(grp),
            'n_genes':          grp['gene'].nunique(),
            'n_8mer':           (grp['site_type'] == '8mer').sum(),
            'n_7mer_m8':        (grp['site_type'] == '7mer-m8').sum(),
            'n_7mer_A1':        (grp['site_type'] == '7mer-A1').sum(),
            'n_6mer':           (grp['site_type'] == '6mer').sum(),
            'n_tier1':          (grp['tier'] == 'Tier1').sum(),
        })
    df_stats = pd.DataFrame(stats_rows).sort_values('rank_top200').reset_index(drop=True)
    df_stats.to_csv(OUT_STATS, sep='\t', index=False)
    log.info(f"  통계 저장: {OUT_STATS}")

    return df_db, df_stats


# ══════════════════════════════════════════════
# main
# ══════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(description="Script 07: 확대 Binding Site DB 구축")
    parser.add_argument('--force-rebuild', action='store_true',
                        help='기존 DB 무시하고 재구축')
    parser.add_argument('--skip-3utr-filter', action='store_true',
                        help='3\'UTR 교차 검증 건너뜀')
    args = parser.parse_args()

    log.info("=" * 70)
    log.info("Script 07: Top 200 Glioma miRNA 확대 Binding Site DB 구축")
    log.info("=" * 70)

    # 기존 DB 체크
    if OUT_DB_TSV.exists() and not args.force_rebuild:
        log.info(f"기존 DB 발견: {OUT_DB_TSV}")
        log.info("재구축하려면 --force-rebuild 옵션 사용")
        df_db = pd.read_csv(OUT_DB_TSV, sep='\t')
        df_stats = pd.read_csv(OUT_STATS, sep='\t') if OUT_STATS.exists() else pd.DataFrame()
        log.info(f"  로드된 DB: {len(df_db)}개 레코드")
        _print_summary(df_db, df_stats)
        return 0

    # ── Step 1: Top 200 로드 ──
    df_top200, family_to_keys = load_top200()

    # ── Step 2: TargetScan BED 파싱 (hg19) ──
    df_sites = parse_targetscan_bed(family_to_keys)
    if df_sites.empty:
        log.error("Binding site 데이터 없음. 종료.")
        return 1

    # ── Step 3: Context scores 추가 ──
    ctx_map = parse_context_scores(df_sites)
    df_sites['context_score'] = df_sites.apply(
        lambda r: ctx_map.get((r['gene'], r['mirna_id']), None), axis=1
    )
    n_ctx = df_sites['context_score'].notna().sum()
    log.info(f"Context score 추가: {n_ctx}/{len(df_sites)} sites에 할당됨")

    # ── Step 4: LiftOver hg19 → hg38 ──
    hg38_map = liftover_bed_df(df_sites, "Top200 miRNA sites")
    df_sites = apply_hg38_coords(df_sites, hg38_map)
    log.info(f"hg38 변환 후 sites: {len(df_sites)}개")

    # ── Step 5: 3'UTR 교차 검증 ──
    if not args.skip_3utr_filter:
        df_sites = intersect_with_3utr(df_sites)
    else:
        log.info("3'UTR 교차 검증 건너뜀")

    # ── Step 6: 저장 ──
    df_db, df_stats = save_db(df_sites, df_top200)

    _print_summary(df_db, df_stats)
    log.info("")
    log.info("다음 단계: python scripts/08_process_mutations_expanded.py")
    return 0


def _print_summary(df_db, df_stats):
    log.info("")
    log.info("=" * 70)
    log.info("Script 07 완료: 확대 Binding Site DB 요약")
    log.info("=" * 70)
    log.info(f"  총 binding site 수: {len(df_db):,}개")
    log.info(f"  대상 miRNA 수: {df_db['mirna_key'].nunique()}개")
    log.info(f"  대상 유전자 수: {df_db['gene'].nunique():,}개")
    if 'site_type' in df_db.columns:
        st = df_db['site_type'].value_counts()
        log.info(f"  site_type: {dict(st)}")
    if not df_stats.empty:
        log.info("")
        log.info("  상위 15개 miRNA (binding site 수 기준):")
        top_stats = df_stats.nlargest(15, 'n_binding_sites')
        log.info(f"  {'miRNA':<30} {'rank':>5} {'RPM':>10} {'sites':>7} {'genes':>7}")
        log.info("  " + "-" * 65)
        for _, r in top_stats.iterrows():
            log.info(f"  {r['mirna_id']:<30} {r['rank_top200']:>5} "
                     f"{r.get('mean_rpm_glioma', 0):>10.1f} "
                     f"{r['n_binding_sites']:>7} {r['n_genes']:>7}")


if __name__ == '__main__':
    sys.exit(main())
