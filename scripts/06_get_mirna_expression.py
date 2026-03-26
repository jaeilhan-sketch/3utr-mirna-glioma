#!/usr/bin/env python3
"""
Script 06: TCGA Glioma miRNA-seq 발현 데이터 수집 및 Top 200 선별
=================================================================
TCGA-GBM / TCGA-LGG의 miRNA-seq 정량화 파일을 GDC API로 다운로드하여
glioma에서 발현이 높은 상위 200개 miRNA를 선별하고
TargetScan 패밀리 이름으로 매핑한다.

입력:
  data/binding_sites/ts_mir_family_info.zip   (TargetScan family 정보)

출력:
  data/mirna_expression/mirna_seq_files/       (GDC 원본 정량화 파일)
  data/mirna_expression/tcga_glioma_mirna_mean_expression.tsv
  data/mirna_expression/top200_glioma_mirnas.tsv

사용법:
  python scripts/06_get_mirna_expression.py
  python scripts/06_get_mirna_expression.py --force-download   # 기존 파일 재다운로드
  python scripts/06_get_mirna_expression.py --top-n 200        # 상위 N개 선별
"""

import os
import re
import sys
import json
import time
import gzip
import zipfile
import logging
import argparse
import warnings
import requests
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

# ──────────────────────────────────────────────
# 경로 설정
# ──────────────────────────────────────────────
BASE         = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers")
MIRNA_DIR    = BASE / "data/mirna_expression"
SEQ_DIR      = MIRNA_DIR / "mirna_seq_files"
TS_FAMILY_ZIP = BASE / "data/binding_sites/ts_mir_family_info.zip"
LOGS_DIR     = BASE / "logs"

OUT_EXPR_TSV = MIRNA_DIR / "tcga_glioma_mirna_mean_expression.tsv"
OUT_TOP200   = MIRNA_DIR / "top200_glioma_mirnas.tsv"

MIRNA_DIR.mkdir(parents=True, exist_ok=True)
SEQ_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

GDC_FILES_URL    = "https://api.gdc.cancer.gov/files"
GDC_DOWNLOAD_URL = "https://api.gdc.cancer.gov/data"

# ──────────────────────────────────────────────
# 로깅
# ──────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / "script06_mirna_expression.log"),
        logging.StreamHandler(),
    ]
)
log = logging.getLogger(__name__)


# ══════════════════════════════════════════════
# 1. GDC API: miRNA-seq 파일 목록 수집
# ══════════════════════════════════════════════
def get_mirna_seq_manifest(projects=("TCGA-GBM", "TCGA-LGG")):
    """GDC API에서 miRNA-seq 정량화 파일 목록을 가져온다."""
    log.info("GDC API: miRNA-seq 파일 목록 조회 중...")
    payload = {
        "filters": {
            "op": "and",
            "content": [
                {
                    "op": "in",
                    "content": {
                        "field": "cases.project.project_id",
                        "value": list(projects),
                    },
                },
                {
                    "op": "=",
                    "content": {
                        "field": "data_type",
                        "value": "miRNA Expression Quantification",
                    },
                },
                {
                    "op": "=",
                    "content": {
                        "field": "experimental_strategy",
                        "value": "miRNA-Seq",
                    },
                },
                {
                    "op": "=",
                    "content": {
                        "field": "access",
                        "value": "open",
                    },
                },
            ],
        },
        "fields": (
            "file_id,file_name,file_size,"
            "cases.project.project_id,cases.submitter_id"
        ),
        "size": 2000,
        "from": 0,
    }

    resp = requests.post(GDC_FILES_URL, json=payload, timeout=60)
    resp.raise_for_status()
    data = resp.json()
    hits = data.get("data", {}).get("hits", [])
    total = data.get("data", {}).get("pagination", {}).get("total", 0)
    log.info(f"  발견된 파일: {len(hits)}개 / 전체 {total}개")

    records = []
    for hit in hits:
        fid  = hit.get("file_id", "")
        fname = hit.get("file_name", "")
        fsize = hit.get("file_size", 0)
        cases = hit.get("cases", [{}])
        proj  = cases[0].get("project", {}).get("project_id", "") if cases else ""
        subm  = cases[0].get("submitter_id", "") if cases else ""
        records.append({
            "file_id":      fid,
            "file_name":    fname,
            "file_size":    fsize,
            "project_id":   proj,
            "submitter_id": subm,
        })

    df = pd.DataFrame(records)
    log.info(f"  GBM: {(df['project_id']=='TCGA-GBM').sum()}개, "
             f"LGG: {(df['project_id']=='TCGA-LGG').sum()}개")
    return df


# ══════════════════════════════════════════════
# 2. 파일 다운로드 (병렬)
# ══════════════════════════════════════════════
def download_one_file(file_id, file_name, dest_dir, max_retries=3):
    """단일 miRNA-seq 파일 다운로드. 성공 시 경로 반환, 실패 시 None."""
    out_path = dest_dir / file_name
    if out_path.exists() and out_path.stat().st_size > 100:
        return str(out_path)   # 이미 존재

    url = f"{GDC_DOWNLOAD_URL}/{file_id}"
    for attempt in range(max_retries):
        try:
            r = requests.get(url, timeout=120, stream=True)
            r.raise_for_status()
            with open(out_path, 'wb') as f:
                for chunk in r.iter_content(chunk_size=65536):
                    f.write(chunk)
            return str(out_path)
        except Exception as e:
            if attempt < max_retries - 1:
                time.sleep(2 ** attempt)
            else:
                log.warning(f"  다운로드 실패: {file_name} — {e}")
                return None


def download_mirna_seq_files(df_manifest, dest_dir, max_workers=10, force=False):
    """병렬 다운로드. 이미 존재하면 건너뜀."""
    if force:
        log.info("  --force-download: 기존 파일 무시하고 재다운로드")

    total = len(df_manifest)
    log.info(f"miRNA-seq 파일 다운로드 시작: {total}개 (workers={max_workers})")

    downloaded = []
    failed = []
    done_count = [0]

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futures = {
            ex.submit(download_one_file,
                      row.file_id, row.file_name,
                      dest_dir, 3): row.file_name
            for row in df_manifest.itertuples()
        }
        for fut in as_completed(futures):
            fname = futures[fut]
            result = fut.result()
            done_count[0] += 1
            if result:
                downloaded.append(result)
            else:
                failed.append(fname)
            if done_count[0] % 50 == 0:
                log.info(f"  진행: {done_count[0]}/{total}")

    log.info(f"  완료: {len(downloaded)}개 성공, {len(failed)}개 실패")
    if failed:
        log.warning(f"  실패 파일: {failed[:5]}{'...' if len(failed)>5 else ''}")
    return downloaded


# ══════════════════════════════════════════════
# 3. 발현 데이터 집계
# ══════════════════════════════════════════════
def parse_mirna_quant_file(filepath):
    """
    miRNA 정량화 파일 파싱.
    형식: miRNA_ID | read_count | reads_per_million_miRNA_mapped | cross-mapped
    헤더 있음. 첫 번째 행이 헤더거나 #으로 시작할 수 있음.
    반환: dict {mirna_id: rpm}
    """
    result = {}
    try:
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                parts = line.split('\t')
                if len(parts) < 3:
                    continue
                mirna_id = parts[0]
                # 헤더 행 건너뜀
                if mirna_id in ('miRNA_ID', 'miRNA', 'miRNA_id'):
                    continue
                try:
                    rpm = float(parts[2])
                    result[mirna_id] = rpm
                except (ValueError, IndexError):
                    continue
    except Exception as e:
        log.warning(f"  파싱 실패: {filepath} — {e}")
    return result


def compute_mean_expression(downloaded_files, df_manifest):
    """
    모든 샘플의 RPM을 집계하여 miRNA별 평균 발현량 계산.
    반환: DataFrame (mirna_id, mean_rpm, median_rpm, n_samples, n_expr_samples)
    """
    log.info(f"발현 데이터 집계 중: {len(downloaded_files)}개 파일...")

    # file_name → project_id 매핑
    fname_to_proj = dict(zip(df_manifest['file_name'], df_manifest['project_id']))

    rpm_accumulator = defaultdict(list)   # mirna_id → [rpm values]
    proj_accumulator = defaultdict(lambda: defaultdict(list))  # proj → mirna → rpms
    n_files_parsed = 0

    for fpath in downloaded_files:
        fname = Path(fpath).name
        proj = fname_to_proj.get(fname, 'unknown')
        data = parse_mirna_quant_file(fpath)
        if not data:
            continue
        n_files_parsed += 1
        for mirna_id, rpm in data.items():
            rpm_accumulator[mirna_id].append(rpm)
            proj_accumulator[proj][mirna_id].append(rpm)

    log.info(f"  파싱된 파일: {n_files_parsed}개")
    log.info(f"  발견된 고유 miRNA: {len(rpm_accumulator)}개")

    rows = []
    for mirna_id, rpms in rpm_accumulator.items():
        rpms_arr = np.array(rpms, dtype=float)
        gbm_rpms = np.array(proj_accumulator['TCGA-GBM'].get(mirna_id, []), dtype=float)
        lgg_rpms = np.array(proj_accumulator['TCGA-LGG'].get(mirna_id, []), dtype=float)
        rows.append({
            'mirna_id':        mirna_id,
            'mean_rpm':        rpms_arr.mean(),
            'median_rpm':      np.median(rpms_arr),
            'max_rpm':         rpms_arr.max(),
            'n_samples':       len(rpms_arr),
            'n_expr_samples':  int((rpms_arr > 0).sum()),
            'mean_rpm_gbm':    gbm_rpms.mean() if len(gbm_rpms) > 0 else 0.0,
            'mean_rpm_lgg':    lgg_rpms.mean() if len(lgg_rpms) > 0 else 0.0,
        })

    df_expr = pd.DataFrame(rows).sort_values('mean_rpm', ascending=False).reset_index(drop=True)
    return df_expr


# ══════════════════════════════════════════════
# 4. TargetScan 패밀리 매핑
# ══════════════════════════════════════════════

def _ts_stem(ts_id):
    """
    TargetScan mature miRNA ID → 정규화된 stem.
    hsa-miR-21-5p  → mir-21
    hsa-let-7a-5p  → let-7a
    hsa-miR-92a-1-5p → mir-92a-1
    (소문자, hsa- 제거, -5p/-3p 제거)
    """
    s = ts_id.lower()
    if s.startswith('hsa-'):
        s = s[4:]
    if s.endswith('-5p'):
        s = s[:-3]
    elif s.endswith('-3p'):
        s = s[:-3]
    return s   # e.g. 'mir-21', 'let-7a', 'mir-92a-1'


def _tcga_stem_candidates(tcga_id):
    """
    TCGA precursor miRNA ID → 후보 stem 리스트 (우선순위 순).
    hsa-mir-9-1   → ['mir-9-1', 'mir-9']   (locus -1 제거 후보 포함)
    hsa-let-7a-1  → ['let-7a-1', 'let-7a']
    hsa-mir-92a-1 → ['mir-92a-1', 'mir-92a']  (TS에 mir-92a-1 있으면 첫 번째 매칭)
    hsa-mir-100   → ['mir-100']              (locus 없음)
    """
    s = tcga_id.lower()
    if s.startswith('hsa-'):
        s = s[4:]
    candidates = [s]
    # 마지막 '-숫자' 패턴 제거 (locus number)
    m = re.match(r'^(.*)-(\d+)$', s)
    if m:
        candidates.append(m.group(1))  # locus 제거한 버전
    return candidates


def build_mirna_to_ts_family_map():
    """
    ts_mir_family_info.zip에서 human (Species ID=9606) 항목을 파싱하여
    hsa-miR-XXX-5p → TS_family 매핑 딕셔너리를 생성.

    추가: TCGA precursor ID를 위한 stem 기반 역방향 매핑 구축.
    (TCGA 'hsa-mir-9-1' → stem 'mir-9' → TS 'hsa-miR-9-5p' → family)

    우선순위 규칙: 같은 stem(-5p와 -3p)이 있을 때
    1. TargetScan BED에 binding site 예측이 있는 arm 우선
    2. 둘 다 예측 있으면 -5p 우선 (TS 주요 타겟팅 arm)
    """
    log.info("TargetScan 패밀리 매핑 구축 중...")
    mirna_to_family = {}    # hsa-miR-XXX-5p → TS family
    family_to_mirnas = defaultdict(list)
    # stem → [(priority, mirbase_id), ...] : 나중에 정렬해서 우선순위 결정
    stem_candidates = defaultdict(list)  # stem → list of (mirbase_id, ts_family)

    with zipfile.ZipFile(TS_FAMILY_ZIP) as zf:
        fname = zf.namelist()[0]
        with zf.open(fname) as f:
            f.readline()  # header
            for line in f:
                parts = line.decode().strip().split('\t')
                if len(parts) < 4:
                    continue
                ts_family  = parts[0].strip()
                species_id = parts[2].strip()
                mirbase_id = parts[3].strip()   # e.g. hsa-miR-21-5p

                if species_id != '9606':
                    continue
                if not mirbase_id.startswith('hsa-'):
                    continue

                mirna_to_family[mirbase_id] = ts_family
                family_to_mirnas[ts_family].append(mirbase_id)
                stem = _ts_stem(mirbase_id)
                stem_candidates[stem].append((mirbase_id, ts_family))

    log.info(f"  human miRNA → TS family 매핑: {len(mirna_to_family)}개")
    log.info(f"  고유 TS family (human): {len(family_to_mirnas)}개")

    # TargetScan BED에 실제 존재하는 family 목록 로드
    ts_bed_families = set()
    ts_bed_path = BASE / "data/binding_sites/ts_target_locations_hg19.bed.zip"
    if ts_bed_path.exists():
        with zipfile.ZipFile(ts_bed_path) as zf:
            bname = zf.namelist()[0]
            with zf.open(bname) as bf:
                for bline in bf:
                    bparts = bline.decode().strip().split('\t')
                    if len(bparts) >= 4 and ':' in bparts[3]:
                        fam = bparts[3].split(':')[1]
                        ts_bed_families.add(fam)
    log.info(f"  TargetScan BED 실제 family 수: {len(ts_bed_families)}")

    # stem → mature ID 매핑 구축 (우선순위: BED 예측 있음 → -5p 우선 → 순서)
    ts_stem_to_mature = {}
    for stem, cands in stem_candidates.items():
        def priority(x):
            mid, fam = x
            in_bed = 0 if fam in ts_bed_families else 1  # BED 있으면 0 (우선)
            is_3p  = 1 if mid.endswith('-3p') else 0     # -5p 우선 (3p면 1 = 나중)
            return (in_bed, is_3p)
        best = sorted(cands, key=priority)[0]
        ts_stem_to_mature[stem] = best[0]

    log.info(f"  TS stem 키: {len(ts_stem_to_mature)}개 (BED 예측 있는 arm 우선 선택)")
    # 검증: miR-9 예시
    for test in ['mir-9', 'mir-21', 'let-7a']:
        if test in ts_stem_to_mature:
            mid = ts_stem_to_mature[test]
            fam = mirna_to_family.get(mid, '?')
            in_bed = fam in ts_bed_families
            log.info(f"  예시: {test} → {mid} (family={fam}, BED={in_bed})")

    return mirna_to_family, family_to_mirnas, ts_bed_families, ts_stem_to_mature


def _tcga_to_mature_id(tcga_id, ts_stem_to_mature):
    """
    TCGA precursor ID → TargetScan mature ID (또는 정규화된 집계 키).

    매핑 규칙:
    1. hsa-mir-9-1 → stem candidates ['mir-9-1', 'mir-9']
       → 'mir-9'이 ts_stem_to_mature에 있으면 → 'hsa-miR-9-5p'
    2. hsa-mir-92a-1 → candidates ['mir-92a-1', 'mir-92a']
       → 'mir-92a-1'이 ts_stem_to_mature에 있으면 → 'hsa-miR-92a-1-5p'
    3. TS 매칭 없으면 → locus 제거한 집계 키 반환 (e.g. 'hsa-mir-9')
    """
    for cand in _tcga_stem_candidates(tcga_id):
        if cand in ts_stem_to_mature:
            return ts_stem_to_mature[cand]  # TS mature ID

    # TS 매칭 없음 → locus 제거 집계 키
    s = tcga_id.lower()
    if s.startswith('hsa-'):
        s = s[4:]
    m = re.match(r'^(.*)-(\d+)$', s)
    if m:
        # 집계 키 = 'hsa-' + locus 제거 버전
        return 'hsa-' + m.group(1)
    return tcga_id  # 변경 없음


def aggregate_by_mature_mirna(df_expr, ts_stem_to_mature, mirna_to_family, ts_bed_families):
    """
    TCGA precursor-level 발현 데이터를 mature miRNA 단위로 집계.

    - 같은 precursor의 여러 loci → 최댓값 사용 (cross-mapped 중복 최소화)
    - -5p와 -3p 모두 TS BED 예측이 있는 경우 두 arm 모두 포함
      (같은 precursor에서 발현되므로 동일한 expression 값 사용)

    Returns: 집계된 DataFrame (mirna_id = mature or aggregated key)
    """
    log.info("mature miRNA 단위로 집계 중 (dual-arm 지원)...")

    # stem → [mature_id, ...] (BED 예측 있는 모든 arm)
    stem_to_all_bed_ids = defaultdict(list)
    for ts_id, family in mirna_to_family.items():
        if family not in ts_bed_families:
            continue
        stem = _ts_stem(ts_id)
        if ts_id not in stem_to_all_bed_ids[stem]:
            stem_to_all_bed_ids[stem].append(ts_id)

    def get_all_mature_ids(tcga_id):
        """TCGA precursor → BED 예측 있는 모든 mature ID 리스트"""
        for cand in _tcga_stem_candidates(tcga_id):
            if cand in stem_to_all_bed_ids:
                return stem_to_all_bed_ids[cand]
        # BED 예측 없음 → 단일 best mature ID (ranking용)
        return [_tcga_to_mature_id(tcga_id, ts_stem_to_mature)]

    # 각 TCGA ID를 하나 이상의 mature ID로 매핑
    # agg_key_map: tcga_id → [mature_id_1, mature_id_2, ...]
    agg_key_map = {}
    for tid in df_expr['mirna_id']:
        agg_key_map[tid] = get_all_mature_ids(tid)

    df = df_expr.copy()

    # mature ID별 행 수집 (duplicate mature ID 허용)
    mature_data = defaultdict(lambda: {
        'mean_rpms': [], 'median_rpms': [], 'max_rpms': [],
        'n_samples': 0, 'n_expr_samples': 0,
        'gbm_rpms': [], 'lgg_rpms': [],
    })

    for _, row in df.iterrows():
        mids = agg_key_map.get(row['mirna_id'], [row['mirna_id']])
        for mid in mids:
            d = mature_data[mid]
            d['mean_rpms'].append(row['mean_rpm'])
            d['median_rpms'].append(row['median_rpm'])
            d['max_rpms'].append(row['max_rpm'])
            d['n_samples'] = max(d['n_samples'], row['n_samples'])
            d['n_expr_samples'] = max(d['n_expr_samples'], row['n_expr_samples'])
            d['gbm_rpms'].append(row['mean_rpm_gbm'])
            d['lgg_rpms'].append(row['mean_rpm_lgg'])

    agg_rows = []
    dual_arms_found = 0
    for mid, d in mature_data.items():
        agg_rows.append({
            'mirna_id':       mid,
            'mean_rpm':       max(d['mean_rpms']),
            'median_rpm':     max(d['median_rpms']),
            'max_rpm':        max(d['max_rpms']),
            'n_samples':      d['n_samples'],
            'n_expr_samples': d['n_expr_samples'],
            'mean_rpm_gbm':   max(d['gbm_rpms']),
            'mean_rpm_lgg':   max(d['lgg_rpms']),
            'n_loci':         len(d['mean_rpms']),
        })

    df_agg = pd.DataFrame(agg_rows).sort_values('mean_rpm', ascending=False).reset_index(drop=True)

    # dual-arm 카운트 로깅
    from collections import Counter
    stem_count = Counter()
    for mid in df_agg[df_agg['mirna_id'].str.startswith('hsa-')]['mirna_id']:
        s = _ts_stem(mid)
        stem_count[s] += 1
    dual_arms_found = sum(1 for c in stem_count.values() if c >= 2)
    log.info(f"  dual-arm stems (both arms in list): {dual_arms_found}개")

    n_hsa = df_agg['mirna_id'].str.startswith('hsa-').sum()
    log.info(f"  집계 전: {len(df_expr)}개 → 집계 후: {len(df_agg)}개 (hsa-: {n_hsa}개)")
    return df_agg


def select_top_mirnas(df_expr_agg, mirna_to_family, ts_bed_families, top_n=200):
    """
    집계된 mature miRNA 발현 데이터에서 상위 top_n 선별 및 TargetScan 패밀리 매핑.
    """
    log.info(f"Top {top_n} miRNA 선별 중...")

    df = df_expr_agg[df_expr_agg['mirna_id'].str.startswith('hsa-')].copy()
    df = df.sort_values('mean_rpm', ascending=False).reset_index(drop=True)

    # TargetScan 패밀리 매핑 (mature ID 직접 매핑 가능)
    df['ts_family']   = df['mirna_id'].map(mirna_to_family).fillna('')
    df['has_ts_pred'] = df['ts_family'].apply(lambda f: f in ts_bed_families if f else False)

    # mirna_key 생성 (파일명·컬럼명에 안전한 형태)
    # hsa-miR-21-5p → mir21_5p, hsa-let-7a-5p → let7a_5p
    def make_key(mirna_id):
        s = mirna_id.replace('hsa-', '')
        s = re.sub(r'[Mm]i[Rr]-', 'mir', s)   # miR- 또는 mir- → mir
        s = s.replace('let-', 'let')
        s = re.sub(r'[^a-z0-9]', '_', s.lower())
        s = re.sub(r'_+', '_', s).strip('_')
        return s

    df['mirna_key'] = df['mirna_id'].apply(make_key)

    # 순위 기록
    df['rank_all']  = df.index + 1
    df['rank_hsa']  = range(1, len(df) + 1)

    # 상위 top_n 선별
    df_top = df.head(top_n).copy().reset_index(drop=True)
    df_top['rank_top200'] = df_top.index + 1

    # 통계 출력
    n_with_pred = df_top['has_ts_pred'].sum()
    log.info(f"  선별된 miRNA: {len(df_top)}개 (TargetScan 예측 있음: {n_with_pred}개)")
    log.info(f"  상위 10개:")
    for _, row in df_top.head(10).iterrows():
        ts_info = f"→ {row['ts_family']}" if row['has_ts_pred'] else "(TS 예측 없음)"
        log.info(f"    #{row['rank_top200']:3d}. {row['mirna_id']:35s} "
                 f"RPM={row['mean_rpm']:9.1f}  {ts_info}")

    return df_top


# ══════════════════════════════════════════════
# main
# ══════════════════════════════════════════════
def main():
    parser = argparse.ArgumentParser(description="Script 06: TCGA miRNA-seq top 200 선별")
    parser.add_argument('--force-download', action='store_true',
                        help='기존 다운로드 파일 무시하고 재다운로드')
    parser.add_argument('--top-n', type=int, default=200,
                        help='선별할 상위 miRNA 수 (기본 200)')
    parser.add_argument('--workers', type=int, default=10,
                        help='병렬 다운로드 스레드 수 (기본 10)')
    parser.add_argument('--skip-download', action='store_true',
                        help='다운로드 건너뜀 (이미 파일 있는 경우)')
    args = parser.parse_args()

    log.info("=" * 70)
    log.info("Script 06: TCGA Glioma miRNA-seq 발현 → Top 200 선별")
    log.info("=" * 70)

    # ── Step 1: 파일 목록 조회 ──
    manifest_path = MIRNA_DIR / "mirna_seq_manifest.tsv"
    if manifest_path.exists() and not args.force_download:
        log.info("기존 매니페스트 로드 중...")
        df_manifest = pd.read_csv(manifest_path, sep='\t')
        log.info(f"  {len(df_manifest)}개 파일 목록 로드됨")
    else:
        df_manifest = get_mirna_seq_manifest(("TCGA-GBM", "TCGA-LGG"))
        df_manifest.to_csv(manifest_path, sep='\t', index=False)
        log.info(f"  매니페스트 저장: {manifest_path}")

    # ── Step 2: 다운로드 ──
    if args.skip_download:
        log.info("--skip-download: 다운로드 건너뜀")
        downloaded = [str(f) for f in SEQ_DIR.glob("*.txt")
                      if f.stat().st_size > 100]
        log.info(f"  기존 파일: {len(downloaded)}개")
    else:
        downloaded = download_mirna_seq_files(
            df_manifest, SEQ_DIR,
            max_workers=args.workers,
            force=args.force_download,
        )

    if not downloaded:
        log.error("다운로드된 파일 없음. 종료.")
        return 1

    # ── Step 3: 발현 집계 ──
    if OUT_EXPR_TSV.exists() and not args.force_download:
        log.info(f"기존 발현 데이터 로드: {OUT_EXPR_TSV}")
        df_expr = pd.read_csv(OUT_EXPR_TSV, sep='\t')
    else:
        df_expr = compute_mean_expression(downloaded, df_manifest)
        df_expr.to_csv(OUT_EXPR_TSV, sep='\t', index=False)
        log.info(f"  발현 데이터 저장: {OUT_EXPR_TSV} ({len(df_expr)}개 miRNA)")

    # ── Step 4: TargetScan 패밀리 매핑 테이블 구축 ──
    mirna_to_family, family_to_mirnas, ts_bed_families, ts_stem_to_mature = \
        build_mirna_to_ts_family_map()

    # ── Step 4b: TCGA precursor → mature 집계 (dual-arm 지원) ──
    df_expr_agg = aggregate_by_mature_mirna(
        df_expr, ts_stem_to_mature, mirna_to_family, ts_bed_families
    )
    agg_path = MIRNA_DIR / "tcga_glioma_mirna_mature_expression.tsv"
    df_expr_agg.to_csv(agg_path, sep='\t', index=False)
    log.info(f"  mature 집계 발현 저장: {agg_path}")

    # ── Step 5: Top N 선별 ──
    df_top = select_top_mirnas(df_expr_agg, mirna_to_family, ts_bed_families, top_n=args.top_n)
    df_top.to_csv(OUT_TOP200, sep='\t', index=False)
    log.info(f"  Top {args.top_n} 저장: {OUT_TOP200}")

    # ── 요약 출력 ──
    log.info("")
    log.info("=" * 70)
    log.info("Script 06 완료: TCGA Glioma miRNA 발현 분석 결과")
    log.info("=" * 70)
    log.info(f"  처리된 샘플: {len(downloaded)}개")
    log.info(f"  전체 hsa- precursor miRNA: {(df_expr['mirna_id'].str.startswith('hsa-')).sum()}개")
    log.info(f"  집계 후 mature miRNA: {(df_expr_agg['mirna_id'].str.startswith('hsa-')).sum()}개")
    log.info(f"  Top {args.top_n} 선별 완료: {OUT_TOP200}")
    log.info(f"  TargetScan 예측 있는 miRNA: {df_top['has_ts_pred'].sum()}/{len(df_top)}개")
    log.info("")
    log.info("  다음 단계: python scripts/07_build_expanded_binding_site_db.py")
    return 0


if __name__ == '__main__':
    sys.exit(main())
