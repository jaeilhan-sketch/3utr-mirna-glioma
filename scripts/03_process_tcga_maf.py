#!/usr/bin/env python3
"""
Phase 2: TCGA Glioma 3'UTR 변이 처리 스크립트
=============================================
- WXS MuTect2 Annotated MAF에서 3'UTR 변이 추출
- WGS MuTect2 Somatic VCF에서 3'UTR 변이 추출 (VEP CSQ 파싱)
- miR-424-5p / miR-503-5p binding site와 교차
- 출력: binding site 변이 통합 테이블

사용법:
  conda run -n mirna_3utr python scripts/03_process_tcga_maf.py
  또는
  /home/jaeil/miniforge3/envs/mirna_3utr/bin/python scripts/03_process_tcga_maf.py

옵션:
  --wxs-only    WXS MAF만 처리 (WGS VCF 제외)
  --wgs-only    WGS VCF만 처리 (WXS MAF 제외)
  --test        테스트 모드 (각 소스에서 파일 10개만 처리)
"""

import os
import sys
import gzip
import json
import time
import logging
import argparse
import subprocess
import tempfile
import warnings
from pathlib import Path
from collections import defaultdict

import requests
import pandas as pd
import numpy as np

warnings.filterwarnings('ignore')

# ──────────────────────────────────────────────
# 경로 설정
# ──────────────────────────────────────────────
BASE = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers")
BEDTOOLS       = "/home/jaeil/miniforge3/envs/mirna_3utr/bin/bedtools"

WXS_ANN_DIR    = BASE / "data/tcga_maf/wxs_mutect2_annotated"
WGS_VCF_DIR    = BASE / "data/tcga_maf/wgs_mutect2"
MIR424_BED     = BASE / "data/binding_sites/mir424_binding_sites_hg38.bed"
MIR503_BED     = BASE / "data/binding_sites/mir503_binding_sites_hg38.bed"
BINDING_DB_TSV = BASE / "data/binding_sites/binding_site_db_final.tsv"
GENCODE_3UTR   = BASE / "ref/gencode_v47_3utr_merged.bed"
WXS_MANIFEST   = BASE / "data/tcga_maf/wxs_mutect2_annotated_manifest.txt"
WGS_MANIFEST   = BASE / "data/tcga_maf/wgs_mutect2_manifest.txt"

PROCESSED_DIR  = BASE / "data/processed"
LOGS_DIR       = BASE / "logs"
PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
LOGS_DIR.mkdir(parents=True, exist_ok=True)

# ──────────────────────────────────────────────
# 로깅
# ──────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.FileHandler(LOGS_DIR / "phase2_processing.log"),
        logging.StreamHandler()
    ]
)
log = logging.getLogger(__name__)

# ──────────────────────────────────────────────
# TCGA TSS 코드 → 프로젝트 매핑
# 출처: TCGA Code Tables (https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables)
# ──────────────────────────────────────────────
TSS_TO_PROJECT = {
    # TCGA-GBM (Glioblastoma Multiforme)
    '02': 'TCGA-GBM', '06': 'TCGA-GBM', '08': 'TCGA-GBM',
    '14': 'TCGA-GBM', '19': 'TCGA-GBM', '32': 'TCGA-GBM',
    '50': 'TCGA-GBM', '74': 'TCGA-GBM', '76': 'TCGA-GBM',
    '84': 'TCGA-GBM', '87': 'TCGA-GBM', '88': 'TCGA-GBM',
    '89': 'TCGA-GBM', '90': 'TCGA-GBM',
    # TCGA-LGG (Low Grade Glioma)
    'CS': 'TCGA-LGG', 'DU': 'TCGA-LGG', 'E1': 'TCGA-LGG',
    'FG': 'TCGA-LGG', 'HT': 'TCGA-LGG', 'P5': 'TCGA-LGG',
    'QH': 'TCGA-LGG', 'RL': 'TCGA-LGG', 'S9': 'TCGA-LGG',
    'TM': 'TCGA-LGG', 'VM': 'TCGA-LGG', 'KT': 'TCGA-LGG',
    'W9': 'TCGA-LGG', 'DB': 'TCGA-LGG', 'IK': 'TCGA-LGG',
}

# ──────────────────────────────────────────────
# Binding site DB 로드
# ──────────────────────────────────────────────
def load_binding_db():
    """binding_site_db_final.tsv 로드 → gene별 binding site 정보"""
    log.info("Binding site DB 로드 중...")
    df = pd.read_csv(BINDING_DB_TSV, sep='\t')
    log.info(f"  총 {len(df):,}개 binding site 로드됨")
    log.info(f"  miR-424: {(df['mirna_family']=='miR-15-5p/16-5p/195-5p/424-5p/497-5p').sum():,}개")
    log.info(f"  miR-503: {(df['mirna_family']=='miR-503-5p').sum():,}개")
    return df


def load_binding_bed_as_df(bed_path, mirna_label):
    """binding site BED 파일을 DataFrame으로 로드"""
    records = []
    with open(bed_path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 6:
                continue
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            name = parts[3]   # gene:mirna:site_type:Tier
            score = float(parts[4]) if parts[4] not in ('.', '') else None
            strand = parts[5]
            # name 파싱: gene:mirna_family:site_type:TierN
            name_parts = name.split(':')
            gene = name_parts[0] if len(name_parts) > 0 else ''
            site_type = name_parts[2] if len(name_parts) > 2 else ''
            tier = name_parts[3] if len(name_parts) > 3 else ''
            records.append({
                'bs_chrom': chrom, 'bs_start': start, 'bs_end': end,
                'bs_gene': gene, 'bs_strand': strand,
                'bs_site_type': site_type, 'bs_tier': tier,
                'bs_ts_score': score, 'bs_mirna': mirna_label
            })
    return pd.DataFrame(records)


# ──────────────────────────────────────────────
# GDC API: file_id → project_id 매핑 (WXS MAF용)
# ──────────────────────────────────────────────
def get_project_from_barcode(barcode):
    """Tumor_Sample_Barcode에서 TSS 코드 추출 → 프로젝트 반환"""
    # 형식: TCGA-{TSS}-{participant}-{sample}{vial}{portion}{analyte}{plate}-{center}
    parts = barcode.split('-')
    if len(parts) >= 2:
        tss = parts[1]
        return TSS_TO_PROJECT.get(tss, 'UNKNOWN')
    return 'UNKNOWN'


def batch_query_gdc_projects(file_ids, batch_size=100):
    """GDC API로 file_id → project_id 매핑 생성"""
    mapping = {}
    for i in range(0, len(file_ids), batch_size):
        batch = file_ids[i:i+batch_size]
        try:
            resp = requests.post(
                "https://api.gdc.cancer.gov/files",
                json={
                    "filters": {
                        "op": "in",
                        "content": {"field": "file_id", "value": batch}
                    },
                    "fields": "file_id,cases.project.project_id",
                    "size": batch_size
                },
                timeout=30
            )
            if resp.status_code == 200:
                data = resp.json()
                for hit in data.get('data', {}).get('hits', []):
                    fid = hit['id']
                    proj = hit.get('cases', [{}])[0].get('project', {}).get('project_id', 'UNKNOWN')
                    mapping[fid] = proj
        except Exception as e:
            log.warning(f"GDC API 배치 쿼리 실패 (batch {i//batch_size}): {e}")
        time.sleep(0.5)

    log.info(f"GDC API: {len(mapping):,}개 file_id → project_id 매핑 완료")
    return mapping


# ──────────────────────────────────────────────
# bedtools intersect 유틸리티
# ──────────────────────────────────────────────
def bedtools_intersect(query_bed_str, ref_bed_path, extra_flags=""):
    """
    query_bed_str (multi-line BED string) × ref_bed_path → 교차 결과 반환
    Returns: list of strings (각 교차 라인)
    """
    with tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False) as tf:
        tf.write(query_bed_str)
        tmp_query = tf.name
    try:
        cmd = f"{BEDTOOLS} intersect -a {tmp_query} -b {ref_bed_path} -wa -wb {extra_flags}"
        result = subprocess.run(
            cmd, shell=True, capture_output=True, text=True
        )
        return result.stdout.strip().split('\n') if result.stdout.strip() else []
    finally:
        os.unlink(tmp_query)


# ──────────────────────────────────────────────
# WXS MAF 처리
# ──────────────────────────────────────────────
def process_wxs_maf_files(test_mode=False):
    """
    WXS MuTect2 Annotated MAF 파일에서 3'UTR 변이 추출 후
    miR-424/503 binding site와 교차
    """
    log.info("=" * 60)
    log.info("WXS MuTect2 Annotated MAF 처리 시작")
    log.info("=" * 60)

    # MAF 파일 목록
    maf_files = sorted(WXS_ANN_DIR.rglob("*.maf.gz"))
    if not maf_files:
        maf_files = sorted(WXS_ANN_DIR.rglob("*.maf"))
    log.info(f"MAF 파일 발견: {len(maf_files):,}개")

    if test_mode:
        maf_files = maf_files[:10]
        log.info(f"테스트 모드: {len(maf_files)}개만 처리")

    if not maf_files:
        log.warning("MAF 파일이 없습니다. 다운로드 완료 후 재실행하세요.")
        return pd.DataFrame()

    # GDC API로 file_id → project 매핑 시도
    log.info("GDC API로 project 매핑 중...")
    file_ids = [f.stem.replace('.wxs.MuTect2.aliquot.maf', '').replace('.maf', '') for f in maf_files]
    # 실제 file_id는 부모 디렉토리명 (UUID)
    file_ids = [f.parent.name for f in maf_files]
    gdc_project_map = batch_query_gdc_projects(file_ids)

    # 핵심 컬럼 목록
    KEY_COLS = [
        'Hugo_Symbol', 'Chromosome', 'Start_Position', 'End_Position',
        'Variant_Classification', 'Variant_Type', 'Reference_Allele',
        'Tumor_Seq_Allele1', 'Tumor_Seq_Allele2',
        'Tumor_Sample_Barcode', 'case_id',
        't_depth', 't_ref_count', 't_alt_count',
        'n_depth', 'n_alt_count',
        'One_Consequence', 'Consequence', 'IMPACT',
        'dbSNP_RS', 'SOMATIC',
    ]

    all_records = []
    project_counts = defaultdict(int)
    skip_count = 0

    for i, maf_path in enumerate(maf_files):
        if (i + 1) % 50 == 0:
            log.info(f"  진행: {i+1}/{len(maf_files)} 파일 처리 중 "
                     f"(현재까지 3'UTR 변이: {len(all_records):,}개)")

        file_id = maf_path.parent.name

        try:
            # gzip MAF 읽기
            open_fn = gzip.open if str(maf_path).endswith('.gz') else open
            mode = 'rt' if str(maf_path).endswith('.gz') else 'r'

            with open_fn(maf_path, mode) as f:
                # 주석 라인 건너뛰기
                lines = []
                for line in f:
                    if not line.startswith('#'):
                        lines.append(line)

            if not lines:
                skip_count += 1
                continue

            # pandas로 파싱 (첫 줄 = 헤더)
            from io import StringIO
            df = pd.read_csv(StringIO('\n'.join(lines)), sep='\t',
                             low_memory=False, dtype=str)

            # 3'UTR 변이만 필터
            if 'Variant_Classification' not in df.columns:
                skip_count += 1
                continue

            df_3utr = df[df['Variant_Classification'] == "3'UTR"].copy()
            if df_3utr.empty:
                continue

            # project 결정
            project = gdc_project_map.get(file_id, 'UNKNOWN')
            if project == 'UNKNOWN' and 'Tumor_Sample_Barcode' in df_3utr.columns:
                # barcode에서 TSS 코드로 추출
                barcode = df_3utr['Tumor_Sample_Barcode'].iloc[0]
                project = get_project_from_barcode(str(barcode))
            df_3utr['project_id'] = project
            df_3utr['source'] = 'WXS'
            df_3utr['source_file'] = maf_path.name

            # VAF 계산
            for col in ['t_alt_count', 't_depth']:
                if col in df_3utr.columns:
                    df_3utr[col] = pd.to_numeric(df_3utr[col], errors='coerce')
            if 't_alt_count' in df_3utr.columns and 't_depth' in df_3utr.columns:
                df_3utr['tumor_vaf'] = (df_3utr['t_alt_count'] /
                                        df_3utr['t_depth'].replace(0, np.nan)).round(4)

            # 필요한 컬럼만 유지 (존재하는 것만)
            avail_cols = [c for c in KEY_COLS if c in df_3utr.columns]
            df_3utr = df_3utr[avail_cols + ['project_id', 'source', 'source_file', 'tumor_vaf']
                               ].copy()

            all_records.append(df_3utr)
            project_counts[project] += len(df_3utr)

        except Exception as e:
            log.warning(f"  파일 처리 오류 ({maf_path.name}): {e}")
            skip_count += 1

    if not all_records:
        log.warning("3'UTR 변이를 찾을 수 없습니다.")
        return pd.DataFrame()

    # 통합
    df_all = pd.concat(all_records, ignore_index=True)
    log.info(f"\nWXS 3'UTR 변이 합계: {len(df_all):,}개")
    for proj, cnt in sorted(project_counts.items()):
        log.info(f"  {proj}: {cnt:,}개")
    log.info(f"  처리 실패/건너뜀: {skip_count}개")

    return df_all


# ──────────────────────────────────────────────
# WGS VCF 처리
# ──────────────────────────────────────────────
def parse_csq_field(csq_string, csq_format_keys):
    """
    VCF INFO CSQ 필드 파싱
    형식: allele|consequence|impact|symbol|gene|...|
    각 전사체별로 파싱하여 가장 심각한 consequence 선택
    """
    records = []
    for transcript_csq in csq_string.split(','):
        vals = transcript_csq.split('|')
        if len(vals) != len(csq_format_keys):
            continue
        record = dict(zip(csq_format_keys, vals))
        records.append(record)
    return records


def extract_3utr_variants_from_vcf(vcf_path, project):
    """
    VCF에서 3'UTR 변이 추출
    - FILTER=PASS 변이만
    - VEP Consequence에 3_prime_UTR_variant 포함
    - CANONICAL 또는 PICK=1 전사체 우선
    """
    records = []
    csq_format_keys = None
    tumor_barcode = None   # ##tumor_sample= 헤더에서 추출

    open_fn = gzip.open if str(vcf_path).endswith('.gz') else open
    mode = 'rt' if str(vcf_path).endswith('.gz') else 'r'

    try:
        with open_fn(vcf_path, mode) as f:
            for line in f:
                line = line.rstrip('\n')

                # Tumor sample barcode 추출 (##tumor_sample=TCGA-XX-XXXX-...)
                if line.startswith('##tumor_sample='):
                    tumor_barcode = line.split('=', 1)[1].strip()
                    continue

                # CSQ 포맷 추출
                if line.startswith('##INFO=<ID=CSQ'):
                    # Format: Description="...Format: A|B|C|..."
                    import re
                    m = re.search(r'Format: ([^"]+)"', line)
                    if m:
                        csq_format_keys = m.group(1).split('|')
                    continue

                if line.startswith('#'):
                    continue

                # VCF 데이터 라인
                parts = line.split('\t')
                if len(parts) < 10:
                    continue

                chrom, pos, vid, ref, alt, qual, filt, info = parts[:8]
                fmt_field = parts[8] if len(parts) > 8 else ''
                normal_field = parts[9] if len(parts) > 9 else ''
                tumor_field = parts[10] if len(parts) > 10 else ''

                # PASS 필터만
                if filt != 'PASS':
                    continue

                # CSQ 파싱
                if csq_format_keys is None:
                    continue

                csq_match = None
                for info_part in info.split(';'):
                    if info_part.startswith('CSQ='):
                        csq_match = info_part[4:]
                        break
                if csq_match is None:
                    continue

                csq_records = parse_csq_field(csq_match, csq_format_keys)

                # 3'UTR variant + protein_coding + CANONICAL/PICK 우선 선택
                utr3_transcripts = [
                    r for r in csq_records
                    if '3_prime_UTR_variant' in r.get('Consequence', '')
                    and r.get('BIOTYPE', '') == 'protein_coding'
                ]
                if not utr3_transcripts:
                    continue

                # 우선순위: CANONICAL=YES, 없으면 PICK=1, 없으면 첫 번째
                selected = None
                for r in utr3_transcripts:
                    if r.get('CANONICAL', '') == 'YES':
                        selected = r
                        break
                if selected is None:
                    for r in utr3_transcripts:
                        if r.get('PICK', '') == '1':
                            selected = r
                            break
                if selected is None:
                    selected = utr3_transcripts[0]

                # Tumor VAF 계산 (FORMAT: GT:AD:AF:DP:...)
                tumor_vaf = None
                try:
                    fmt_keys = fmt_field.split(':')
                    tumor_vals = tumor_field.split(':')
                    fmt_dict = dict(zip(fmt_keys, tumor_vals))
                    if 'AF' in fmt_dict:
                        tumor_vaf = float(fmt_dict['AF'])
                    elif 'AD' in fmt_dict:
                        ads = fmt_dict['AD'].split(',')
                        ref_ad, alt_ad = int(ads[0]), int(ads[1])
                        total = ref_ad + alt_ad
                        tumor_vaf = alt_ad / total if total > 0 else None
                except Exception:
                    pass

                # INFO 필드에서 깊이/읽기 수 추출
                info_dict = {}
                for info_part in info.split(';'):
                    if '=' in info_part:
                        k, v = info_part.split('=', 1)
                        info_dict[k] = v
                    else:
                        info_dict[info_part] = True

                t_depth = None
                t_alt_count = None
                try:
                    fmt_keys = fmt_field.split(':')
                    tumor_vals = tumor_field.split(':')
                    fmt_dict = dict(zip(fmt_keys, tumor_vals))
                    if 'DP' in fmt_dict:
                        t_depth = int(fmt_dict['DP'])
                    if 'AD' in fmt_dict:
                        ads = fmt_dict['AD'].split(',')
                        if len(ads) >= 2:
                            t_alt_count = int(ads[1])
                except Exception:
                    pass

                # 0-based BED 좌표 변환 (VCF는 1-based)
                start_0 = int(pos) - 1
                end_0 = start_0 + len(ref)

                records.append({
                    'Hugo_Symbol': selected.get('SYMBOL', ''),
                    'Chromosome': chrom,
                    'Start_Position': int(pos),    # 1-based
                    'End_Position': int(pos) + len(ref) - 1,
                    'bed_start': start_0,           # 0-based
                    'bed_end': end_0,
                    'Variant_Classification': "3'UTR",
                    'Variant_Type': 'SNP' if len(ref) == 1 and len(alt) == 1 else
                                    'DEL' if len(ref) > len(alt) else
                                    'INS' if len(alt) > len(ref) else 'OTHER',
                    'Reference_Allele': ref,
                    'Tumor_Seq_Allele2': alt,
                    'Tumor_Sample_Barcode': tumor_barcode,  # ##tumor_sample= 헤더에서 추출
                    'FILTER': filt,
                    'Consequence': selected.get('Consequence', ''),
                    'IMPACT': selected.get('IMPACT', ''),
                    'CANONICAL': selected.get('CANONICAL', ''),
                    'Gene_ENSG': selected.get('Gene', ''),
                    'Feature': selected.get('Feature', ''),
                    'HGVS_c': selected.get('HGVSc', ''),
                    'SIFT': selected.get('SIFT', ''),
                    'PolyPhen': selected.get('PolyPhen', ''),
                    'gnomAD_AF': selected.get('gnomAD_AF', ''),
                    'tumor_vaf': round(tumor_vaf, 4) if tumor_vaf is not None else None,
                    't_depth': t_depth,
                    't_alt_count': t_alt_count,
                    'project_id': project,
                    'source': 'WGS',
                    'source_file': vcf_path.name,
                    'TLOD': info_dict.get('TLOD', ''),
                })

    except Exception as e:
        log.warning(f"  VCF 파싱 오류 ({vcf_path.name}): {e}")

    return records


def process_wgs_vcf_files(test_mode=False):
    """WGS MuTect2 VCF 파일에서 3'UTR 변이 추출"""
    log.info("=" * 60)
    log.info("WGS MuTect2 Somatic VCF 처리 시작")
    log.info("=" * 60)

    # VCF 파일 목록
    vcf_files = sorted(WGS_VCF_DIR.rglob("*.vcf.gz"))
    if not vcf_files:
        vcf_files = sorted(WGS_VCF_DIR.rglob("*.vcf"))
    log.info(f"VCF 파일 발견: {len(vcf_files):,}개")

    if test_mode:
        vcf_files = vcf_files[:10]
        log.info(f"테스트 모드: {len(vcf_files)}개만 처리")

    if not vcf_files:
        log.warning("VCF 파일이 없습니다. 다운로드 완료 후 재실행하세요.")
        return pd.DataFrame()

    all_records = []
    project_counts = defaultdict(int)
    skip_count = 0

    for i, vcf_path in enumerate(vcf_files):
        if (i + 1) % 20 == 0:
            log.info(f"  진행: {i+1}/{len(vcf_files)} 파일 처리 중 "
                     f"(현재까지 3'UTR 변이: {len(all_records):,}개)")

        # 파일명에서 project 추출: TCGA_GBM.xxx or TCGA_LGG.xxx
        fname = vcf_path.name
        if 'TCGA_GBM' in fname:
            project = 'TCGA-GBM'
        elif 'TCGA_LGG' in fname:
            project = 'TCGA-LGG'
        else:
            project = 'UNKNOWN'

        records = extract_3utr_variants_from_vcf(vcf_path, project)
        if records:
            all_records.extend(records)
            project_counts[project] += len(records)

    if not all_records:
        log.warning("WGS에서 3'UTR 변이를 찾을 수 없습니다.")
        return pd.DataFrame()

    df_wgs = pd.DataFrame(all_records)
    log.info(f"\nWGS 3'UTR 변이 합계: {len(df_wgs):,}개")
    for proj, cnt in sorted(project_counts.items()):
        log.info(f"  {proj}: {cnt:,}개")
    log.info(f"  처리 실패/건너뜀: {skip_count}개")

    return df_wgs


# ──────────────────────────────────────────────
# Binding site 교차 (bedtools intersect)
# ──────────────────────────────────────────────
def intersect_with_binding_sites(df_mutations):
    """
    3'UTR 변이 DataFrame을 miR-424/503 binding site와 교차
    BED 파일 형식으로 변환 후 bedtools intersect 수행
    """
    if df_mutations.empty:
        return pd.DataFrame()

    log.info("Binding site 교차 분석 시작...")

    # 좌표 컬럼 통일 (WXS: Start_Position(1-based), WGS: bed_start(0-based))
    df = df_mutations.copy()

    # BED 좌표 (0-based) 생성
    # WGS: bed_start 컬럼 있음 (0-based), WXS: Start_Position만 있음 (1-based)
    # 통합 DataFrame에서 행별로 처리
    def compute_bed_coords(row):
        if pd.notna(row.get('bed_start', None)):
            return int(row['bed_start']), int(row['bed_end'])
        else:
            sp = pd.to_numeric(row.get('Start_Position', 1), errors='coerce')
            ep = pd.to_numeric(row.get('End_Position', 1), errors='coerce')
            if pd.isna(sp):
                return 0, 1
            return int(sp) - 1, int(ep) if not pd.isna(ep) else int(sp)

    # 벡터화 처리 (행별보다 빠름)
    if 'bed_start' in df.columns:
        has_wgs = df['bed_start'].notna()
        df['_bed_start'] = 0
        df['_bed_end'] = 1
        # WGS 행: bed_start 사용
        df.loc[has_wgs, '_bed_start'] = df.loc[has_wgs, 'bed_start'].astype(float).astype(int)
        df.loc[has_wgs, '_bed_end']   = df.loc[has_wgs, 'bed_end'].astype(float).astype(int)
        # WXS 행: Start_Position 사용 (1-based → 0-based)
        has_wxs = ~has_wgs
        sp = pd.to_numeric(df.loc[has_wxs, 'Start_Position'], errors='coerce').fillna(1)
        ep = pd.to_numeric(df.loc[has_wxs, 'End_Position'], errors='coerce').fillna(sp)
        df.loc[has_wxs, '_bed_start'] = (sp - 1).astype(int)
        df.loc[has_wxs, '_bed_end']   = ep.astype(int)
    else:
        # WXS만 있는 경우
        sp = pd.to_numeric(df['Start_Position'], errors='coerce').fillna(1)
        ep = pd.to_numeric(df['End_Position'],   errors='coerce').fillna(sp)
        df['_bed_start'] = (sp - 1).astype(int)
        df['_bed_end']   = ep.astype(int)

    df['_idx'] = range(len(df))

    # 변이 BED 문자열 생성
    query_lines = []
    for _, row in df.iterrows():
        chrom = str(row.get('Chromosome', ''))
        if not chrom.startswith('chr'):
            chrom = 'chr' + chrom
        start = row['_bed_start']
        end = row['_bed_end']
        idx = row['_idx']
        query_lines.append(f"{chrom}\t{start}\t{end}\t{idx}")

    query_bed_str = '\n'.join(query_lines) + '\n'

    # miR-424 교차
    log.info(f"  miR-424 binding site 교차 ({len(query_lines):,} 변이 × {MIR424_BED.name})...")
    mir424_hits_raw = bedtools_intersect(query_bed_str, MIR424_BED)
    mir424_idx_set = set()
    mir424_details = {}
    for line in mir424_hits_raw:
        if not line.strip():
            continue
        parts = line.split('\t')
        if len(parts) >= 8:
            mut_idx = int(parts[3])
            bs_name = parts[7]    # gene:mirna:site_type:Tier
            bs_score = parts[8] if len(parts) > 8 else ''
            bs_strand = parts[9] if len(parts) > 9 else ''
            name_parts = bs_name.split(':')
            mir424_idx_set.add(mut_idx)
            if mut_idx not in mir424_details:
                mir424_details[mut_idx] = []
            mir424_details[mut_idx].append({
                'bs_gene': name_parts[0] if len(name_parts) > 0 else '',
                'bs_site_type': name_parts[2] if len(name_parts) > 2 else '',
                'bs_tier': name_parts[3] if len(name_parts) > 3 else '',
                'bs_ts_score': bs_score,
                'bs_strand': bs_strand,
            })

    # miR-503 교차
    log.info(f"  miR-503 binding site 교차 ({len(query_lines):,} 변이 × {MIR503_BED.name})...")
    mir503_hits_raw = bedtools_intersect(query_bed_str, MIR503_BED)
    mir503_idx_set = set()
    mir503_details = {}
    for line in mir503_hits_raw:
        if not line.strip():
            continue
        parts = line.split('\t')
        if len(parts) >= 8:
            mut_idx = int(parts[3])
            bs_name = parts[7]
            bs_score = parts[8] if len(parts) > 8 else ''
            bs_strand = parts[9] if len(parts) > 9 else ''
            name_parts = bs_name.split(':')
            mir503_idx_set.add(mut_idx)
            if mut_idx not in mir503_details:
                mir503_details[mut_idx] = []
            mir503_details[mut_idx].append({
                'bs_gene': name_parts[0] if len(name_parts) > 0 else '',
                'bs_site_type': name_parts[2] if len(name_parts) > 2 else '',
                'bs_tier': name_parts[3] if len(name_parts) > 3 else '',
                'bs_ts_score': bs_score,
                'bs_strand': bs_strand,
            })

    # 교차 결과 통합
    all_hit_indices = mir424_idx_set | mir503_idx_set
    log.info(f"\n  교차 결과:")
    log.info(f"  - miR-424 binding site 변이: {len(mir424_idx_set):,}개")
    log.info(f"  - miR-503 binding site 변이: {len(mir503_idx_set):,}개")
    log.info(f"  - 둘 중 하나에 해당: {len(all_hit_indices):,}개 (중복 제거)")
    log.info(f"  - 양쪽 모두에 해당 (dual target): {len(mir424_idx_set & mir503_idx_set):,}개")

    if not all_hit_indices:
        log.warning("Binding site 내 변이가 없습니다.")
        return pd.DataFrame()

    # Binding site에 해당하는 변이만 필터링
    df_hit = df[df['_idx'].isin(all_hit_indices)].copy()

    df_hit['mir424_hit'] = df_hit['_idx'].isin(mir424_idx_set)
    df_hit['mir503_hit'] = df_hit['_idx'].isin(mir503_idx_set)
    df_hit['dual_hit']   = df_hit['mir424_hit'] & df_hit['mir503_hit']

    # 최우선 binding site 정보를 dict로 미리 빌드 → vectorized map
    def build_best_bs_map(details_dict):
        """idx → (site_type, tier, ts_score) 최우선 항목 dict"""
        best_map = {}
        for idx_val, detail_list in details_dict.items():
            best = sorted(detail_list, key=lambda x: x.get('bs_tier', 'Tier9'))[0]
            best_map[idx_val] = best
        return best_map

    best424_map = build_best_bs_map(mir424_details)
    best503_map = build_best_bs_map(mir503_details)

    # vectorized 컬럼 추가
    for mirna_label, best_map in [('mir424', best424_map), ('mir503', best503_map)]:
        df_hit[f'{mirna_label}_site_type'] = df_hit['_idx'].map(
            lambda i, m=best_map: m.get(i, {}).get('bs_site_type', ''))
        df_hit[f'{mirna_label}_tier'] = df_hit['_idx'].map(
            lambda i, m=best_map: m.get(i, {}).get('bs_tier', ''))
        df_hit[f'{mirna_label}_ts_score'] = df_hit['_idx'].map(
            lambda i, m=best_map: m.get(i, {}).get('bs_ts_score', ''))
        df_hit[f'{mirna_label}_bs_gene'] = df_hit['_idx'].map(
            lambda i, m=best_map: m.get(i, {}).get('bs_gene', ''))

    # 임시 컬럼 제거
    df_hit = df_hit.drop(columns=['_bed_start', '_bed_end', '_idx'], errors='ignore')

    return df_hit


# ──────────────────────────────────────────────
# 전체 3'UTR 변이 통합 파일 저장 (binding site 외 포함)
# ──────────────────────────────────────────────
def save_all_3utr_mutations(df_wxs, df_wgs):
    """모든 3'UTR 변이를 통합하여 저장"""
    dfs = [d for d in [df_wxs, df_wgs] if not d.empty]
    if not dfs:
        log.warning("저장할 3'UTR 변이 없음")
        return pd.DataFrame()

    df_all = pd.concat(dfs, ignore_index=True)
    out_path = PROCESSED_DIR / "glioma_all_3utr_mutations.tsv"
    df_all.to_csv(out_path, sep='\t', index=False)
    log.info(f"전체 3'UTR 변이 저장: {out_path} ({len(df_all):,}개)")
    return df_all


# ──────────────────────────────────────────────
# 통계 요약
# ──────────────────────────────────────────────
def print_summary(df_all, df_binding):
    """분석 결과 요약 출력"""
    print("\n" + "=" * 70)
    print("Phase 2 분석 결과 요약")
    print("=" * 70)

    if not df_all.empty:
        print(f"\n[전체 3'UTR 변이]")
        print(f"  총 변이: {len(df_all):,}개")
        if 'project_id' in df_all.columns:
            for proj, cnt in df_all['project_id'].value_counts().items():
                print(f"  {proj}: {cnt:,}개")
        if 'source' in df_all.columns:
            for src, cnt in df_all['source'].value_counts().items():
                print(f"  소스 {src}: {cnt:,}개")

    if not df_binding.empty:
        print(f"\n[miR-424/503 Binding site 내 변이]")
        print(f"  총 변이: {len(df_binding):,}개")
        if 'project_id' in df_binding.columns:
            for proj, cnt in df_binding['project_id'].value_counts().items():
                print(f"  {proj}: {cnt:,}개")

        mir424_hits = df_binding.get('mir424_hit', pd.Series([False]*len(df_binding)))
        mir503_hits = df_binding.get('mir503_hit', pd.Series([False]*len(df_binding)))
        print(f"\n  miR-424 binding site 변이: {mir424_hits.sum():,}개")
        print(f"  miR-503 binding site 변이: {mir503_hits.sum():,}개")
        if 'dual_hit' in df_binding.columns:
            print(f"  양쪽 모두 (dual hit): {df_binding['dual_hit'].sum():,}개")

        print(f"\n[유전자 수준 요약]")
        gene_col = 'Hugo_Symbol' if 'Hugo_Symbol' in df_binding.columns else None
        if gene_col:
            n_genes = df_binding[gene_col].nunique()
            print(f"  변이 유전자 수: {n_genes:,}개")
            top_genes = df_binding[gene_col].value_counts().head(10)
            print(f"\n  변이 빈도 Top10 유전자:")
            for gene, cnt in top_genes.items():
                print(f"    {gene}: {cnt}개")

    print("\n" + "=" * 70)


# ──────────────────────────────────────────────
# 메인
# ──────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(description='TCGA 3UTR 변이 처리 Phase 2')
    parser.add_argument('--wxs-only', action='store_true', help='WXS MAF만 처리')
    parser.add_argument('--wgs-only', action='store_true', help='WGS VCF만 처리')
    parser.add_argument('--test', action='store_true', help='테스트 모드 (10개 파일)')
    parser.add_argument('--no-intersect', action='store_true',
                        help='binding site 교차 건너뜀 (3UTR 변이만 추출)')
    parser.add_argument('--filter-dbsnp', action='store_true',
                        help='dbSNP ID가 있는 변이 제외 (germline/known variant 필터링)')
    args = parser.parse_args()

    log.info("Phase 2 시작: TCGA Glioma 3'UTR 변이 처리")
    log.info(f"설정: WXS={not args.wgs_only}, WGS={not args.wxs_only}, "
             f"test={args.test}, no_intersect={args.no_intersect}, "
             f"filter_dbsnp={args.filter_dbsnp}")

    # ─── 1. WXS MAF 처리 ───
    df_wxs = pd.DataFrame()
    if not args.wgs_only:
        df_wxs = process_wxs_maf_files(test_mode=args.test)
        if not df_wxs.empty:
            wxs_out = PROCESSED_DIR / "wxs_3utr_mutations_raw.tsv"
            df_wxs.to_csv(wxs_out, sep='\t', index=False)
            log.info(f"WXS 3'UTR 변이 저장: {wxs_out}")

    # ─── 2. WGS VCF 처리 ───
    df_wgs = pd.DataFrame()
    if not args.wxs_only:
        df_wgs = process_wgs_vcf_files(test_mode=args.test)
        if not df_wgs.empty:
            wgs_out = PROCESSED_DIR / "wgs_3utr_mutations_raw.tsv"
            df_wgs.to_csv(wgs_out, sep='\t', index=False)
            log.info(f"WGS 3'UTR 변이 저장: {wgs_out}")

    # ─── 3. 전체 3'UTR 변이 통합 저장 ───
    df_all = save_all_3utr_mutations(df_wxs, df_wgs)

    # ─── 4. Binding site 교차 (dbSNP 필터 전에 먼저 수행) ───
    # 이유: miRNA seed pairing 부분 변이는 dbSNP에 등록되어 있어도 분석에 포함해야 함
    df_binding = pd.DataFrame()
    if not args.no_intersect and not df_all.empty:
        df_binding = intersect_with_binding_sites(df_all)
        if not df_binding.empty:
            # 전체 binding site 변이 저장
            bs_out = PROCESSED_DIR / "glioma_binding_site_mutations.tsv"
            df_binding.to_csv(bs_out, sep='\t', index=False)
            log.info(f"Binding site 변이 저장: {bs_out} ({len(df_binding):,}개)")

            # 프로젝트별 분리 저장
            for proj in ['TCGA-GBM', 'TCGA-LGG']:
                if 'project_id' in df_binding.columns:
                    df_proj = df_binding[df_binding['project_id'] == proj]
                    if not df_proj.empty:
                        proj_out = PROCESSED_DIR / f"{proj.replace('-', '_')}_binding_site_mutations.tsv"
                        df_proj.to_csv(proj_out, sep='\t', index=False)
                        log.info(f"  {proj}: {len(df_proj):,}개 → {proj_out}")

            # miRNA별 분리 저장
            for mirna, col in [('miR424', 'mir424_hit'), ('miR503', 'mir503_hit')]:
                if col in df_binding.columns:
                    df_mir = df_binding[df_binding[col] == True]
                    if not df_mir.empty:
                        mir_out = PROCESSED_DIR / f"glioma_{mirna}_binding_site_mutations.tsv"
                        df_mir.to_csv(mir_out, sep='\t', index=False)
                        log.info(f"  {mirna}: {len(df_mir):,}개 → {mir_out}")

            # dbSNP 정보 로그 (binding site 내 known variant 경고)
            if 'dbSNP_RS' in df_binding.columns:
                known = df_binding['dbSNP_RS'].notna() & (df_binding['dbSNP_RS'] != '') & \
                        (df_binding['dbSNP_RS'] != 'novel')
                if known.any():
                    log.info(f"  ℹ️  binding site 내 dbSNP known variant: {known.sum()}개 "
                             f"(포함됨 - seed pairing 영역이므로 분석 대상)")
                    for gene in df_binding.loc[known, 'Hugo_Symbol'].unique():
                        rs = df_binding.loc[known & (df_binding['Hugo_Symbol']==gene), 'dbSNP_RS'].iloc[0]
                        log.info(f"     {gene}: {rs}")

    # ─── 5. dbSNP 필터링 (binding site 제외한 전체 3'UTR 변이에 적용) ───
    if args.filter_dbsnp and not df_all.empty:
        if 'dbSNP_RS' in df_all.columns:
            before_n = len(df_all)
            dbsnp_mask = df_all['dbSNP_RS'].isna() | (df_all['dbSNP_RS'] == '') | \
                         (df_all['dbSNP_RS'] == 'novel')
            df_all_filtered = df_all[dbsnp_mask].copy()
            df_all_filtered_path = PROCESSED_DIR / "glioma_all_3utr_mutations_no_dbsnp.tsv"
            df_all_filtered.to_csv(df_all_filtered_path, sep='\t', index=False)
            log.info(f"dbSNP 제외 전체 3'UTR 변이 저장: {before_n:,} → "
                     f"{len(df_all_filtered):,}개 ({before_n-len(df_all_filtered):,}개 제거)")

    # ─── 6. 결과 요약 ───
    print_summary(df_all, df_binding)

    log.info("Phase 2 완료!")
    return 0


if __name__ == '__main__':
    sys.exit(main())
