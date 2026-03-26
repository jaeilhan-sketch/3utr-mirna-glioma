#!/usr/bin/env python3
"""
Phase 1: miR-424 / miR-503 결합 부위 데이터베이스 구축
=======================================================
입력:
  - TargetScan 8.0 BED (hg19)
  - TargetScan context scores
  - miRDB v6 predictions
  - GENCODE v47 GTF (3'UTR 좌표)
  - hg19→hg38 chain file + liftOver binary

출력:
  - data/binding_sites/mir424_binding_sites_hg38.bed
  - data/binding_sites/mir503_binding_sites_hg38.bed
  - data/binding_sites/binding_site_db.tsv (통합 DB)
"""

import os, sys, zipfile, gzip, subprocess, tempfile
import pandas as pd
import numpy as np
import warnings
warnings.filterwarnings('ignore')

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(BASE)

print("=" * 70)
print("Phase 1: miRNA Binding Site Database Construction")
print("=" * 70)

# ============================================================
# Step 1-1: TargetScan BED 파일 파싱 (hg19)
# ============================================================
print("\n[Step 1-1] Parsing TargetScan BED file (hg19)...")

# miR-424 / miR-503 family 이름 정의
MIR424_FAMILY = "miR-15-5p/16-5p/195-5p/424-5p/497-5p"
MIR503_FAMILY = "miR-503-5p"

# site_type 컬러 → 분류 매핑 (TargetScan BED 컬러 코딩)
SITE_TYPE_MAP = {
    "128,0,128": "8mer",       # 보라: 8mer
    "30,144,255": "7mer-m8",   # 파랑: 7mer-m8
    "255,0,0": "7mer-A1",      # 빨강: 7mer-A1
    "128,128,128": "6mer",     # 회색: 6mer (일부 버전)
}

records_424 = []
records_503 = []

with zipfile.ZipFile('data/binding_sites/ts_target_locations_hg19.bed.zip') as zf:
    fname = zf.namelist()[0]
    with zf.open(fname) as f:
        for line in f:
            line = line.decode().strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 9:
                continue

            chrom, start, end, name, score, strand = parts[0:6]
            item_rgb = parts[8] if len(parts) > 8 else ""

            gene_name = name.split(':')[0]
            mirna_family = name.split(':')[1] if ':' in name else ""

            site_type = SITE_TYPE_MAP.get(item_rgb, "unknown")
            if len(parts) >= 11:
                block_size = parts[10].rstrip(',')
                if block_size == '8':
                    site_type = '8mer'
                elif block_size == '7':
                    if item_rgb == "30,144,255":
                        site_type = '7mer-m8'
                    else:
                        site_type = '7mer-A1'
                elif block_size == '6':
                    site_type = '6mer'

            record = {
                'chrom_hg19': chrom,
                'start_hg19': int(start),
                'end_hg19': int(end),
                'gene': gene_name,
                'mirna_family': mirna_family,
                'score': int(score),
                'strand': strand,
                'site_type': site_type,
                'item_rgb': item_rgb,
            }

            if mirna_family == MIR424_FAMILY:
                records_424.append(record)
            elif mirna_family == MIR503_FAMILY:
                records_503.append(record)

df_424 = pd.DataFrame(records_424)
df_503 = pd.DataFrame(records_503)

print(f"  miR-424 family sites: {len(df_424)}")
print(f"  miR-503 family sites: {len(df_503)}")
print(f"  miR-424 site type distribution:")
print(df_424['site_type'].value_counts().to_string())
print(f"  miR-503 site type distribution:")
print(df_503['site_type'].value_counts().to_string())

# ============================================================
# Step 1-2: TargetScan Context Scores 파싱
# ============================================================
print("\n[Step 1-2] Parsing TargetScan context scores...")

context_data = []
with zipfile.ZipFile('data/binding_sites/ts_context_scores.zip') as zf:
    fname = zf.namelist()[0]
    print(f"  File: {fname}")
    with zf.open(fname) as f:
        header = f.readline().decode().strip().split('\t')
        print(f"  Columns: {header}")

        for line in f:
            parts = line.decode().strip().split('\t')
            if len(parts) < 3:
                continue
            record = dict(zip(header, parts))
            # miR-424 family 또는 miR-503 확인
            fam = record.get('miRNA family', record.get('miR Family', ''))
            if MIR424_FAMILY in fam or MIR503_FAMILY in fam:
                context_data.append(record)

df_context = pd.DataFrame(context_data)
print(f"  Context score entries for target families: {len(df_context)}")
if len(df_context) > 0:
    print(f"  Columns: {list(df_context.columns)}")
    print(df_context.head(3).to_string())

# ============================================================
# Step 1-3: hg19 → hg38 Liftover
# ============================================================
print("\n[Step 1-3] Lifting over hg19 → hg38...")

def liftover_bed(df, label, chain_file='ref/hg19ToHg38.over.chain.gz',
                 liftover_bin='ref/liftOver'):
    """DataFrame의 hg19 좌표를 hg38으로 변환"""
    with tempfile.NamedTemporaryFile(mode='w', suffix='.bed', delete=False) as tmp_in:
        for i, row in df.iterrows():
            tmp_in.write(f"{row['chrom_hg19']}\t{row['start_hg19']}\t{row['end_hg19']}\t"
                        f"{i}\t{row['score']}\t{row['strand']}\n")
        tmp_in_path = tmp_in.name

    tmp_out_path = tmp_in_path + '.out'
    tmp_unmap_path = tmp_in_path + '.unmap'

    cmd = [liftover_bin, tmp_in_path, chain_file, tmp_out_path, tmp_unmap_path]
    result = subprocess.run(cmd, capture_output=True, text=True)

    # 결과 파싱
    hg38_coords = {}
    if os.path.exists(tmp_out_path):
        with open(tmp_out_path) as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 4:
                    idx = int(parts[3])
                    hg38_coords[idx] = {
                        'chrom': parts[0],
                        'start': int(parts[1]),
                        'end': int(parts[2]),
                        'strand': parts[5] if len(parts) > 5 else '.'
                    }

    # 매핑되지 않은 항목 확인
    unmapped = 0
    if os.path.exists(tmp_unmap_path):
        with open(tmp_unmap_path) as f:
            unmapped = sum(1 for l in f if not l.startswith('#'))

    print(f"  {label}: {len(hg38_coords)} lifted over, {unmapped} unmapped")

    # cleanup
    for f in [tmp_in_path, tmp_out_path, tmp_unmap_path]:
        try:
            os.unlink(f)
        except:
            pass

    return hg38_coords

coords_424 = liftover_bed(df_424, "miR-424")
coords_503 = liftover_bed(df_503, "miR-503")

# hg38 좌표를 DataFrame에 추가
def add_hg38_coords(df, coords_dict):
    df = df.copy()
    df['chrom'] = df.index.map(lambda i: coords_dict.get(i, {}).get('chrom', 'NA'))
    df['start'] = df.index.map(lambda i: coords_dict.get(i, {}).get('start', -1))
    df['end'] = df.index.map(lambda i: coords_dict.get(i, {}).get('end', -1))
    return df[df['chrom'] != 'NA'].reset_index(drop=True)

df_424 = add_hg38_coords(df_424, coords_424)
df_503 = add_hg38_coords(df_503, coords_503)

print(f"  miR-424 sites after liftover: {len(df_424)}")
print(f"  miR-503 sites after liftover: {len(df_503)}")

# ============================================================
# Step 1-4: miRDB v6 predictions 통합
# ============================================================
print("\n[Step 1-4] Integrating miRDB v6 predictions...")

# miRDB 파일 파싱 (miRNA, RefSeq_ID, Score)
mirdb_424 = {}
mirdb_503 = {}
with gzip.open('data/binding_sites/mirdb_v6_predictions.txt.gz', 'rt') as f:
    for line in f:
        parts = line.strip().split('\t')
        if len(parts) < 3:
            continue
        mirna, refseq, score = parts[0], parts[1], float(parts[2])
        if mirna == 'hsa-miR-424-5p':
            mirdb_424[refseq] = score
        elif mirna == 'hsa-miR-503-5p':
            mirdb_503[refseq] = score

print(f"  miRDB miR-424-5p targets (all scores): {len(mirdb_424)}")
print(f"  miRDB miR-503-5p targets (all scores): {len(mirdb_503)}")
print(f"  miRDB miR-424-5p high-confidence (≥70): {sum(1 for s in mirdb_424.values() if s >= 70)}")
print(f"  miRDB miR-503-5p high-confidence (≥70): {sum(1 for s in mirdb_503.values() if s >= 70)}")

# Save miRDB data for later use
pd.DataFrame({'refseq': list(mirdb_424.keys()),
              'mirdb_score': list(mirdb_424.values()),
              'mirna': 'hsa-miR-424-5p'}).to_csv(
    'data/binding_sites/mirdb_mir424.tsv', sep='\t', index=False)

pd.DataFrame({'refseq': list(mirdb_503.keys()),
              'mirdb_score': list(mirdb_503.values()),
              'mirna': 'hsa-miR-503-5p'}).to_csv(
    'data/binding_sites/mirdb_mir503.tsv', sep='\t', index=False)

# ============================================================
# Step 1-5: Tier 분류 및 최종 BED 파일 생성
# ============================================================
print("\n[Step 1-5] Assigning tiers and generating final BED files...")

def assign_tier(row, mirdb_dict_high):
    """
    Tier 1: 8mer 또는 7mer-m8 site (TargetScan)
    Tier 2: 7mer-A1 site
    Tier 3: 6mer 또는 기타
    """
    site_type = row.get('site_type', '')
    gene = row.get('gene', '')

    # miRDB high confidence 여부 (별도 컬럼으로 표시)
    if site_type in ('8mer', '7mer-m8'):
        return 1
    elif site_type == '7mer-A1':
        return 2
    else:
        return 3

def generate_final_bed(df, mirdb_dict, mirna_label, outfile):
    """최종 BED 파일 생성"""
    df = df.copy()
    df['tier'] = df.apply(lambda r: assign_tier(r, mirdb_dict), axis=1)

    # BED 컬럼: chr, start, end, name(gene:mirna:site_type:tier), score, strand
    bed_rows = []
    for _, row in df.iterrows():
        name = f"{row['gene']}:{mirna_label}:{row['site_type']}:Tier{row['tier']}"
        bed_rows.append([
            row['chrom'], row['start'], row['end'],
            name, row['score'], row['strand'],
            row['site_type'], row['tier'], row['gene']
        ])

    bed_df = pd.DataFrame(bed_rows, columns=[
        'chrom', 'start', 'end', 'name', 'ts_score', 'strand',
        'site_type', 'tier', 'gene'
    ])

    # 정렬
    bed_df = bed_df.sort_values(['chrom', 'start']).reset_index(drop=True)

    # BED 형식으로 저장
    bed_df[['chrom', 'start', 'end', 'name', 'ts_score', 'strand']].to_csv(
        outfile, sep='\t', header=False, index=False
    )

    # 상세 TSV도 저장
    tsv_outfile = outfile.replace('.bed', '_detailed.tsv')
    bed_df.to_csv(tsv_outfile, sep='\t', index=False)

    print(f"  {mirna_label}: {len(bed_df)} sites → {outfile}")
    print(f"    Tier 1 (8mer/7mer-m8): {(bed_df['tier']==1).sum()}")
    print(f"    Tier 2 (7mer-A1):       {(bed_df['tier']==2).sum()}")
    print(f"    Tier 3 (6mer/other):    {(bed_df['tier']==3).sum()}")
    print(f"    Unique genes:            {bed_df['gene'].nunique()}")

    return bed_df

df_424_final = generate_final_bed(
    df_424, mirdb_424, 'miR-424-5p',
    'data/binding_sites/mir424_binding_sites_hg38.bed'
)

df_503_final = generate_final_bed(
    df_503, mirdb_503, 'miR-503-5p',
    'data/binding_sites/mir503_binding_sites_hg38.bed'
)

# ============================================================
# Step 1-6: 통합 DB 생성
# ============================================================
print("\n[Step 1-6] Creating integrated binding site database...")

df_424_final['mirna'] = 'hsa-miR-424-5p'
df_424_final['seed_family'] = MIR424_FAMILY
df_503_final['mirna'] = 'hsa-miR-503-5p'
df_503_final['seed_family'] = MIR503_FAMILY

df_combined = pd.concat([df_424_final, df_503_final], ignore_index=True)

# Dual target 유전자 (miR-424와 miR-503 모두의 표적)
genes_424 = set(df_424_final['gene'])
genes_503 = set(df_503_final['gene'])
dual_genes = genes_424 & genes_503
print(f"  Dual target genes (both miR-424 and miR-503): {len(dual_genes)}")
print(f"  miR-424 only: {len(genes_424 - genes_503)}")
print(f"  miR-503 only: {len(genes_503 - genes_424)}")

df_combined['is_dual_target'] = df_combined['gene'].isin(dual_genes)
df_combined.to_csv('data/binding_sites/binding_site_db.tsv', sep='\t', index=False)

print(f"\n  Combined DB: {len(df_combined)} total sites")
print(f"  Saved: data/binding_sites/binding_site_db.tsv")

# ============================================================
# 요약 리포트
# ============================================================
print("\n" + "=" * 70)
print("PHASE 1 SUMMARY")
print("=" * 70)
print(f"\nhsa-miR-424-5p (miR-322 human counterpart):")
print(f"  Seed family: {MIR424_FAMILY}")
print(f"  Seed+m8 sequence: AGCAGCA")
print(f"  Total binding sites (hg38): {len(df_424_final)}")
print(f"  Unique target genes: {df_424_final['gene'].nunique()}")
print(f"  miRDB v6 targets (all): {len(mirdb_424)}")

print(f"\nhsa-miR-503-5p:")
print(f"  Seed family: {MIR503_FAMILY}")
print(f"  Seed+m8 sequence: AGCAGCG")
print(f"  Total binding sites (hg38): {len(df_503_final)}")
print(f"  Unique target genes: {df_503_final['gene'].nunique()}")
print(f"  miRDB v6 targets (all): {len(mirdb_503)}")

print(f"\nDual target genes: {len(dual_genes)}")
print("\nOutput files:")
for f in ['data/binding_sites/mir424_binding_sites_hg38.bed',
          'data/binding_sites/mir503_binding_sites_hg38.bed',
          'data/binding_sites/binding_site_db.tsv',
          'data/binding_sites/mirdb_mir424.tsv',
          'data/binding_sites/mirdb_mir503.tsv']:
    if os.path.exists(f):
        size = os.path.getsize(f)
        print(f"  ✓ {f} ({size/1024:.1f} KB)")
    else:
        print(f"  ✗ {f} (MISSING)")

print("\nPhase 1 COMPLETE.")
