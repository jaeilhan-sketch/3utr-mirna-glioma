#!/usr/bin/env python3
"""
Phase 1-3 & 1-4: GENCODE v47 3'UTR BED 생성 + Context Score 통합 + 결합 부위 검증
===================================================================================
입력:
  - ref/gencode.v47.basic.annotation.gtf.gz
  - data/binding_sites/mir424_binding_sites_hg38.bed
  - data/binding_sites/mir503_binding_sites_hg38.bed
  - data/binding_sites/ts_context_scores.zip
  - data/binding_sites/mirdb_mir424.tsv / mirdb_mir503.tsv

출력:
  - ref/gencode_v47_3utr_merged.bed
  - data/binding_sites/mir424_binding_sites_hg38_final.bed
  - data/binding_sites/mir503_binding_sites_hg38_final.bed
  - data/binding_sites/binding_site_db_final.tsv
"""

import os, sys, gzip, zipfile, subprocess
import pandas as pd
import numpy as np
import warnings
warnings.filterwarnings('ignore')

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(BASE)

print("=" * 70)
print("Phase 1-3 & 1-4: GENCODE 3'UTR + Context Scores + Validation")
print("=" * 70)

# ============================================================
# Step 1: GENCODE v47 GTF → 3'UTR BED 파일 생성
# GENCODE v47 basic annotation uses "UTR" (not "three_prime_utr")
# → 3'UTR 판별: CDS 위치 기준 (+ strand: UTR > CDS end, - strand: UTR < CDS start)
# ============================================================
print("\n[Step 1] Parsing GENCODE v47 3'UTR annotations...")
print("  (GENCODE v47 uses 'UTR' feature; classifying 3'UTR by CDS position)")

# transcript별 CDS 범위 및 UTR 수집
transcript_cds = {}   # transcript_id -> (min_cds_start, max_cds_end)
transcript_utr = {}   # transcript_id -> list of (chrom, start, end, strand, gene_id, gene_name, gene_type)
gene_info = {}

with gzip.open('ref/gencode.v47.basic.annotation.gtf.gz', 'rt') as f:
    for line in f:
        if line.startswith('#'):
            continue
        parts = line.strip().split('\t')
        if len(parts) < 9:
            continue

        feature = parts[2]
        if feature not in ('CDS', 'UTR', 'gene'):
            continue

        chrom = parts[0]
        start = int(parts[3]) - 1  # 0-based
        end = int(parts[4])
        strand = parts[6]
        attrs_raw = parts[8]

        # 표준 염색체만
        if not (chrom.startswith('chr') and
                (chrom[3:].isdigit() or chrom[3:] in ['X', 'Y', 'M'])):
            continue

        # 속성 파싱 (간소화)
        attr_dict = {}
        for attr in attrs_raw.split(';'):
            attr = attr.strip()
            if ' ' in attr:
                k, v = attr.split(' ', 1)
                attr_dict[k] = v.strip('"')

        gene_id = attr_dict.get('gene_id', '').split('.')[0]
        gene_name = attr_dict.get('gene_name', gene_id)
        transcript_id = attr_dict.get('transcript_id', '').split('.')[0]
        gene_type = attr_dict.get('gene_type', '')

        if feature == 'gene':
            gene_info[gene_id] = {'gene_name': gene_name, 'gene_type': gene_type}
            continue

        if feature == 'CDS':
            if transcript_id not in transcript_cds:
                transcript_cds[transcript_id] = [start, end]
            else:
                transcript_cds[transcript_id][0] = min(transcript_cds[transcript_id][0], start)
                transcript_cds[transcript_id][1] = max(transcript_cds[transcript_id][1], end)

        elif feature == 'UTR':
            if transcript_id not in transcript_utr:
                transcript_utr[transcript_id] = []
            transcript_utr[transcript_id].append(
                (chrom, start, end, strand, gene_id, gene_name, gene_type))

print(f"  Transcripts with CDS: {len(transcript_cds)}")
print(f"  Transcripts with UTR: {len(transcript_utr)}")

# 3'UTR 판별
threeutr_records = []
for transcript_id, utrs in transcript_utr.items():
    if transcript_id not in transcript_cds:
        continue  # CDS 없으면 skip
    cds_min, cds_max = transcript_cds[transcript_id]
    for (chrom, start, end, strand, gene_id, gene_name, gene_type) in utrs:
        is_3utr = False
        if strand == '+' and start >= cds_max:
            is_3utr = True
        elif strand == '-' and end <= cds_min:
            is_3utr = True
        if is_3utr:
            threeutr_records.append({
                'chrom': chrom,
                'start': start,
                'end': end,
                'gene_id': gene_id,
                'gene_name': gene_name,
                'transcript_id': transcript_id,
                'strand': strand,
                'gene_type': gene_type,
                'length': end - start,
            })

df_3utr = pd.DataFrame(threeutr_records)
print(f"  Raw 3'UTR records: {len(df_3utr)}")
print(f"  Unique genes: {df_3utr['gene_id'].nunique()}")
print(f"  Gene types:\n{df_3utr['gene_type'].value_counts().head(5).to_string()}")

# protein_coding 유전자만
df_3utr_pc = df_3utr[df_3utr['gene_type'] == 'protein_coding'].copy()
print(f"\n  Protein-coding 3'UTR records: {len(df_3utr_pc)}")
print(f"  Protein-coding genes: {df_3utr_pc['gene_id'].nunique()}")

# ============================================================
# Step 2: 유전자별 3'UTR merge (longest 3'UTR per gene)
# ============================================================
print("\n[Step 2] Merging 3'UTR per gene (union of all transcript 3'UTRs)...")

# 유전자별로 모든 transcript의 3'UTR을 합집합으로 병합
def merge_3utr_for_gene(group):
    """유전자의 모든 transcript 3'UTR을 merge하여 최대 커버리지 확보"""
    merged = []
    intervals = sorted(zip(group['start'].values, group['end'].values))

    current_start, current_end = intervals[0]
    for start, end in intervals[1:]:
        if start <= current_end:  # 겹침
            current_end = max(current_end, end)
        else:
            merged.append((current_start, current_end))
            current_start, current_end = start, end
    merged.append((current_start, current_end))
    return merged

merged_records = []
for (gene_id, chrom, strand), group in df_3utr_pc.groupby(
        ['gene_id', 'chrom', 'strand']):
    gene_name = group['gene_name'].iloc[0]
    merged_intervals = merge_3utr_for_gene(group)
    for i, (start, end) in enumerate(merged_intervals):
        merged_records.append({
            'chrom': chrom,
            'start': start,
            'end': end,
            'gene_id': gene_id,
            'gene_name': gene_name,
            'strand': strand,
            'length': end - start,
            'segment_idx': i,
        })

df_3utr_merged = pd.DataFrame(merged_records)
df_3utr_merged = df_3utr_merged.sort_values(['chrom', 'start']).reset_index(drop=True)

print(f"  Merged 3'UTR segments: {len(df_3utr_merged)}")
print(f"  Unique genes: {df_3utr_merged['gene_id'].nunique()}")
print(f"  Total 3'UTR length: {df_3utr_merged['length'].sum() / 1e6:.1f} Mb")
print(f"  Median 3'UTR segment length: {df_3utr_merged['length'].median():.0f} bp")

# BED 파일 저장
bed_out = 'ref/gencode_v47_3utr_merged.bed'
df_3utr_merged[['chrom', 'start', 'end', 'gene_name', 'length', 'strand']].to_csv(
    bed_out, sep='\t', header=False, index=False
)
# 상세 버전 (gene_id 포함)
df_3utr_merged.to_csv(
    'ref/gencode_v47_3utr_merged_detailed.tsv', sep='\t', index=False
)
print(f"  Saved: {bed_out}")

# ============================================================
# Step 3: TargetScan Context Scores 파싱 (human, hsa only)
# ============================================================
print("\n[Step 3] Parsing TargetScan context scores (human only)...")

context_scores_424 = {}  # (gene_symbol, transcript_id, utr_start) -> scores
context_scores_503 = {}

with zipfile.ZipFile('data/binding_sites/ts_context_scores.zip') as zf:
    fname = zf.namelist()[0]
    with zf.open(fname) as f:
        header = f.readline().decode().strip().split('\t')
        # 컬럼 인덱스: Gene ID(0), Gene Symbol(1), Transcript ID(2),
        #              Gene Tax ID(3), miRNA(4), Site Type(5),
        #              UTR_start(6), UTR end(7), context++ score(8),
        #              context++ score percentile(9), weighted context++(10),
        #              weighted context++ percentile(11), Predicted relative KD(12)

        for line in f:
            parts = line.decode().strip().split('\t')
            if len(parts) < 9:
                continue
            try:
                tax_id = parts[3]
                mirna = parts[4]
                gene_symbol = parts[1]
                transcript_id = parts[2].split('.')[0]
                utr_start = int(parts[6]) if parts[6].isdigit() else -1
                context_score = float(parts[8]) if parts[8] else None
                weighted_score = float(parts[10]) if parts[10] else None
                site_type_code = parts[5]  # 1=8mer, 2=7mer-m8, 3=7mer-A1

                # 인간 (9606) 데이터만
                if tax_id != '9606':
                    continue

                key = (gene_symbol, transcript_id)
                score_data = {
                    'context_score': context_score,
                    'weighted_score': weighted_score,
                    'site_type_code': site_type_code,
                    'utr_start': utr_start,
                }

                if mirna == 'hsa-miR-424-5p':
                    if key not in context_scores_424:
                        context_scores_424[key] = []
                    context_scores_424[key].append(score_data)
                elif mirna == 'hsa-miR-503-5p':
                    if key not in context_scores_503:
                        context_scores_503[key] = []
                    context_scores_503[key].append(score_data)
            except Exception:
                continue

print(f"  hsa-miR-424-5p context scores: {len(context_scores_424)} (gene,transcript) pairs")
print(f"  hsa-miR-503-5p context scores: {len(context_scores_503)} (gene,transcript) pairs")

# Gene-level best context scores 요약
def get_gene_best_score(context_dict):
    gene_scores = {}
    for (gene, transcript), entries in context_dict.items():
        best = min(e['context_score'] for e in entries
                   if e['context_score'] is not None)
        best_weighted = min(e['weighted_score'] for e in entries
                            if e['weighted_score'] is not None)
        if gene not in gene_scores or best < gene_scores[gene]['best_context']:
            gene_scores[gene] = {
                'best_context': best,
                'best_weighted': best_weighted,
                'n_sites': len(entries)
            }
    return gene_scores

gene_ctx_424 = get_gene_best_score(context_scores_424)
gene_ctx_503 = get_gene_best_score(context_scores_503)
print(f"  miR-424 genes with context scores: {len(gene_ctx_424)}")
print(f"  miR-503 genes with context scores: {len(gene_ctx_503)}")

# context score 분포
scores_424 = [v['best_context'] for v in gene_ctx_424.values()]
scores_503 = [v['best_context'] for v in gene_ctx_503.values()]
print(f"  miR-424 context score range: {min(scores_424):.3f} ~ {max(scores_424):.3f}")
print(f"  miR-503 context score range: {min(scores_503):.3f} ~ {max(scores_503):.3f}")

# ============================================================
# Step 4: BED 파일을 GENCODE 3'UTR과 교차 검증 (bedtools intersect)
# ============================================================
print("\n[Step 4] Validating binding sites against GENCODE 3'UTR BED...")

BEDTOOLS = "/home/jaeil/miniforge3/envs/mirna_3utr/bin/bedtools"

def validate_binding_sites_in_3utr(binding_bed, utr_bed, label):
    """결합 부위가 실제 3'UTR 내에 있는지 검증"""
    out_in = f'/tmp/{label}_in_3utr.bed'
    out_out = f'/tmp/{label}_out_3utr.bed'

    # 3'UTR 내에 있는 결합 부위
    cmd_in = f"{BEDTOOLS} intersect -a {binding_bed} -b {utr_bed} -wa -u"
    cmd_out = f"{BEDTOOLS} intersect -a {binding_bed} -b {utr_bed} -wa -v"

    result_in = subprocess.run(cmd_in.split(), capture_output=True, text=True)
    result_out = subprocess.run(cmd_out.split(), capture_output=True, text=True)

    in_3utr = [l for l in result_in.stdout.strip().split('\n') if l]
    out_3utr = [l for l in result_out.stdout.strip().split('\n') if l]

    total = len(in_3utr) + len(out_3utr)
    print(f"  {label}: {len(in_3utr)}/{total} ({len(in_3utr)/total*100:.1f}%) sites within GENCODE 3'UTR")
    if len(out_3utr) > 0:
        print(f"    (Note: {len(out_3utr)} sites outside GENCODE 3'UTR - may be in non-coding genes or annotation differences)")

    return len(in_3utr), len(out_3utr)

in_424, out_424 = validate_binding_sites_in_3utr(
    'data/binding_sites/mir424_binding_sites_hg38.bed',
    'ref/gencode_v47_3utr_merged.bed',
    'miR-424'
)

in_503, out_503 = validate_binding_sites_in_3utr(
    'data/binding_sites/mir503_binding_sites_hg38.bed',
    'ref/gencode_v47_3utr_merged.bed',
    'miR-503'
)

# ============================================================
# Step 5: Context Score + miRDB score 통합하여 최종 DB 업데이트
# ============================================================
print("\n[Step 5] Integrating all scores into final binding site DB...")

df_db = pd.read_csv('data/binding_sites/binding_site_db.tsv', sep='\t')

# context score 추가
df_db['context_score'] = df_db.apply(
    lambda r: gene_ctx_424.get(r['gene'], {}).get('best_context', None)
    if r['mirna'] == 'hsa-miR-424-5p'
    else gene_ctx_503.get(r['gene'], {}).get('best_context', None),
    axis=1
)

df_db['weighted_context_score'] = df_db.apply(
    lambda r: gene_ctx_424.get(r['gene'], {}).get('best_weighted', None)
    if r['mirna'] == 'hsa-miR-424-5p'
    else gene_ctx_503.get(r['gene'], {}).get('best_weighted', None),
    axis=1
)

# miRDB score 추가 (RefSeq ID 없이 gene 이름으로는 직접 매핑 어려우므로 별도 파일로 관리)
# context score coverage 리포트
has_ctx = df_db['context_score'].notna().sum()
print(f"  Sites with context scores: {has_ctx}/{len(df_db)} ({has_ctx/len(df_db)*100:.1f}%)")

# 최종 DB 저장
df_db.to_csv('data/binding_sites/binding_site_db_final.tsv', sep='\t', index=False)
print(f"  Saved: data/binding_sites/binding_site_db_final.tsv")

# ============================================================
# Step 6: 유전자별 요약 통계
# ============================================================
print("\n[Step 6] Generating per-gene summary...")

def gene_summary(df, mirna_label, gene_ctx_dict):
    genes = df.groupby('gene').agg(
        n_sites=('site_type', 'count'),
        best_site_type=('tier', 'min'),  # tier 1 = 가장 좋은 site
        ts_max_score=('ts_score', 'max'),
        has_8mer=('site_type', lambda x: ('8mer' in x.values)),
        has_7mer_m8=('site_type', lambda x: ('7mer-m8' in x.values)),
    ).reset_index()

    genes['context_score'] = genes['gene'].map(
        lambda g: gene_ctx_dict.get(g, {}).get('best_context', None)
    )
    genes['weighted_context'] = genes['gene'].map(
        lambda g: gene_ctx_dict.get(g, {}).get('best_weighted', None)
    )
    genes['mirna'] = mirna_label
    return genes

summary_424 = gene_summary(
    df_db[df_db['mirna']=='hsa-miR-424-5p'], 'hsa-miR-424-5p', gene_ctx_424)
summary_503 = gene_summary(
    df_db[df_db['mirna']=='hsa-miR-503-5p'], 'hsa-miR-503-5p', gene_ctx_503)

summary_all = pd.concat([summary_424, summary_503], ignore_index=True)
summary_all.to_csv('data/binding_sites/gene_summary.tsv', sep='\t', index=False)
print(f"  Gene-level summary saved: data/binding_sites/gene_summary.tsv")
print(f"  miR-424 target genes with ≥Tier1 site: {(summary_424['best_site_type']==1).sum()}")
print(f"  miR-503 target genes with ≥Tier1 site: {(summary_503['best_site_type']==1).sum()}")

# ============================================================
# 최종 요약
# ============================================================
print("\n" + "=" * 70)
print("PHASE 1-3 & 1-4 SUMMARY")
print("=" * 70)

print(f"\nGENCODE v47 3'UTR:")
print(f"  Total 3'UTR segments (protein-coding): {len(df_3utr_merged)}")
print(f"  Unique protein-coding genes: {df_3utr_merged['gene_id'].nunique()}")

print(f"\nBinding site validation:")
print(f"  miR-424: {in_424} sites in GENCODE 3'UTR ({out_424} outside)")
print(f"  miR-503: {in_503} sites in GENCODE 3'UTR ({out_503} outside)")

print(f"\nFinal binding site DB statistics:")
for mirna in ['hsa-miR-424-5p', 'hsa-miR-503-5p']:
    sub = df_db[df_db['mirna']==mirna]
    print(f"  {mirna}:")
    print(f"    Total sites: {len(sub)}")
    print(f"    Tier 1 sites: {(sub['tier']==1).sum()}")
    print(f"    Unique genes: {sub['gene'].nunique()}")
    print(f"    With context score: {sub['context_score'].notna().sum()}")

print("\nOutput files:")
for f in [
    'ref/gencode_v47_3utr_merged.bed',
    'ref/gencode_v47_3utr_merged_detailed.tsv',
    'data/binding_sites/binding_site_db_final.tsv',
    'data/binding_sites/gene_summary.tsv',
]:
    if os.path.exists(f):
        size = os.path.getsize(f)
        print(f"  ✓ {f} ({size/1024:.1f} KB)")

print("\nPhase 1-3 & 1-4 COMPLETE.")
