# TCGA Controlled Data 보안 정책

## 데이터 분류

| 데이터 | 분류 | 공유 가능 여부 |
|--------|------|---------------|
| WGS MuTect2 MAF (`data/tcga_maf/wgs_mutect2/`) | **Controlled** | ❌ 절대 불가 |
| GDC Access Token (`data/tcga_maf/gdc-token.txt`) | **Controlled** | ❌ 절대 불가 |
| WXS Masked MAF (`data/tcga_maf/wxs_masked/`) | Open | ✅ 가능 |
| RNA-seq raw counts (`data/tcga_rnaseq/`) | Open | ✅ 가능 (단, PHI 주의) |
| 분석 결과 유전자 목록 (`results/priority_genes_final.tsv`) | 파생 데이터 | ✅ 가능 (집계) |
| 분석 코드 (`scripts/`) | 코드 | ✅ 가능 |

## 파일 권한 규칙

```
data/tcga_maf/wgs_mutect2/  → 700 (디렉토리), 600 (파일)
data/tcga_maf/gdc-token.txt → 600
logs/download_wgs_mutect2.log → 600
```

## 금지 사항

- Controlled 파일을 GitHub/GitLab 등 원격 저장소에 push
- Controlled 파일을 클라우드 스토리지(Dropbox, Google Drive 등)에 업로드
- 네트워크를 통한 Controlled 데이터 전송
- 개인 식별 정보(case ID, sample barcode) 포함된 결과물 공유
- GDC 토큰 타인과 공유

## 보안 유지 명령어

```bash
# 다운로드 완료 후 권한 재확인
bash scripts/secure_controlled_data.sh

# Controlled 파일이 git staging에 포함되었는지 확인
git status --short | grep wgs_mutect2
git status --short | grep gdc-token

# 권한 상태 확인
find data/tcga_maf/wgs_mutect2 -type f ! -perm 600
```

## dbGaP 협약 준수

이 데이터는 dbGaP(phs000178 등) 협약에 따라 접근이 승인된 연구자만 사용 가능합니다.
- 데이터 사용 목적: 승인된 연구 프로젝트 내에서만
- 데이터 공유: 동일 프로젝트 승인된 연구원 간에만
- 분석 결과 발표: 개인 식별 불가능한 집계 통계만 가능
