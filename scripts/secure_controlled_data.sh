#!/bin/bash
# Controlled data 보안 유지 스크립트
# 다운로드 완료 후 또는 주기적으로 실행

BASE=/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers
CONTROLLED_DIR=$BASE/data/tcga_maf/wgs_mutect2

echo "[$(date)] Securing controlled data files..."

# WGS 디렉토리 및 모든 하위 파일 권한 설정
find $CONTROLLED_DIR -type f -exec chmod 600 {} \;
find $CONTROLLED_DIR -type d -exec chmod 700 {} \;

# 토큰 파일 보호
chmod 600 $BASE/data/tcga_maf/gdc-token.txt 2>/dev/null

# 로그 보호 (controlled 다운로드 관련)
chmod 600 $BASE/logs/download_wgs_mutect2.log 2>/dev/null

# 결과 파일 중 controlled 데이터 직접 포함 가능성 있는 것들
chmod 600 $BASE/data/processed/*_wgs_*.* 2>/dev/null
chmod 600 $BASE/results/*_raw_mutations*.* 2>/dev/null

# 권한 상태 요약
echo "WGS files count:      $(find $CONTROLLED_DIR -name '*.maf.gz' | wc -l)"
echo "Unprotected files:    $(find $CONTROLLED_DIR -type f ! -perm 600 | wc -l)"
echo "[$(date)] Done."
