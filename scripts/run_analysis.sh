#!/usr/bin/env bash
# ============================================================
# 3'UTR Mutations in Glioma - 전체 분석 파이프라인 실행
# ============================================================
# 사용법:
#   bash scripts/run_analysis.sh [--skip-check] [--test]
#
# 옵션:
#   --skip-check   다운로드 완료 확인 건너뜀
#   --test         테스트 모드 (각 소스 10개 파일만)
# ============================================================

set -euo pipefail

BASE="/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers"
PYTHON="/home/jaeil/miniforge3/envs/mirna_3utr/bin/python"
LOG_DIR="$BASE/logs"
SCRIPTS="$BASE/scripts"

SKIP_CHECK=false
TEST_MODE=""

for arg in "$@"; do
    case $arg in
        --skip-check) SKIP_CHECK=true ;;
        --test)       TEST_MODE="--test" ;;
    esac
done

echo "================================================="
echo "3'UTR Mutation Analysis Pipeline"
echo "시작 시각: $(date)"
echo "================================================="

# ─── 다운로드 완료 확인 ───────────────────────────
if [ "$SKIP_CHECK" = false ]; then
    echo ""
    echo "[다운로드 상태 확인]"
    WXS_DONE=$(find "$BASE/data/tcga_maf/wxs_mutect2_annotated" -name "*.maf.gz" 2>/dev/null | wc -l)
    WGS_DONE=$(find "$BASE/data/tcga_maf/wgs_mutect2"           -name "*.vcf.gz" 2>/dev/null | wc -l)
    RSEQ_DONE=$(find "$BASE/data/tcga_rnaseq"                   -name "*.tsv"    2>/dev/null | wc -l)

    echo "  WXS Annotated MAF: $WXS_DONE / 1031"
    echo "  WGS VCF:           $WGS_DONE / 471"
    echo "  RNA-seq TSV:       $RSEQ_DONE / 925"

    GDC_PROCS=$(pgrep -c gdc-client 2>/dev/null || echo 0)
    if [ "$GDC_PROCS" -gt 0 ]; then
        echo ""
        echo "  ⚠️  gdc-client가 아직 실행 중 ($GDC_PROCS 프로세스)"
        echo "     다운로드가 완료된 파일로 분석을 진행하려면 --skip-check 옵션을 사용하세요."
        echo "     예: bash scripts/run_analysis.sh --skip-check"
        echo ""
        read -p "계속 진행하시겠습니까? (y/N): " answer
        if [[ ! "$answer" =~ ^[Yy]$ ]]; then
            echo "취소됨."
            exit 0
        fi
    fi
fi

# ─── 보안 확인 ───────────────────────────────────
echo ""
echo "[보안 설정 재확인]"
bash "$SCRIPTS/secure_controlled_data.sh" 2>&1 | tail -5
echo "  ✅ 보안 설정 확인 완료"

# ─── Phase 2: TCGA 변이 처리 ─────────────────────
echo ""
echo "[Phase 2] WXS MAF + WGS VCF 3'UTR 변이 처리..."
$PYTHON "$SCRIPTS/03_process_tcga_maf.py" $TEST_MODE \
    2>&1 | tee "$LOG_DIR/phase2_$(date +%Y%m%d_%H%M%S).log"

# Phase 2 출력 확인
if [ ! -f "$BASE/data/processed/glioma_binding_site_mutations.tsv" ]; then
    echo ""
    echo "  ℹ️  binding site 변이 없음 - 분석 가능한 파일이 부족할 수 있습니다."
    echo "      Phase 2 처리는 완료됨 (glioma_all_3utr_mutations.tsv 생성)"
else
    N_BS=$(wc -l < "$BASE/data/processed/glioma_binding_site_mutations.tsv")
    echo "  ✅ Binding site 변이 발견: $((N_BS-1))개"
fi

# ─── Phase 3: 유전자 수준 분석 ───────────────────
if [ -f "$BASE/data/processed/glioma_binding_site_mutations.tsv" ]; then
    echo ""
    echo "[Phase 3] 유전자 수준 De-repression Score 분석..."
    $PYTHON "$SCRIPTS/04_gene_level_analysis.py" \
        2>&1 | tee "$LOG_DIR/phase3_$(date +%Y%m%d_%H%M%S).log"
fi

# ─── 완료 요약 ───────────────────────────────────
echo ""
echo "================================================="
echo "분석 완료: $(date)"
echo ""
echo "결과 파일:"
ls -lh "$BASE/data/processed/"*.tsv 2>/dev/null || true
echo ""
ls -lh "$BASE/results/"*.tsv 2>/dev/null || echo "  (results/*.tsv 없음)"
echo "================================================="
