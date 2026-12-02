#!/usr/bin/env bash
# =====================================================================
# cli/run_pipeline.sh : jalankan pipeline end-to-end dari terminal (reproducibility)
#   bash cli/run_pipeline.sh            -> semua tahap
#   bash cli/run_pipeline.sh sql        -> hanya jalankan ulang SQL (view, rangkuman, ekspor CSV)
# Syarat: R (Rscript) dan sqlite3 (atau Python 3 sebagai pengganti sqlite3 untuk tahap sql).
# =====================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
DB="${AMR_DB:-db/amr_kp.sqlite}"
stage="${1:-all}"

run_sql() {
  echo ">> SQL: view, rangkuman, QC, ekspor CSV, cek integritas"
  python3 tools/run_sql.py "$DB"
}

case "$stage" in
  sql)  run_sql ;;
  all)
    Rscript R/run_all.R
    run_sql
    ;;
  *) echo "pakai: $0 [all|sql]"; exit 1 ;;
esac
echo "SELESAI."
