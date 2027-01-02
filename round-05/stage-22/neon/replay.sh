#!/usr/bin/env bash
set -euo pipefail
MODE="${1:---verify}"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$ROOT"

if [[ "$MODE" == "--verify" ]]; then
  echo "[1/5] Verifying Stage 22 shared manifest..."
  (cd round-05/stage-22/shared && sha256sum --quiet -c MANIFEST.sha256)
  echo "[2/5] Verifying all 4 Stage 22 Neon seals..."
  sha256sum --quiet -c round-05/stage-22/neon/seal_A_prereg.txt
  sha256sum --quiet -c round-05/stage-22/neon/seal_A_final.txt
  sha256sum --quiet -c round-05/stage-22/neon/seal_B_prereg.txt
  sha256sum --quiet -c round-05/stage-22/neon/seal_final.txt
  echo "[3/5] Verifying frozen B2 forecast digest..."
  sha256sum --quiet -c round-05/stage-22/neon/data/b2_frozen_forecast.sha256
  echo "[4/5] Checking numeric & link audit tables..."
  PYTHONDONTWRITEBYTECODE=1 python3 -c "import pandas as pd; dn=pd.read_csv('round-05/stage-22/neon/data/report_numeric_audit.csv'); dl=pd.read_csv('round-05/stage-22/neon/data/report_link_audit.csv'); assert dn['ok'].all() and (dl['exists']==1).all(); print(f'Audits OK: numeric={len(dn)}/{len(dn)}, links={len(dl)}/{len(dl)}')"
  echo "[5/5] PASS: Stage 22 Neon archive fully verified."
elif [[ "$MODE" == "--full" ]]; then
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/run_s22_a.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/fix_s21_s20_reports_v2.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/make_b2_forecast.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/run_s22_b.py --mode preflight
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/run_s22_b.py --mode run_wave --start-idx 0 --end-idx 72 --workers 4
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/run_s22_b.py --mode verify_old_refs
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/analyze_s22_b_v2.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/plot_s22.py
  PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python3 round-05/stage-22/neon/src/build_and_verify_reports.py
else
  echo "Usage: bash round-05/stage-22/neon/replay.sh [--verify|--full]" >&2
  exit 1
fi
