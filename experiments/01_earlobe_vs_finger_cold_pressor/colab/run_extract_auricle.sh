#!/bin/bash
# Study 1 raw extraction on Google Colab: download Auricle v1.0.1 (if needed) and extract window features.
# Expects this repository unpacked at /content/repo. Output: study1_windows.csv.gz + study1_audit.csv
OUT=${1:-/content/out/study1}; mkdir -p $OUT
pip -q install wfdb >/dev/null 2>&1 || true
[ -f /content/auricle/RECORDS ] || bash /content/repo/experiments/01_earlobe_vs_finger_cold_pressor/colab/download_auricle.sh
cd /content/repo && PYTHONPATH=src python -u -m earlobe_ppg.auricle_extract --root /content/auricle --out $OUT
