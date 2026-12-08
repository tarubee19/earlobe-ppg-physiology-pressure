#!/bin/bash
# Experiment 3 raw extraction on Google Colab (CPU, ~10 min): selective Auricle download (73 records, SHA-256 checked)
# -> beat-level timing tables. Expects this repository cloned at /content/repo. Checkpointed per record: rerun to resume.
OUT=${1:-/content/drive/MyDrive/pressure_aware_ppg/auricle/pat_v2}
mkdir -p $OUT
pip -q install wfdb >/dev/null 2>&1 || true
cd /content/repo/experiments/03_earlobe_pat_bp_tracking
PYTHONPATH=src python -u -m auricle_pat.fetch --records data_derived/records_to_process.txt --out /content/auricle || { echo "DOWNLOAD FAILED: rerun"; exit 1; }
PYTHONPATH=src python -W ignore -u -m auricle_pat.extract --root /content/auricle --out $OUT --records data_derived/records_to_process.txt | tail -80
echo "records extracted: $(ls $OUT/beats | wc -l) / $(wc -l < data_derived/records_to_process.txt)"
echo "Copy $OUT/{beats,bp,segments,extract_log.csv} into data_derived/ to rerun the analysis on fresh extraction."
