.PHONY: install test verify figures study2 all
install:
	pip install -r requirements.txt
test:
	PYTHONPATH=src pytest -q tests
verify:
	python scripts/verify_results.py
figures:
	python scripts/make_figures.py
study1:  # from the derived window table (raw extraction: see colab/)
	PYTHONPATH=src python -m earlobe_ppg.study1_analysis --windows results/study1_auricle/study1_windows.csv.gz --out results/study1_auricle
study2:  # ~6 min
	PYTHONPATH=src python -m earlobe_ppg.study2_wf_pressure --prr inputs/wf_ppg --out results/study2_wf_pressure
all: test verify figures
