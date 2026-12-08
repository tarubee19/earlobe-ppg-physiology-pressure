# Run from the repository root.
E1 := experiments/01_earlobe_vs_finger_cold_pressor
E2 := experiments/02_contact_pressure_ppg_response
E3 := experiments/03_earlobe_pat_bp_tracking
.PHONY: install test verify figures exp1 exp2 exp3 all

install:
	pip install -r requirements.txt

test:            ## unit tests for all three experiments
	PYTHONPATH=src pytest -q tests
	cd $(E3) && PYTHONPATH=src:tests pytest -q tests

verify:          ## independent recomputation of the headline results + README link/number check
	python scripts/verify_results.py
	cd $(E3) && python scripts/verify_results.py
	python scripts/check_readme.py

figures:
	python scripts/make_figures.py
	cd $(E3) && python -W ignore scripts/make_figures.py
	python scripts/make_overview_figures.py

exp1:            ## Experiment 1 statistics from the derived window table (~2 min)
	PYTHONPATH=src python -m earlobe_ppg.study1_analysis --windows $(E1)/results/study1_windows.csv.gz --out $(E1)/results

exp2:            ## Experiment 2 from the derived WF-PPG beat table (~6 min)
	PYTHONPATH=src python -m earlobe_ppg.study2_wf_pressure --prr $(E2)/data_derived --out $(E2)/results

exp3:            ## Experiment 3 gates and Phases 2-4 from the derived beat tables (~2.5 min)
	cd $(E3) && python -W ignore scripts/run_analysis.py --root data_derived --out results

all: test verify figures
