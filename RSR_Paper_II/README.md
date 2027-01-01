# Code for "When Can a Patient's Own Clinical Baseline Be Known: Recovered, Bounded or Not Identified?"

Igbiriki, Nelson Dorbo. Reference State Recovery (RSR), Paper II.

This folder reproduces the tables and figures of the paper: the four diagnosis tests on the open MIMIC-IV demo (sepsis, AKI, troponin, CA-125), the thyroid unit check, and the simulation checks in the Supplement. Paper 1 and its checks are in [`../RSR_Paper_I`](../RSR_Paper_I) and at https://doi.org/10.5281/zenodo.25627839.

## Quick start

```
pip install -r requirements.txt
python data/get_mimic_demo_meds.py          # about 10 MB, open access
bash reproduce_all.sh                        # writes everything to results/
```

The full run takes about 20 to 30 minutes on four cores. Each script can also be run alone (commands below).

## Data

The only patient data are the MIMIC-IV Clinical Database Demo, an open, de-identified 100-patient subset of MIMIC-IV, read in its MEDS form, version 0.0.1 (https://physionet.org/content/mimic-iv-demo-meds/0.0.1/). No credentialed data are used. `data/get_mimic_demo_meds.py` downloads it from PhysioNet's open bucket into `data/meds/`.

The demo is released under the Open Database License (ODbL) v1.0. A copy of the demo as downloaded, with its licence, is in `datasets/01_source_mimic_iv_demo_meds/`, so `bash reproduce_all.sh datasets/01_source_mimic_iv_demo_meds` runs without a download. The tables derived from it, including the per-stay and per-admission rows, are in `datasets/02_real_data_derived/` and are shared under the same ODbL terms.

`datasets/` holds every dataset behind the paper's tables: the source data, the tables derived from it, all simulated outputs (`03_simulated/`) and the published values recomputed for the thyroid check (`04_published_values/`). Its own README maps each file to a table or figure.

The simulations need no data. All are seeded.

## What reproduces what

| Paper item | Script (folder) | Output |
|---|---|---|
| Figure 1, Figure 2 | `experiments2.py` (simulations) | `fig_chain.png`, `fig_timeline.png` |
| Table 4, Table S5, Figure 3 (sepsis) | `sepsis_test.py`, `sepsis_summary_tables.py`, `figure3_sepsis_routes.py` (clinical/sepsis) | `sepsis_sensitivity.csv`, `routes_summary.csv`, `component_coverage.csv`, `qtest_and_error_vs_kreg.csv`, `figure3.png` |
| Sepsis simulation check | `sepsis_simulation.py` (clinical/sepsis) | `sepsis_simulation.csv` |
| Table 5 (AKI) | `flaw_tests.py`, `aki_routes.py` (clinical/aki_thyroid) | `aki_routes_summary.csv`, `aki_diagnosis_by_baseline.csv`, `aki_set_sensitivity.csv`, `aki_stage_by_imputed_baseline.csv` |
| Table 6 (pooled routes against Kreg in AKI, simulation) | `aki_pooled_routes.py` (clinical/aki_thyroid) | `table6_aki_pooled.csv` |
| Table 9 (thyroid units) | `flaw_tests.py` (clinical/aki_thyroid) | `thyroid_setpoint_unit_shift.csv` |
| Table 7, Figure 4 (troponin) | `troponin_analysis.py` (clinical/troponin) | `sim_route_scores.csv`, `sim_route_scores_by_baseline.csv`, `troponin_rsr_simulation.png` and the other troponin tables |
| Table 8, Figure 5 (CA-125) | `run_routes.py`, `ca125_tables.py`, `figure5_ca125_sensitivity.py` (clinical/ca125) | `routes_detection.csv`, `ca125_sensitivity.csv`, `ca125_specificity.csv`, `figure5.png` |
| Figure S1 | `experiments.py` | `fig_geometry.png` |
| Figure S2 | `exp5.py` | `fig_field.png` |
| Figure S3 | `figure_s3_decision_flow.py` | `fig_c_decision.png` |
| Figures S4 to S6 | `experiments.py` | `fig_ladder.png`, `fig_design.png`, `fig_wrong.png` |
| Figures S7, S8 | `experiments2.py` | `fig_learned.png`, `fig_wearable.png`, `fig_dose.png` |
| Figure S9 | `exp8.py` | `fig_bergman.png` |
| Figure S10 | `exp9.py` | `fig_bergman2.png` |
| Figure S11 | `exp12.py`, then `exp13.py` | `fig_channel.png` |
| Table S1 check, Table S11 | `experiments.py`, `experiments2.py`, `experiments3.py`, `exp4.py`, `exp6.py`, `exp7.py`, `mono.py` | `results*.json` |
| Table S12 | `exp14.py` | `results14.json` |
| Table S13 | `exp16.py` | `results16.json` |
| Table S15, Figure S12 | `example.py` (uses `exp16.py`) | `example_results.json`, `worked_example.png` |

`exp8b.py`, `exp9b.py`, `exp9c.py`, `exp10.py` and `exp11.py` are supporting checks on the two glucose-insulin models of Figures S9 and S10; they reuse `exp8.py` or `exp9.py`.

**Table S14 is not in this folder.** Its generator is not included yet. The table's numbers stand as reported in the paper.

## Running scripts one by one

Clinical tests (`MEDS` is the folder from `get_mimic_demo_meds.py`, `OUT` any output folder):

```
cd clinical/sepsis
python sepsis_test.py MEDS OUT
python sepsis_simulation.py OUT/sepsis_per_stay.csv OUT/sepsis_simulation.csv
python sepsis_summary_tables.py MEDS OUT
python figure3_sepsis_routes.py OUT/routes_summary.csv OUT/figure3.png

cd ../aki_thyroid
python flaw_tests.py MEDS OUT
python aki_routes.py MEDS OUT
python aki_pooled_routes.py OUT      # simulation, no data; about 9 minutes
# writes table6_aki_pooled.csv and the per-patient rows; the other summary CSVs in
# datasets/03_simulated/aki_pooled_vs_kreg/ were tabulated from those per-patient rows
# in the original analysis and are included as recorded

cd ../troponin
python troponin_analysis.py MEDS OUT

cd ../ca125
python run_routes.py OUT
python ca125_tables.py OUT
python figure5_ca125_sensitivity.py OUT/ca125_sensitivity.csv OUT/figure5.png
```

Simulations run from inside `simulations/` and write to `simulations/out/`. Run them in this order, because `exp7.py` reads `results4.json` and `exp13.py` reads `results12.json`:

```
cd simulations && mkdir -p out
python experiments.py out; python experiments2.py out; python experiments3.py out
python exp4.py out; python exp5.py; python exp6.py; python exp7.py; python mono.py; python exp14.py
python figure_s3_decision_flow.py
python exp8.py; python exp8b.py; python exp9.py; python exp9b.py; python exp9c.py
python exp10.py; python exp11.py; python exp12.py; python exp13.py
python exp16.py; python example.py
```

`exp16.py` and `example.py` write next to themselves.

## Checking a rerun

`expected_outputs/` holds the aggregate tables from a clean rerun on 31 December 2026 (versions in `requirements.txt`). Rerunning from a fresh download gives the same values: every clinical table matched the paper's files exactly, apart from one text field noted below. The simulation numbers in Tables S11 to S13 and S15 match the paper.

One deliberate change from the files used for the paper: in the troponin table `concurrent_validation_Q.csv`, the fault that multiplies every assay value by 1.25 is now named "assay recalibration ×1.25". The numbers are unchanged.

## Changes from the working scripts

The scripts are those used for the paper, with these edits only: data and output paths are command-line arguments instead of fixed folders; the troponin cells were joined into one script; the AKI pooled-routes simulation was taken out of a larger script that also simulated other conditions, keeping only its AKI part with the same seeds; four small scripts were added because no script had written those outputs before (`sepsis_summary_tables.py`, `ca125_tables.py`, `figure3_sepsis_routes.py`, `figure5_ca125_sensitivity.py`), and the decision-flow figure was split out of a larger plotting script; `Axes.boxplot(labels=)` became `tick_labels=` for current matplotlib.

## Licence

| What | Licence |
|---|---|
| The code in this folder | MIT (see [`LICENSE`](LICENSE)) |
| The manuscript (deposited on Zenodo on publication) | CC BY 4.0 |
| The MIMIC-IV demo data in `datasets/01_source_mimic_iv_demo_meds/` and the tables derived from them | Open Database License v1.0 (see [`datasets/01_source_mimic_iv_demo_meds/LICENSE.txt`](datasets/01_source_mimic_iv_demo_meds/LICENSE.txt)) |

The MIT licence covers the code only, not the data.
