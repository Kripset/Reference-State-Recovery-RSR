# Datasets for "When Can a Patient's Own Clinical Baseline Be Known: Recovered, Bounded or Not Identified?"

Igbiriki, Nelson Dorbo. Every number in the paper's tables comes from a file here.

## 01_source_mimic_iv_demo_meds
The only patient data used: the MIMIC-IV Clinical Database Demo in MEDS form, version 0.0.1
(100 de-identified patients), unchanged, as downloaded from
https://physionet.org/content/mimic-iv-demo-meds/0.0.1/. Open Database License v1.0 (LICENSE.txt).
Cite the data as follows:

- Johnson, A., Bulgarelli, L., Pollard, T., Horng, S., Celi, L. A., and Mark, R. (2023). MIMIC-IV Clinical Database Demo (version 2.2). PhysioNet. https://doi.org/10.13026/dp1f-ex47
- Johnson, A. E. W., Bulgarelli, L., Shen, L., et al. (2023). MIMIC-IV, a freely accessible electronic health record dataset. Scientific Data, 10, 1. https://doi.org/10.1038/s41597-022-01899-x
- van de Water, R. P., Steinberg, E., Wornow, M., Rockenschaub, P., and McDermott, M. (2025). MIMIC-IV demo data in the Medical Event Data Standard (MEDS) (version 0.0.1). PhysioNet. https://doi.org/10.13026/t2y8-ea41
- Pollard, T., Moody, B., Lehman, L.-W., Gow, B., Fernandes, C., Xie, C., Johnson, A., Mark, R., and Heldt, T. (2026). PhysioNet as a global platform for biomedical research. Nature Health, 1(8), 792 to 795. https://doi.org/10.1038/s44360-026-00096-z

The source files in `01_source_mimic_iv_demo_meds/` and the tables derived from them in `02_real_data_derived/` are made available under the Open Database License v1.0 (full text in `01_source_mimic_iv_demo_meds/LICENSE.txt`).

## 02_real_data_derived (computed from 01; ODbL applies)
- sepsis/: one row per suspected-infection ICU stay (83 stays, 59 patients): sepsis_per_stay.csv,
  routes_per_stay.csv; summaries behind Table 4, Figure 3 and Table S5 (routes_summary.csv,
  component_coverage.csv, qtest_and_error_vs_kreg.csv, sepsis_sensitivity.csv).
- aki/: one row per admission (124 admissions, 42 patients): aki_mimic_demo_per_admission.csv,
  aki_routes_per_admission.csv; summaries behind Table 5 and Table S6.
- troponin/: troponin T results by admission (106 admissions, 59 patients) and route calls (Table S8).

## 03_simulated
- sepsis/sepsis_simulation.csv: simulation check of the sepsis routes.
- troponin/: 4,000 simulated patients with chronic kidney disease (Table 7, Figure 4, Table S7).
- ca125/: CA-125 screening, 100,000 healthy women and 20,000 cancers per group (Table 8, Figure 5).
- aki_pooled_vs_kreg/: pooled routes against Kreg in AKI (Table 6). Per-patient estimates for
  8,000 patients without a fault (aki_pooled_per_patient.csv.gz) and 4,000 per fault
  (aki_pooled_faults_per_patient.csv.gz); summary tables aki_pooled_*.csv.
  Column key: R1 = Route 1 alone; R3 = old record with cohort drift (Routes 2+3);
  STRICT = all three routes, data only; PRIOR_norec = later data with Kreg, no old record;
  SHRINK = old record with Kreg; PRIOR = all three routes with Kreg. brk: none, record (old
  creatinine wrong by 5%), popshift (baseline above its covariate prediction), generation
  (creatinine generation falls 20% at onset). Values are log baselines; Y is the true value.
- supplementary_simulations/: results*.json behind Section S8 (Tables S11 to S13, S15,
  Figures S1 to S12); example_results.json is the worked example (Table S15, Figure S12).
  The output behind Table S14 is not included.

## 04_published_values
thyroid_setpoint_unit_shift.csv: the published set points of Leow and Goede (2014) recomputed
with FT4 in ng/dL and ng/L (Table 9).
