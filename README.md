# RSR: Reference State Recovery

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25663185.svg)](https://doi.org/10.5281/zenodo.25663185)

A system sits in a stable state. Something changes it once (a disease, damage, a fault), and only the changed system can be measured. Reference State Recovery asks what state the system would be in now if the change had never happened, and when that state can be recovered, bounded or not identified at all.

This repository holds the papers of the series with the code and data that reproduce them. Each paper has its own folder and its own README.

| Folder | Paper | What is in it |
|---|---|---|
| [`RSR_Paper_I/`](RSR_Paper_I) | **Paper I.** Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium (Version 2.1.0, [10.5281/zenodo.25663185](https://doi.org/10.5281/zenodo.25663185)) | The pure theory: LaTeX source, PDF, figures, every numerical check, the arXiv package and the Zenodo release scripts. |
| [`RSR_Paper_II/`](RSR_Paper_II) | **Paper II.** When Can a Patient's Own Clinical Baseline Be Known: Recovered, Bounded or Not Identified? | The four diagnosis tests on the open MIMIC-IV demo (sepsis, AKI, troponin, CA-125), the thyroid check, the simulations, and all datasets, open and simulated. |
| [`RSR_Paper_III/`](RSR_Paper_III) | **Paper III.** The Reconstruction Horizon and the Constitutional Baseline: How Long After Onset a Patient's Disease-Free Baseline Can Be Reconstructed in Reference State Recovery | The horizon simulations and their outputs. No patient data. |
| [`docs/`](docs) | | The project web page (GitHub Pages). |

## Reproduce

Each folder runs on its own from its own directory.

```bash
# Paper I: every closed-form check, compared byte for byte with the committed output
cd RSR_Paper_I/checks && python run_all_checks.py --skip-slow

# Paper II: all tables and figures, from the bundled open data (20 to 30 minutes)
cd RSR_Paper_II && pip install -r requirements.txt && bash reproduce_all.sh datasets/01_source_mimic_iv_demo_meds

# Paper III: the horizon simulations (about 2 minutes)
cd RSR_Paper_III && pip install -r requirements.txt && bash reproduce_all.sh
```

## Licences

| What | Licence |
|---|---|
| Paper I text and figures (`RSR_Paper_I/paper/`) | CC BY 4.0 ([`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt)) |
| Paper I code (`RSR_Paper_I/checks/`, `RSR_Paper_I/release/`) | Apache-2.0 ([`APACHE-LICENSE`](APACHE-LICENSE)) |
| Paper II and III code | MIT (the `LICENSE` file in each folder) |
| Paper II and III manuscripts (Zenodo, on publication) | CC BY 4.0 |
| MIMIC-IV demo data and tables derived from it (`RSR_Paper_II/datasets/`) | Open Database License v1.0 ([licence text](RSR_Paper_II/datasets/01_source_mimic_iv_demo_meds/LICENSE.txt)) |

[`NOTICE`](NOTICE) sets out the split. [`CITATION.cff`](CITATION.cff) gives the citation for Paper I, so GitHub shows a "Cite this repository" button.

## Cite

Igbiriki, N. D. (2026). Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium (Version 2.1.0). Zenodo. https://doi.org/10.5281/zenodo.25663185

The citations for Papers II and III, and for the MIMIC-IV demo data, are in their folders' READMEs.

## Contact

Nelson Dorbo Igbiriki. Questions and corrections: open an issue on this repository.
