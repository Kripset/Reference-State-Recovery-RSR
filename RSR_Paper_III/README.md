# Code for "The Reconstruction Horizon and the Constitutional Baseline: How Long After Onset a Patient's Disease-Free Baseline Can Be Reconstructed in Reference State Recovery"

Igbiriki, Nelson Dorbo. Reference State Recovery (RSR), the reconstruction horizon note.

This folder reproduces the six figures and the simulation numbers of the note. No patient data are used; every simulation is seeded. Paper 1 and its checks are in [`../RSR_Paper_I`](../RSR_Paper_I) and at https://doi.org/10.5281/zenodo.25627839.

## Quick start

```
pip install -r requirements.txt
bash reproduce_all.sh          # about 2 minutes on four cores; writes simulations/out/
```

## What reproduces what

| Item in the note | Script | Output |
|---|---|---|
| Figure 1, horizon numbers in Section 4 (guaranteed horizon 1.5, 4.5, 7.5; set width 27.5, 18.5, 15.0; closed form 1.0, 3.5, 6.4) | `run_horizon.py` | `fig_horizon.png`, `horizon_results.json` |
| Figure 3, horizon from a cohort (median error 5.6% to 1.3% for 25 to 400 people; interval 5.21 to 5.63 against the true 5.64) | `run_horizon.py` | `fig_horizon_est.png`, `horizon_results.json` |
| Figure 2, parameter space of the growth constants | `exp6.py` | `fig_params.png` |
| Figure 4, one simulated person (86 points; relative width 0.17 at 1 year, 1.06 at 5 years) | `exp5.py` | `fig_traj.png`, `results5.json` (key `B`) |
| Figure 5, worked case (width along the third variable falls by 81% with one preserved row) | `exp4.py` | `fig_c_widths.png`, `results4.json` |
| Figure 6, singular values of the stacked alterations | `exp4.py` | `fig_c_scree.png` |

`experiments.py` and `experiments2.py` hold the shared model code. `run_horizon.py` calls the horizon experiment in `experiments2.py`; three other checks in that file share its seeded random stream and run first so the published numbers come out exactly. `exp4.py` and `exp5.py` also write a few extra figures and checks used elsewhere in the RSR series; the note does not use them.

Tables 1 to 4 are text tables and need no code.

## Checking a rerun

`datasets/` holds the results of a clean rerun on 31 December 2026 (versions in `requirements.txt`). The numbers above match the note.

## Licence

| What | Licence |
|---|---|
| The code and simulated outputs in this folder | MIT (see [`LICENSE`](LICENSE)) |
| The manuscript (deposited on Zenodo on publication) | CC BY 4.0 |
