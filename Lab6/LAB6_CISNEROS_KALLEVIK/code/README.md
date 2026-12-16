# Lab 6 — Network dynamics (CSN 2026-27)

Authors: Brisa Cisneros, Ida Kallevik

## How to run
From this `code/` folder:

```
Rscript run_all.R
```

`run_all.R` runs the scripts in order and ends with `sessionInfo()`. A full run takes about 40 min on 8 cores; most of it is the 50 replicates (`04`) and the fits on the noise-free exact curves (`05`). Slow results are cached in `results/*.rds`, and `07` and `08` only read them.

## Files
| Script | What it does | Output |
|---|---|---|
| `01_functions.R` | Simulators (`sim_growth`, `sim_nogrowth`), exact expectations (`exact_ba`, `exact_ra`, `exact_ng`), the 10 time-series models (`fit_ts`, `fit_cl`, AIC of the guide), the degree-distribution models (`fit_degdist`, `fit1`, AICc of Lab 2), `pmf_model`, `age_degree` | — |
| `02_validation.R` | Toy cases (hand vs exact vs Monte Carlo), graph invariants, model-selection recovery on synthetic series (iid and random-walk noise) and on samples of known distributions | `results/validation.rds` |
| `03_simulate_main.R` | Main run of BA, RA and NG (seed 2026); writes `../data/` | `results/main_runs.rds`, `../data/*.txt` |
| `04_replicates.R` | 50 replicates of each variant on 8 cores (L'Ecuyer streams); fits per replicate; mean and SD of the paths | `results/replicates.rds` |
| `05_analysis.R` | Model selection on the main run, on the mean of 50 runs and on the exact expectation; error table; summaries of the replicates; degree distributions; Spearman | `results/analysis.rds` |
| `06_m0_sweep.R` | Extra: m0 = 1, 2, 4 (20 replicates each) | `results/m0_sweep.rds` |
| `07_figures.R` | Figures 1–5 | `results/figures/*.pdf` |
| `08_tables.R` | Tables (csv + LaTeX rows) | `results/tables/*` |

## Data (`../data/`)
- `BA_degree_sequence.txt`, `RA_degree_sequence.txt`, `NG_degree_sequence.txt`: one degree per line at t_max = 1e5.
- `NG_degree_sequence_t1000.txt`, `NG_degree_sequence_t10000.txt`: NG at earlier times.
- `BA_timeseries_ti{1,10,100,1000}.txt`, `RA_timeseries_ti{...}.txt`: columns `t k` for t >= t_i.
- `NG_timeseries_vertex{1,10,100,1000}.txt`: columns `t k` for t = 1..t_max.

## Report ↔ code
| Report | Source |
|---|---|
| Table 1 (models) | guide |
| Table 2 (parameters) | `tab1_params` |
| Table 3 (validation a/b/c) | `tab2a_toy`, `tab2b_recovery`, `tab2c_dist_recovery` |
| Table 4 (ΔAIC main run) | `tab3_ts_main` |
| Table 5 (replicates, mean, exact) | `tab5_ts_reps` |
| Table 6 (parameters vs predictions) | `tab4_ts_params` |
| Table 7 (mean-field vs exact) | `tab6_error` |
| Table 8 (m0 sweep, incl. RA q) | `tab9_m0` |
| Table 9 (Spearman) | `tab10_spearman` |
| Table 10 (ΔAICc distributions) | `tab7_dd` |
| Table 11 (distribution parameters) | `tab8_dd_params` |
| Table 12 (answers) | written from Tables 4–11 |
| Table 13 (residual SD by blocks of t) | `tab12_resid_sd` |
| Table 14 (times) | `tab11_times` |
| Akaike weights quoted in the text | `tab13_akaike_w.csv` |
| Figures 1–5 | `fig1_ba_ts` … `fig5_degdist` |

## Environment
R 4.3.1, Windows 10, 8 logical cores. Packages: stats4 (base), VGAM 1.1.14, parallel (base), igraph 2.3.4 (only in `02`). Main seed `set.seed(2026)`; replicates `clusterSetRNGStream(cl, 2026)`; m0 sweep `clusterSetRNGStream(cl, 7)`.
