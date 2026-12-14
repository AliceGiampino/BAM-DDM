# Simulation results (Section 6)

Lightweight copy of the simulation study output: 5 scenarios × 30 replicates.
The replicate `.rds` files (posterior draws) are not in the repository because
of their size. Everything reported in Section 6 can be reproduced from the
files in this folder with

```r
Rscript simulation/reproduce_simulation_results.R
```

which runs in seconds and writes the figures, `summary_by_scenario.csv` and
`runtime_table.tex` to `output/simulation/`.

These files were produced from the replicate `.rds` files with
`simulation/export_sim_results.R`. To regenerate everything from scratch, run
`simulation/run_simulation_study.R` (several days of computation), then
`simulation/analyze_results.R` and `simulation/export_sim_results.R`.

## `per_replicate.csv`

One row per replicate. BAM-DDM = `bam`, two-stage competitor = `ts`,
single-group hierarchical competitor = `sh`.

| Column | Meaning |
|---|---|
| `scenario` | Separated, Weak, Skewed, Hierarchical, Singletons |
| `replicate` | replicate index (1–30) |
| `K_true` | number of true clusters (1 in Hierarchical, N in Singletons) |
| `accuracy_sim`, `mean_rt_sim` | proportion correct and mean RT (s) of the simulated data |
| `ARI_bam`, `ARI_ts` | adjusted Rand index against the true partition; empty in Hierarchical and Singletons, where it is not informative. Small negative values mean agreement slightly below chance. |
| `Khat_bam` | clusters in the salso (Binder loss) point estimate |
| `Kocc_mean_bam` | posterior mean number of occupied mixture components |
| `Khat_ts` | clusters chosen by the two-stage procedure (silhouette) |
| `RMSE_delta_*` | RMSE of the subject-level drifts; `RMSE_delta_zero` is the trivial estimator δ = 0 |
| `RMSE_tau_*` | RMSE of the non-decision times |
| `RMSE_b_bam`, `RMSE_b_sh` | RMSE of the boundaries of each subject's cluster |
| `TPR_*`, `FPR_*`, `F1_*` | variable selection with PIP ≥ 0.5; TPR and F1 are empty in Singletons, where no covariate is active |
| `runtime_bam_min`, `runtime_sh_min` | wall-clock time of the BAM-DDM and SH chains (minutes) |
| `ts_converged` | share of subjects whose two-stage maximum-likelihood fit converged |
| `frac_no_move` | share of retained BAM-DDM draws in which no allocation changed |
| `n_partitions` | distinct partitions visited by the BAM-DDM chain after burn-in |

## `psm_median_Hierarchical.csv`, `psm_median_Singletons.csv`

Element-wise median, across the 30 replicates, of the BAM-DDM posterior
similarity matrix (subjects × subjects).
