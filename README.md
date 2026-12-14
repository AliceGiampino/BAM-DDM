# BAM-DDM

Code for **"A Bayesian Finite Mixture Drift Diffusion Model for Clustering
Subjects on Evidence-Accumulation Dynamics"**.

The BAM-DDM models each choice as a race of independent single-boundary
Wiener accumulators (inverse Gaussian first-passage times) and clusters
subjects with an overfitted finite mixture on their drift rates, with
cluster-specific boundaries and spike-and-slab selection of subject-level
covariates. Everything is written in plain R.

## Structure

```
R/                          model code (sourced by every script)
  functions_DDM.R             race likelihood, exact simulator, MCMC sampler
  fit_bamddm.R                hyperparameters, initialisation, chain driver
  competitors.R               two-stage (TS) and single hierarchical (SH) models

simulation/                 simulation study (Section 6)
  simulate_data.R             data-generating scenarios
  run_simulation_study.R      5 scenarios x 30 replicates, BAM-DDM + TS + SH
  analyze_results.R           metrics, figures and tables from the replicate .rds files
  plot_variable_selection.R   variable-selection figure
  export_sim_results.R        writes the lightweight results/simulation/ files
  reproduce_simulation_results.R  all Section 6 results from results/simulation/
  plot_sim_data.R             Figure 7 (schematic accumulation paths)

real_data/                  application to OpenNeuro ds002739 (Section 5, Appendices C and D)
  01_build_behavioral_dataset.R
  02_extract_eeg_features.R
  03_run_bamddm_real.R        one chain per seed
  04_plot_real.R              figures of Section 5 and Appendix C
  05_run_competitors_real.R   TS and SH on the same data (Appendix D)

results/simulation/         per-replicate results of the simulation study
results/real_data/          partition, PSM, figure data and tables of the application
data-raw/                   how to obtain the raw data (no data in the repository)
figures/                    Figure 1 (hand-drawn) and Figure 7
```

All scripts are run from the repository root (open `BAM-DDM.Rproj`, or
`cd` into the folder and use `Rscript`).

## Requirements

R (>= 4.2) and the packages

```r
install.packages(c("dplyr", "tidyr", "tidyverse", "ggplot2", "RColorBrewer",
                   "salso", "clue", "mclustcomp", "R.matlab"))
```

`reproduce_simulation_results.R` needs base R only.

## Simulation study (Section 6)

**Quick reproduction (seconds).** The per-replicate metrics of the paper's
run are in `results/simulation/` (see its README). All figures, tables and
numbers of Section 6 are rebuilt with

```sh
Rscript simulation/reproduce_simulation_results.R   # -> output/simulation/
```

**Full re-run.** One BAM-DDM fit takes about 27 minutes on one core
(about 40 minutes in the Hierarchical scenario, N = 40); the whole study is
150 replicates x 3 models.

```r
source("simulation/run_simulation_study.R")
run_simulation_study(n_replicates = 30, results_dir = "sim_results_v2", n_cores = 8)
source("simulation/analyze_results.R")
analyze_results("sim_results_v2", "sim_analysis_v2")
```

Seeds depend only on scenario and replicate, so the simulated datasets are
identical on every machine; the fits can differ slightly across platforms
because of floating-point differences in the optimiser and the MCMC.

## Application (Section 5, Appendices C and D)

Data: OpenNeuro ds002739, see `data-raw/README.md`. Then, from the
repository root:

```sh
Rscript real_data/01_build_behavioral_dataset.R
Rscript real_data/02_extract_eeg_features.R
Rscript real_data/03_run_bamddm_real.R 332      # the results reported in the paper
Rscript real_data/04_plot_real.R 332            # figures of Section 5 and Appendix C
Rscript real_data/05_run_competitors_real.R 332 # TS, SH and the tables of Appendix D
```

Data and fits go to `data/`, figures and tables to `output/real_data/`
(both ignored by Git). The posterior draws are not in the repository because
of their size; the partition, the posterior similarity matrix, the data behind
every figure and the tables of the paper's run are in `results/real_data/`
(see its README), so the results can be checked without re-running the MCMC. Set `BAMDDM_RAW` and `BAMDDM_DATA` to use other
folders.

## License

MIT, see `LICENSE`.
