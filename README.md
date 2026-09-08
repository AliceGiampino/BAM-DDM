# BAM-DDM — Bayesian Additive Mixture Drift-Diffusion Model

Code for "A Bayesian Finite Mixture Drift Diffusion Model for Clustering
Learning Trajectories in Cognitive Data" (in submission, JRSSC).


## What is NOT included in this repo (on purpose)

- **Raw EEG data**: publicly available on OpenNeuro, dataset
  [ds002739](https://openneuro.org/datasets/ds002739). See
  `data-raw/README.md` for download instructions.

## Structure

```
BAM-DDM/
├── R/                        pure function libraries (sourced, never run alone)
│   ├── functions_DDM.R        sampler, DDM/race likelihood, MH/Gibbs updates
│   └── competitors.R          two-stage (k-means) and single-hier utilities
├── scripts/                    top-to-bottom executable scripts
│   ├── simulate_data_new.R      generates the 5 simulation-study scenarios
│   ├── fit_bamddm.R              build_hyper/init/run_bamddm_chain (fitting wrapper)
│   ├── run_simulation_study.R    30 replicates x 5 scenarios, resumable .rds saves
│   ├── analyze_results.R         loads the .rds files, computes ARI/RMSE/F1, produces PDF figures
│   ├── extract_eeg_features_ds002739.R   [MISSING — see note below]
│   ├── run_ddm_real.R            fits the BAM-DDM to the real ds002739 data
│   └── plot_sim_data.R           Fig. 1-2 of the paper (DDM illustration + simulated example)
├── data-raw/                    download instructions (no data version-controlled)
├── results/                      .RData/.rds outputs (gitignored)
├── figures/                      final .pdf figures (regenerable, gitignored)
└── paper/                        LaTeX source, .bib, images
```

## Setup

```r
# Required packages (see also sessionInfo.txt for exact versions)
install.packages(c(
  "Rcpp", "RcppArmadillo", "RcppProgress", "rgen",
  "ggplot2", "tidyr", "reshape2", "latex2exp", "RColorBrewer",
  "plyr", "tidyverse", "mvtnorm", "gtools", "LaplacesDemon",
  "rtdists", "MCMCpack", "rstan", "dplyr", "bayesm", "dirmult",
  "LearnBayes", "coda", "salso", "patchwork"
))
```

## Execution order

**Simulation study (Section 5 of the paper):**
1. `scripts/simulate_data_new.R` — generates the 5 scenarios (own_separated,
   own_weak, skewed_clusters, single_hier, continuous_trait)
2. `scripts/fit_bamddm.R` — fitting functions (sourced, not run standalone)
3. `scripts/run_simulation_study.R` — 30 replicates × 5 scenarios, computes
   ARI/RMSE/F1. **Expected runtime**: see Table 1 of the paper (~145 min/replicate
   for the default-size scenarios, ~409 min for `single_hier`).

**Real-data application (Section 6 of the paper):**
1. Download ds002739 following `data-raw/README.md`
2. `scripts/extract_eeg_features_ds002739.R` — extracts trial-by-trial
   CPP/N200/theta from the raw EEG traces (⚠️ script not yet in the repo,
   see note above)
3. `scripts/run_ddm_real.R` — fits the BAM-DDM to the real data. Reads
   data from `data-raw/` (override with `Sys.setenv(BAMDDM_DATA_DIR=...)`)
   and saves output to `results/` (override with `BAMDDM_RESULTS_DIR`).
   **Expected runtime**: ⚠️ depends heavily on the number of trials in the
   filtered dataset — in a reference run, ~35 min per 100 iterations out of
   10,000 total iterations (K=10), so several hours.  `scripts/plot_sim_data.R` — generates the illustrative figures (Fig. 1-2)

## Reproducibility notes

- Seed is fixed in every script (`set.seed(...)`), but MCMC sampling remains
  stochastic beyond the initial seed due to adaptive tuning of the proposal
  SDs during burn-in.
- The fitting priors (in `fit_bamddm.R::build_hyper()` for the simulation,
  in `run_ddm_real.R` for the application) are **deliberately different**
  from each other and from the data-generating values used to simulate the
  data — see Sections 5 and 6 of the paper for details.

## License

TBD before the repo is made public.
