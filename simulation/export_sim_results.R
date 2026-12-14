# =============================================================================
#  export_sim_results.R  —  build the public, lightweight copy of the
#  simulation results that is committed to the repository.
#
#  Run ONCE by the authors, on the machine that holds the replicate .rds
#  files (they are too large for the repository). Inputs:
#    - sim_analysis_v2/per_replicate_results.csv   (written by analyze_results.R)
#    - sim_results_v2/*.rds                         (only for the median PSMs)
#  Outputs (in results/simulation/):
#    - per_replicate.csv        one row per replicate, paper-facing names
#    - psm_median_<scenario>.csv  element-wise median PSM across replicates,
#                                 for Hierarchical and Singletons
#  Everything in the paper's Section 6 can then be reproduced from these
#  files alone with simulation/reproduce_simulation_results.R, without the .rds files.
# =============================================================================

RESULTS_DIR <- "sim_results_v2"                              # replicate .rds files
IN_CSV      <- "sim_analysis_v2/per_replicate_results.csv"   # from analyze_results.R
OUT_DIR     <- "results/simulation"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SCENARIO_LABELS <- c(own_separated = "Separated", own_weak = "Weak",
                     skewed_clusters = "Skewed", single_hier = "Hierarchical",
                     continuous_trait = "Singletons")

d <- read.csv(IN_CSV, stringsAsFactors = FALSE)

# ARI is not informative against the degenerate true partitions of
# Hierarchical (one cluster) and Singletons (N clusters): mclustcomp returns
# 0 or NaN there, with a warning. Store NA instead of a misleading number.
degenerate <- d$scenario %in% c("single_hier", "continuous_trait")
d$ARI_bamddm[degenerate]   <- NA
d$ARI_twostage[degenerate] <- NA

out <- data.frame(
  scenario      = unname(SCENARIO_LABELS[d$scenario]),
  replicate     = d$replicate,
  K_true        = d$K0_true,
  accuracy_sim  = d$accuracy_sim,          # simulated proportion correct
  mean_rt_sim   = d$mean_rt_sim,           # simulated mean RT (s)
  # cluster recovery
  ARI_bam       = d$ARI_bamddm,
  ARI_ts        = d$ARI_twostage,
  Khat_bam      = d$K_hat_bamddm,          # clusters in the salso point estimate
  Kocc_mean_bam = d$K_occ_mean_bamddm,     # posterior mean number of occupied components
  Khat_ts       = d$K_hat_twostage,
  # drift recovery
  RMSE_delta_zero = d$RMSE_delta_zero,     # trivial estimator delta = 0
  RMSE_delta_bam  = d$RMSE_delta_bamddm,
  RMSE_delta_ts   = d$RMSE_delta_twostage,
  RMSE_delta_sh   = d$RMSE_delta_hier,
  # non-decision time and boundary recovery
  RMSE_tau_bam  = d$RMSE_tau_bamddm,
  RMSE_tau_ts   = d$RMSE_tau_twostage,
  RMSE_tau_sh   = d$RMSE_tau_hier,
  RMSE_b_bam    = d$RMSE_b_bamddm,
  RMSE_b_sh     = d$RMSE_b_hier,
  # variable selection (PIP >= 0.5); TPR and F1 are NA where no covariate is active
  TPR_bam = d$TPR_bamddm, FPR_bam = d$FPR_bamddm, F1_bam = d$F1_bamddm,
  TPR_sh  = d$TPR_hier,   FPR_sh  = d$FPR_hier,   F1_sh  = d$F1_hier,
  # computation and mixing
  runtime_bam_min = d$runtime_bamddm_secs / 60,
  runtime_sh_min  = d$runtime_hier_secs / 60,
  ts_converged    = d$TS_converged,              # share of subjects whose TS fit converged
  frac_no_move    = d$frac_no_move,              # share of retained draws with no allocation change
  n_partitions    = d$unique_partitions_visited, # distinct partitions visited after burn-in
  stringsAsFactors = FALSE
)
num <- vapply(out, is.numeric, logical(1))
out[num] <- lapply(out[num], function(x) signif(x, 6))
out <- out[order(match(out$scenario, SCENARIO_LABELS), out$replicate), ]
write.csv(out, file.path(OUT_DIR, "per_replicate.csv"), row.names = FALSE, na = "")
cat("Wrote", nrow(out), "rows to", file.path(OUT_DIR, "per_replicate.csv"), "\n")

# ---- median PSMs (need the .rds files) ---------------------------------------
if (dir.exists(RESULTS_DIR)) {
  files <- list.files(RESULTS_DIR, pattern = "\\.rds$", full.names = TRUE)
  for (sc in c("single_hier", "continuous_trait")) {
    psms <- list()
    for (f in files[startsWith(basename(files), sc)]) {
      ci <- readRDS(f)$bamddm$ci_samples
      P  <- matrix(0, ncol(ci), ncol(ci))
      for (m in seq_len(nrow(ci))) P <- P + outer(ci[m, ], ci[m, ], "==")
      psms[[length(psms) + 1]] <- P / nrow(ci)
    }
    if (length(psms) == 0) next
    arr <- simplify2array(psms)
    med <- apply(arr, c(1, 2), median)
    write.csv(round(med, 4), file.path(OUT_DIR, sprintf("psm_median_%s.csv", SCENARIO_LABELS[sc])),
              row.names = FALSE)
    cat("Wrote median PSM for", SCENARIO_LABELS[sc], "(", length(psms), "replicates )\n")
  }
} else {
  message("Folder ", RESULTS_DIR, " not found: median PSMs not exported.")
}
