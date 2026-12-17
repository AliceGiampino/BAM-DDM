# =============================================================================
#  analyze_results.R  —  Load the saved replicates, compute the recovery
#  metrics and produce the figures and table of Section 6:
#    - ARI (Separated, Weak, Skewed) and number of clusters K-hat
#    - RMSE of drift, non-decision time and boundary
#    - variable selection: F1 and false-positive rate (F1 is undefined in
#      Singletons, where no covariate is active)
#    - median PSM of Hierarchical and Singletons, side by side
#    - BAM-DDM runtime table
#
#  All figures are PDF (vector, multi-page where relevant). pdf() takes
#  width/height in INCHES, not pixels -- sized accordingly below.
#
#  DISPLAY NAMES: internally, scenarios are still identified by their
#  original codenames (own_separated, own_weak, skewed_clusters,
#  single_hier, continuous_trait) -- this is what filtering, matching
#  against df$scenario / res$scenario, and replicate_filter keys rely on,
#  and it must match whatever the data-generation script wrote into the
#  saved .rds files. For anything the reader actually sees (plot titles,
#  the runtime tables), scenario_label() maps these to the paper's
#  scenario names: Separated, Weak, Skewed, Hierarchical, Singletons.
#  Models are labeled BAM-DDM / TS / SH.
# =============================================================================
#  Partition point estimate via salso (as in the paper) when available.
#  Extra columns: RMSE of the trivial estimator delta = 0 (benchmark), mean
#  posterior number of occupied clusters, simulated accuracy / mean RT,
#  fraction of converged TS fits.
# =============================================================================
library(mclustcomp)

ARI_VALID_SCENARIOS  <- c("own_separated", "own_weak", "skewed_clusters")
K1_TRUTH_SCENARIOS    <- c("single_hier")        # K0 = 1
NULL_TRUTH_SCENARIOS  <- c("continuous_trait")   # K0 = N, beta_k = 0 for all k
PSM_SCENARIOS          <- c("single_hier", "continuous_trait")

# -----------------------------------------------------------------------
#  Display-name mapping (paper-facing labels only; internal codenames
#  above are left untouched since they drive data matching).
# -----------------------------------------------------------------------

SCENARIO_LABELS <- c(
  own_separated    = "Separated",
  own_weak         = "Weak",
  skewed_clusters  = "Skewed",
  single_hier      = "Hierarchical",
  continuous_trait = "Singletons"
)

#' Map an internal scenario codename to its paper-facing display name.
#' Falls back to the raw codename if it isn't in the lookup table, so
#' this is always safe to call even on an unexpected/new scenario key.
scenario_label <- function(sc) {
  lbl <- SCENARIO_LABELS[sc]
  ifelse(is.na(lbl), sc, unname(lbl))
}

#' Scenarios present in df, in the paper's order (Separated, Weak, Skewed,
#' Hierarchical, Singletons) rather than the alphabetical order in which
#' list.files() returns the .rds files.
ordered_scenarios <- function(df) {
  c(intersect(names(SCENARIO_LABELS), unique(df$scenario)),
    setdiff(unique(df$scenario), names(SCENARIO_LABELS)))
}

# -----------------------------------------------------------------------
#  PSM + partition point-estimate
# -----------------------------------------------------------------------

compute_psm <- function(ci_samples) {
  M <- nrow(ci_samples); N <- ncol(ci_samples)
  psm <- matrix(0, N, N)
  for (m in 1:M) {
    cm <- ci_samples[m, ]
    psm <- psm + outer(cm, cm, FUN = "==")
  }
  psm / M
}

estimate_partition <- function(ci_samples, n_occupied_samples) {
  N <- ncol(ci_samples)
  if (requireNamespace("salso", quietly = TRUE)) {
    ci_hat <- as.integer(salso::salso(ci_samples, loss = "binder", maxNClusters = max(ci_samples)))
    return(list(ci_hat = ci_hat, k_hat = length(unique(ci_hat)), psm = compute_psm(ci_samples)))
  }
  k_hat <- as.integer(names(sort(table(n_occupied_samples), decreasing = TRUE))[1])
  k_hat <- max(1L, min(k_hat, N))

  psm <- compute_psm(ci_samples)
  if (k_hat == 1L) return(list(ci_hat = rep(1L, N), k_hat = 1L, psm = psm))

  hc <- hclust(as.dist(1 - psm), method = "average")
  list(ci_hat = as.integer(cutree(hc, k = k_hat)), k_hat = k_hat, psm = psm)
}

ari_score <- function(ci_true, ci_est) {
  as.numeric(mclustcomp::mclustcomp(as.integer(ci_true), as.integer(ci_est),
                                    types = "adjrand")$scores)
}

# -----------------------------------------------------------------------
#  Point-estimate recovery metrics
# -----------------------------------------------------------------------

rmse <- function(est, truth) sqrt(mean((as.numeric(est) - as.numeric(truth))^2, na.rm = TRUE))

pip_metrics <- function(pip_subject, true_gamma_subject, threshold = 0.5) {
  pred <- (pip_subject >= threshold) * 1
  tp <- sum(pred == 1 & true_gamma_subject == 1)
  fp <- sum(pred == 1 & true_gamma_subject == 0)
  fn <- sum(pred == 0 & true_gamma_subject == 1)
  tn <- sum(pred == 0 & true_gamma_subject == 0)
  tpr  <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  fpr  <- if ((fp + tn) > 0) fp / (fp + tn) else NA_real_
  prec <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
  f1   <- if (!is.na(prec) && !is.na(tpr) && (prec + tpr) > 0) 2 * prec * tpr / (prec + tpr) else NA_real_
  c(TPR = tpr, FPR = fpr, Precision = prec, F1 = f1)
}

# -----------------------------------------------------------------------
#  Per-replicate summary: BAM-DDM vs. both competitors
# -----------------------------------------------------------------------

summarize_replicate <- function(res) {
  truth <- res$truth; dims <- res$dims; N <- dims$N

  part <- estimate_partition(res$bamddm$ci_samples, res$bamddm$n_occupied_samples)
  # ARI is not informative against the degenerate true partitions of
  # single_hier (one cluster) and continuous_trait (N singletons): NA there.
  ari_ok       <- res$scenario %in% ARI_VALID_SCENARIOS
  ari_bamddm   <- if (ari_ok) ari_score(truth$ci, part$ci_hat) else NA_real_
  k_hat_bamddm <- part$k_hat

  true_b_subject     <- truth$b_subject                      # N x nX x R
  true_gamma_subject <- truth$gamma[truth$ci, , drop = FALSE]  # N x p

  rmse_delta_bamddm <- rmse(res$bamddm$posterior_mean_delta, truth$delta)
  rmse_tau_bamddm   <- rmse(res$bamddm$posterior_mean_tau, truth$tau)
  rmse_b_bamddm     <- rmse(res$bamddm$posterior_mean_b_subject, true_b_subject)
  rmse_delta_zero   <- rmse(0 * truth$delta, truth$delta)       # trivial benchmark
  pip_bamddm        <- pip_metrics(res$bamddm$PIP_subject, true_gamma_subject)

  ari_twostage   <- if (ari_ok) ari_score(truth$ci, res$two_stage$ci_hat) else NA_real_
  k_hat_twostage <- res$two_stage$K_hat
  delta_true_flat <- matrix(truth$delta, N, dims$nX * dims$R)
  rmse_delta_twostage <- rmse(res$two_stage$delta_hat, delta_true_flat)
  rmse_tau_twostage   <- rmse(res$two_stage$tau_hat, truth$tau)

  rmse_delta_hier <- rmse(res$single_hier$posterior_mean_delta, truth$delta)
  rmse_tau_hier   <- rmse(res$single_hier$posterior_mean_tau, truth$tau)
  rmse_b_hier     <- rmse(res$single_hier$posterior_mean_b_subject, true_b_subject)
  pip_hier        <- pip_metrics(res$single_hier$PIP_subject, true_gamma_subject)

  # mixing diagnostics, saved alongside everything else so they're
  # available for post-hoc analyses without re-reading every .rds again.
  ci <- res$bamddm$ci_samples
  M <- nrow(ci)
  frac_no_move <- if (M > 1) mean(vapply(2:M, function(m) all(ci[m, ] == ci[m - 1, ]), logical(1))) else NA_real_
  unique_partitions <- length(unique(apply(ci, 1, paste, collapse = "_")))

  data.frame(
    scenario = res$scenario, replicate = res$replicate, K0_true = truth$K0,
    accuracy_sim = truth$accuracy, mean_rt_sim = truth$mean_rt,
    ARI_bamddm = ari_bamddm, K_hat_bamddm = k_hat_bamddm,
    K_occ_mean_bamddm = mean(res$bamddm$n_occupied_samples),
    RMSE_delta_zero = rmse_delta_zero,
    RMSE_delta_bamddm = rmse_delta_bamddm,
    RMSE_tau_bamddm = rmse_tau_bamddm,
    RMSE_b_bamddm = rmse_b_bamddm,
    TPR_bamddm = pip_bamddm["TPR"], FPR_bamddm = pip_bamddm["FPR"], F1_bamddm = pip_bamddm["F1"],
    ARI_twostage = ari_twostage, K_hat_twostage = k_hat_twostage,
    RMSE_delta_twostage = rmse_delta_twostage, RMSE_tau_twostage = rmse_tau_twostage,
    TS_converged = mean(res$two_stage$converged),
    RMSE_delta_hier = rmse_delta_hier, RMSE_tau_hier = rmse_tau_hier, RMSE_b_hier = rmse_b_hier,
    TPR_hier = pip_hier["TPR"], FPR_hier = pip_hier["FPR"], F1_hier = pip_hier["F1"],
    runtime_bamddm_secs = res$bamddm$runtime_secs,
    runtime_hier_secs   = res$single_hier$runtime_secs,
    frac_no_move = frac_no_move, unique_partitions_visited = unique_partitions,
    stringsAsFactors = FALSE, row.names = NULL
  )
}

load_all_results <- function(results_dir) {
  files <- list.files(results_dir, pattern = "\\.rds$", full.names = TRUE)
  if (length(files) == 0) stop("No .rds result files found in: ", results_dir)
  rows <- lapply(files, function(f) {
    res <- readRDS(f)
    tryCatch(summarize_replicate(res),
             error = function(e) {
               message("Skipping ", f, ": ", conditionMessage(e)); NULL
             })
  })
  do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
}

summarize_by_scenario <- function(df) {
  scenarios <- ordered_scenarios(df)
  metrics <- setdiff(names(df), c("scenario", "replicate"))
  out <- do.call(rbind, lapply(scenarios, function(sc) {
    sub <- df[df$scenario == sc, , drop = FALSE]
    data.frame(scenario = sc, scenario_label = scenario_label(sc), metric = metrics,
               mean = vapply(metrics, function(m) mean(sub[[m]], na.rm = TRUE), numeric(1)),
               sd   = vapply(metrics, function(m) sd(sub[[m]],   na.rm = TRUE), numeric(1)),
               n    = nrow(sub), stringsAsFactors = FALSE, row.names = NULL)
  }))
  rownames(out) <- NULL

  # TPR_*/F1_* are structurally undefined (NaN/NA, not missing data) for
  # scenarios with no true positives by design (beta_k = 0 for all k, e.g.
  # continuous_trait): every replicate has tp+fn = 0. Label this explicitly
  # instead of leaving a bare NaN that reads like a computation failure.
  undefined_metric <- out$metric %in% c("TPR_bamddm", "F1_bamddm", "TPR_hier", "F1_hier") &
    is.nan(out$mean)
  out$note <- ifelse(undefined_metric,
                     "undefined: no true positives exist in this scenario (beta_k = 0)", "")
  out
}

# -----------------------------------------------------------------------
#  PDF plots
# -----------------------------------------------------------------------

plot_ari_comparison <- function(df, file = "ari_comparison.pdf",
                                scenarios = ARI_VALID_SCENARIOS) {
  scenarios <- intersect(scenarios, unique(df$scenario))
  if (length(scenarios) == 0) { warning("No non-degenerate-truth scenarios found."); return(invisible(NULL)) }
  pdf(file, width = 2.6 * length(scenarios) + 1, height = 5)
  par(mfrow = c(1, length(scenarios)), mar = c(5, 4, 3, 1))
  for (sc in scenarios) {
    sub <- df[df$scenario == sc, ]
    boxplot(setNames(list(sub$ARI_bamddm, sub$ARI_twostage), c("BAM-DDM", "TS")),
            main = scenario_label(sc), ylab = "Adjusted Rand Index",
            ylim = c(min(0, df$ARI_twostage, df$ARI_bamddm, na.rm = TRUE), 1),
            col = c("steelblue", "lightgray"))
    # abline(h = 0, lty = 2, col = "darkgray")   # ARI < 0: agreement below chance
  }
  dev.off()
}

plot_delta_rmse_comparison <- function(df, file = "delta_rmse_comparison.pdf") {
  scenarios <- ordered_scenarios(df)
  pdf(file, width = 2.6 * length(scenarios) + 1, height = 5)
  par(mfrow = c(1, length(scenarios)), mar = c(7, 4, 3, 1))
  for (sc in scenarios) {
    sub <- df[df$scenario == sc, ]
    boxplot(setNames(list(sub$RMSE_delta_bamddm, sub$RMSE_delta_twostage, sub$RMSE_delta_hier),
                     c("BAM-DDM", "TS", "SH")),
            ylim = c(0, max(c(sub$RMSE_delta_twostage, sub$RMSE_delta_zero), na.rm = TRUE)),
            main = scenario_label(sc), ylab = "RMSE(delta)", las = 2,
            col = c("steelblue", "lightgray", "salmon"))
  }
  dev.off()
}

# Variable selection figure: see simulation/plot_variable_selection.R
source(file.path("simulation", "plot_variable_selection.R"))

# -----------------------------------------------------------------------
#  PSM: per-replicate + aggregate median, generalized to any scenario, plus
#  a side-by-side comparison of the aggregate medians for two scenarios
#  (default single_hier vs continuous_trait).
# -----------------------------------------------------------------------

#' Compute per-replicate PSMs and the elementwise median PSM for one
#' scenario. Returns the list without plotting -- used both by
#' plot_psm_median_comparison() so the PSMs are
#' only computed once per scenario if you call this yourself first.
compute_psm_scenario <- function(results_dir, scenario) {
  files <- list.files(results_dir, pattern = "\\.rds$", full.names = TRUE)
  psm_list <- list()
  for (f in files) {
    res <- readRDS(f)
    if (res$scenario != scenario) next
    psm_list[[basename(f)]] <- compute_psm(res$bamddm$ci_samples)
  }
  if (length(psm_list) == 0) { warning("No replicates found for scenario: ", scenario); return(NULL) }

  dims <- unique(vapply(psm_list, nrow, integer(1)))
  if (length(dims) > 1) stop("Replicates have different N -- can't aggregate elementwise: ", paste(dims, collapse = ", "))
  N <- dims
  arr <- array(unlist(psm_list), dim = c(N, N, length(psm_list)))
  psm_median <- apply(arr, c(1, 2), median)

  list(per_replicate = psm_list, median = psm_median, N = N)
}

draw_psm_heatmap <- function(psm, title = "") {
  N <- nrow(psm)
  image(1:N, 1:N, psm[N:1, ], col = gray.colors(50, start = 0.95, end = 0.15), zlim = c(0, 1),
        axes = FALSE, xlab = "Subject", ylab = "Subject", main = title)
  axis(1, at = 1:N, labels = 1:N, cex.axis = 0.45)
  axis(2, at = 1:N, labels = N:1, cex.axis = 0.45, las = 1)
  box()
}

#' Side-by-side comparison of the aggregate median PSM for two (or more)
#' scenarios on a single page -- default single_hier vs continuous_trait,
#' so the two null-ish-truth scenarios can be visually compared directly.
plot_psm_median_comparison <- function(results_dir, scenarios = PSM_SCENARIOS,
                                       file = "psm_median_comparison.pdf") {
  outs <- lapply(scenarios, function(sc) compute_psm_scenario(results_dir, sc))
  names(outs) <- scenarios
  keep <- !vapply(outs, is.null, logical(1))
  scenarios <- scenarios[keep]; outs <- outs[keep]
  if (length(scenarios) == 0) { warning("No scenarios found for PSM comparison."); return(invisible(NULL)) }

  pdf(file, width = 5 * length(scenarios), height = 5.5)
  par(mfrow = c(1, length(scenarios)))
  for (sc in scenarios) draw_psm_heatmap(outs[[sc]]$median, title = scenario_label(sc))
  dev.off()

  invisible(outs)
}

# -----------------------------------------------------------------------
#  Computational cost: BAM-DDM runtime TABLES only (no plots).
# -----------------------------------------------------------------------

make_runtime_table_bamddm <- function(df, unit = c("minutes", "seconds"), tex_file = NULL) {
  unit <- match.arg(unit)
  divisor <- if (unit == "minutes") 60 else 1
  scenarios <- ordered_scenarios(df)

  per_scenario <- do.call(rbind, lapply(scenarios, function(sc) {
    v <- df$runtime_bamddm_secs[df$scenario == sc] / divisor
    data.frame(scenario = sc, scenario_label = scenario_label(sc),
               mean = mean(v, na.rm = TRUE), median = median(v, na.rm = TRUE),
               sd = sd(v, na.rm = TRUE), min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE))
  }))
  v_all <- df$runtime_bamddm_secs / divisor
  overall <- data.frame(scenario = "Overall", scenario_label = "Overall",
                        mean = mean(v_all, na.rm = TRUE),
                        median = median(v_all, na.rm = TRUE), sd = sd(v_all, na.rm = TRUE),
                        min = min(v_all, na.rm = TRUE), max = max(v_all, na.rm = TRUE))
  tbl <- rbind(per_scenario, overall)

  if (!is.null(tex_file)) {
    lines <- c(
      "\\begin{table}[ht]",
      "\\centering",
      sprintf("\\caption{BAM-DDM wall-clock runtime per replicate (%s).}", unit),
      "\\label{tab:runtime}",
      "\\begin{tabular}{lrrrrr}",
      "\\toprule",
      "Scenario & Mean & Median & SD & Min & Max \\\\",
      "\\midrule",
      sprintf("%s & %.1f & %.1f & %.1f & %.1f & %.1f \\\\",
              gsub("_", "\\\\_", tbl$scenario_label), tbl$mean, tbl$median, tbl$sd, tbl$min, tbl$max),
      "\\bottomrule",
      "\\end{tabular}",
      "\\end{table}"
    )
    writeLines(lines, tex_file)
  }
  tbl
}

# -----------------------------------------------------------------------
#  Top-level wrapper
# -----------------------------------------------------------------------

analyze_results <- function(results_dir = "sim_results_v2", out_dir = "sim_analysis_v2") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  df <- load_all_results(results_dir)

  write.csv(df, file.path(out_dir, "per_replicate_results.csv"), row.names = FALSE)
  summary_tbl <- summarize_by_scenario(df)
  write.csv(summary_tbl, file.path(out_dir, "summary_by_scenario.csv"), row.names = FALSE)

  plot_ari_comparison(df,        file.path(out_dir, "ari_comparison.pdf"))
  plot_delta_rmse_comparison(df, file.path(out_dir, "delta_rmse_comparison.pdf"))
  plot_variable_selection(df,    file.path(out_dir, "variable_selection.pdf"))

  plot_psm_median_comparison(results_dir, PSM_SCENARIOS, file.path(out_dir, "psm_median_comparison.pdf"))

  runtime_tbl <- make_runtime_table_bamddm(df, tex_file = file.path(out_dir, "runtime_table.tex"))
  write.csv(runtime_tbl, file.path(out_dir, "runtime_table.csv"), row.names = FALSE)

  list(per_replicate = df, summary = summary_tbl, runtime = runtime_tbl)
}

# -----------------------------------------------------------------------
# Usage, from the repository root (replicate .rds files in sim_results_v2/):
#   source("simulation/analyze_results.R")
#   res <- analyze_results("sim_results_v2", "sim_analysis_v2")
#   print(res$runtime)
# -----------------------------------------------------------------------
