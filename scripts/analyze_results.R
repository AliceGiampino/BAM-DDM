# =============================================================================
#  analyze_results.R  —  Load saved replicates, compute recovery metrics,
#  produce PDF figures. Consolidates:
#    - original recovery metrics (ARI, RMSE, TPR/FPR/F1)
#    - ARI restricted to non-degenerate-truth scenarios (own_separated,
#      own_weak, skewed_clusters); single_hier/continuous_trait get a
#      K-hat distribution plot instead
#    - variable-selection F1 for normal scenarios, FPR for continuous_trait
#      (F1 is undefined there: no true positives exist by construction)
#    - median PSM (per-replicate + aggregate) for single_hier AND
#      continuous_trait, plus a side-by-side comparison of the two
#      aggregate medians
#    - BAM-DDM-only runtime TABLES (mean/median/sd/min/max, per scenario
#      and pooled overall) for the appendix -- no runtime plots
#    - check_runtime_bands(): diagnostic for queueing/contention artifacts
#      in wall-clock runtime (run manually, not part of analyze_results())
#
#  All figures are PDF (vector, multi-page where relevant). pdf() takes
#  width/height in INCHES, not pixels -- sized accordingly below.
# =============================================================================
## Assumes .rds replicate files produced by run_simulation_study.R are in
## results_dir (default "sim_results", matching that script's default).
## Run this script from the repo root, or set BAMDDM_RESULTS_DIR.
results_dir <- Sys.getenv("BAMDDM_RESULTS_DIR", unset = "sim_results")
library(mclustcomp)

ARI_VALID_SCENARIOS  <- c("own_separated", "own_weak", "skewed_clusters")
K1_TRUTH_SCENARIOS    <- c("single_hier")        # K0 = 1
NULL_TRUTH_SCENARIOS  <- c("continuous_trait")   # K0 = N, beta_k = 0 for all k
PSM_SCENARIOS          <- c("single_hier", "continuous_trait")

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
  ari_bamddm   <- ari_score(truth$ci, part$ci_hat)
  k_hat_bamddm <- part$k_hat
  
  true_b_subject <- array(NA_real_, dim = dim(truth$delta))
  for (i in 1:N) true_b_subject[i, , ] <- truth$b[, truth$ci[i], ]
  true_gamma_subject <- truth$gamma[truth$ci, , drop = FALSE]
  
  rmse_delta_bamddm <- rmse(res$bamddm$posterior_mean_delta, truth$delta)
  rmse_tau_bamddm   <- rmse(res$bamddm$posterior_mean_tau, truth$tau)
  rmse_b_bamddm     <- rmse(res$bamddm$posterior_mean_b_subject, true_b_subject)
  pip_bamddm        <- pip_metrics(res$bamddm$PIP_subject, true_gamma_subject)
  
  ari_twostage   <- ari_score(truth$ci, res$two_stage$ci_hat)
  k_hat_twostage <- res$two_stage$K_hat
  delta_true_flat <- matrix(truth$delta, N, dims$nX * dims$R)
  rmse_delta_twostage <- rmse(res$two_stage$delta_hat, delta_true_flat)
  rmse_tau_twostage   <- rmse(res$two_stage$tau_hat, truth$tau)
  
  rmse_delta_hier <- rmse(res$single_hier$posterior_mean_delta, truth$delta)
  rmse_tau_hier   <- rmse(res$single_hier$posterior_mean_tau, truth$tau)
  pip_hier        <- pip_metrics(res$single_hier$PIP_subject, true_gamma_subject)
  
  # mixing diagnostics, saved alongside everything else so they're
  # available for post-hoc analyses without re-reading every .rds again.
  ci <- res$bamddm$ci_samples
  M <- nrow(ci)
  frac_no_move <- if (M > 1) mean(vapply(2:M, function(m) all(ci[m, ] == ci[m - 1, ]), logical(1))) else NA_real_
  unique_partitions <- length(unique(apply(ci, 1, paste, collapse = "_")))
  
  data.frame(
    scenario = res$scenario, replicate = res$replicate, K0_true = truth$K0,
    ARI_bamddm = ari_bamddm, K_hat_bamddm = k_hat_bamddm,
    RMSE_delta_bamddm = rmse_delta_bamddm, RMSE_tau_bamddm = rmse_tau_bamddm,
    RMSE_b_bamddm = rmse_b_bamddm,
    TPR_bamddm = pip_bamddm["TPR"], FPR_bamddm = pip_bamddm["FPR"], F1_bamddm = pip_bamddm["F1"],
    ARI_twostage = ari_twostage, K_hat_twostage = k_hat_twostage,
    RMSE_delta_twostage = rmse_delta_twostage, RMSE_tau_twostage = rmse_tau_twostage,
    RMSE_delta_hier = rmse_delta_hier, RMSE_tau_hier = rmse_tau_hier,
    TPR_hier = pip_hier["TPR"], FPR_hier = pip_hier["FPR"], F1_hier = pip_hier["F1"],
    runtime_bamddm_secs = res$bamddm$runtime_secs,
    runtime_hier_secs   = res$single_hier$runtime_secs,
    frac_no_move = frac_no_move, unique_partitions_visited = unique_partitions,
    stringsAsFactors = FALSE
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
  scenarios <- unique(df$scenario)
  metrics <- setdiff(names(df), c("scenario", "replicate"))
  out <- do.call(rbind, lapply(scenarios, function(sc) {
    sub <- df[df$scenario == sc, , drop = FALSE]
    data.frame(scenario = sc, metric = metrics,
               mean = vapply(metrics, function(m) mean(sub[[m]], na.rm = TRUE), numeric(1)),
               sd   = vapply(metrics, function(m) sd(sub[[m]],   na.rm = TRUE), numeric(1)),
               n    = nrow(sub), stringsAsFactors = FALSE)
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
    boxplot(list(BAM_DDM = sub$ARI_bamddm, two_stage = sub$ARI_twostage),
            main = sc, ylab = "Adjusted Rand Index",
            ylim = c(0, 1),
            col = c("steelblue", "lightgray"))
    abline(h = 0, lty = 2, col = "darkgray")
  }
  dev.off()
}

plot_khat_distribution <- function(df, scenarios = c(K1_TRUTH_SCENARIOS, NULL_TRUTH_SCENARIOS),
                                   file = "khat_null_scenarios.pdf", k_max = 6) {
  scenarios <- intersect(scenarios, unique(df$scenario))
  if (length(scenarios) == 0) { warning("No K=1 / null-truth scenarios found."); return(invisible(NULL)) }
  pdf(file, width = 3.6 * length(scenarios) + 1, height = 4.5)
  par(mfrow = c(1, length(scenarios)), mar = c(4, 4, 3, 1))
  for (sc in scenarios) {
    sub <- df[df$scenario == sc, ]
    tab <- table(factor(sub$K_hat_bamddm, levels = 1:k_max))
    barplot(tab, main = sc, xlab = "K-hat (occupied clusters)",
            ylab = "# replicates", col = "steelblue", ylim = c(0, max(tab) + 1))
  }
  dev.off()
}

plot_delta_rmse_comparison <- function(df, file = "delta_rmse_comparison.pdf") {
  scenarios <- unique(df$scenario)
  pdf(file, width = 2.6 * length(scenarios) + 1, height = 5)
  par(mfrow = c(1, length(scenarios)), mar = c(7, 4, 3, 1))
  for (sc in scenarios) {
    sub <- df[df$scenario == sc, ]
    boxplot(list(BAM_DDM = sub$RMSE_delta_bamddm, two_stage = sub$RMSE_delta_twostage,
                 single_hier = sub$RMSE_delta_hier),
            ylim = c(0, max(sub$RMSE_delta_twostage)),
            main = sc, ylab = "RMSE(delta)", las = 2,
            col = c("steelblue", "lightgray", "salmon"))
  }
  dev.off()
}

plot_variable_selection <- function(df, file = "variable_selection.pdf",
                                    f1_scenarios = setdiff(unique(df$scenario), NULL_TRUTH_SCENARIOS)) {
  n_panels <- length(f1_scenarios) + length(intersect(NULL_TRUTH_SCENARIOS, unique(df$scenario)))
  pdf(file, width = 2.4 * n_panels + 1, height = 5)
  par(mfrow = c(1, n_panels), mar = c(5, 4, 3, 1))
  
  for (sc in f1_scenarios) {
    sub <- df[df$scenario == sc, ]
    boxplot(list(BAM_DDM = sub$F1_bamddm, single_hier = sub$F1_hier),
            main = sc, ylab = "F1 (variable selection)", ylim = c(0, 1),
            col = c("steelblue", "salmon"))
  }
  for (sc in intersect(NULL_TRUTH_SCENARIOS, unique(df$scenario))) {
    sub <- df[df$scenario == sc, ]
    boxplot(list(BAM_DDM = sub$FPR_bamddm, single_hier = sub$FPR_hier),
            main = sc,#paste0(sc, "\n(FPR, no true signal exists)"),
            ylab = "False-positive rate", ylim = c(0, 1),
            col = c("steelblue", "salmon"))
    abline(h = 0, lty = 2, col = "darkgray")
  }
  dev.off()
}

# -----------------------------------------------------------------------
#  PSM: per-replicate + aggregate median, generalized to any scenario, plus
#  a side-by-side comparison of the aggregate medians for two scenarios
#  (default single_hier vs continuous_trait).
# -----------------------------------------------------------------------

#' Compute per-replicate PSMs and the elementwise median PSM for one
#' scenario. Returns the list without plotting -- used both by
#' plot_psm_scenario() and plot_psm_median_comparison() so the PSMs are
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
  image(1:N, 1:N, psm[N:1, ], col = gray.colors(50, start = 0.95, end = 0.15),
        axes = FALSE, xlab = "Subject", ylab = "Subject", main = title)
  axis(1, at = 1:N, labels = 1:N, cex.axis = 0.45)
  axis(2, at = 1:N, labels = N:1, cex.axis = 0.45, las = 1)
  box()
}

#' PSM plots for a given scenario: one page with the aggregate median,
#' followed by one page per individual replicate PSM, all in a single
#' multi-page PDF.
plot_psm_scenario <- function(results_dir, scenario = "single_hier",
                              file = paste0("psm_", scenario, ".pdf"),
                              max_individual = 30) {
  out <- compute_psm_scenario(results_dir, scenario)
  if (is.null(out)) return(invisible(NULL))
  
  pdf(file, width = 6, height = 6)
  draw_psm_heatmap(out$median)
  for (id in head(names(out$per_replicate), max_individual)) {
    draw_psm_heatmap(out$per_replicate[[id]], title = id)
  }
  dev.off()
  
  invisible(out)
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
  for (sc in scenarios) draw_psm_heatmap(outs[[sc]]$median, title = sc)
  dev.off()
  
  invisible(outs)
}

# -----------------------------------------------------------------------
#  Computational cost: BAM-DDM runtime TABLES only (no plots).
# -----------------------------------------------------------------------

make_runtime_table_bamddm <- function(df, unit = c("minutes", "seconds"), tex_file = NULL) {
  unit <- match.arg(unit)
  divisor <- if (unit == "minutes") 60 else 1
  scenarios <- unique(df$scenario)
  
  per_scenario <- do.call(rbind, lapply(scenarios, function(sc) {
    v <- df$runtime_bamddm_secs[df$scenario == sc] / divisor
    data.frame(scenario = sc, mean = mean(v, na.rm = TRUE), median = median(v, na.rm = TRUE),
               sd = sd(v, na.rm = TRUE), min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE))
  }))
  v_all <- df$runtime_bamddm_secs / divisor
  overall <- data.frame(scenario = "Overall", mean = mean(v_all, na.rm = TRUE),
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
              gsub("_", "\\\\_", tbl$scenario), tbl$mean, tbl$median, tbl$sd, tbl$min, tbl$max),
      "\\bottomrule",
      "\\end{tabular}",
      "\\end{table}"
    )
    writeLines(lines, tex_file)
  }
  tbl
}

#' Compact appendix version: MEDIAN runtime only, per scenario. Preferred
#' over the mean-based table above when a scenario's runtime distribution
#' is heavily right-skewed (e.g. single_hier: mean 659.8 vs median 409.4
#' min, driven by the same chains that show poor label-vector mixing --
#' the mean gets pulled up by a handful of very long/exploratory runs, the
#' median doesn't).
#'
#' `replicate_filter`: optional named list, e.g.
#'   list(single_hier = c(3,4,7,9,10,11,13,15,19,21,24,25,27,29))
#' restricting which replicate numbers are included for a given scenario.
make_runtime_table_median <- function(df, unit = c("minutes", "seconds"), tex_file = NULL,
                                      replicate_filter = list()) {
  unit <- match.arg(unit)
  divisor <- if (unit == "minutes") 60 else 1
  scenarios <- unique(df$scenario)
  
  tbl <- do.call(rbind, lapply(scenarios, function(sc) {
    sub <- df[df$scenario == sc, ]
    if (!is.null(replicate_filter[[sc]])) sub <- sub[sub$replicate %in% replicate_filter[[sc]], ]
    v <- sub$runtime_bamddm_secs / divisor
    data.frame(scenario = sc, median_runtime = median(v, na.rm = TRUE), n_used = nrow(sub))
  }))
  tbl <- rbind(tbl, data.frame(scenario = "Overall",
                               median_runtime = median(df$runtime_bamddm_secs / divisor, na.rm = TRUE),
                               n_used = nrow(df)))
  
  if (!is.null(tex_file)) {
    lines <- c(
      "\\begin{table}[ht]",
      "\\centering",
      sprintf("\\caption{BAM-DDM median wall-clock runtime per replicate (%s). $n$ is the number of replicates the median is computed over (restricted for scenarios with a replicate\\_filter applied).}", unit),
      "\\label{tab:runtime}",
      "\\begin{tabular}{lrr}",
      "\\toprule",
      "Scenario & Median runtime & $n$ \\\\",
      "\\midrule",
      sprintf("%s & %.1f & %d \\\\", gsub("_", "\\\\_", tbl$scenario), tbl$median_runtime, tbl$n_used),
      "\\bottomrule",
      "\\end{tabular}",
      "\\end{table}"
    )
    writeLines(lines, tex_file)
  }
  tbl
}

#' Groups runtimes into ~band_width_min-wide bands and prints the
#' replicate composition of each band per scenario -- a quick check for
#' queueing/contention artifacts (near-discrete bands at multiples of a
#' base wall-clock unit) before reporting runtime numbers anywhere. Not
#' called automatically by analyze_results(); run manually:
#'   df <- load_all_results("sim_results"); check_runtime_bands(df)
check_runtime_bands <- function(df, band_width_min = 50) {
  scenarios <- unique(df$scenario)
  for (sc in scenarios) {
    v <- df$runtime_bamddm_secs[df$scenario == sc] / 60  # minutes
    band <- round(v / band_width_min) * band_width_min
    tab <- sort(table(band), decreasing = TRUE)
    cat(sprintf("\n[%s] n=%d, range=[%.0f, %.0f] min\n", sc, length(v), min(v), max(v)))
    for (b in names(tab)) {
      reps <- df$replicate[df$scenario == sc][band == as.numeric(b)]
      cat(sprintf("  ~%s min: %d replicate(s) -> %s\n", b, tab[b], paste(sort(reps), collapse = ", ")))
    }
  }
}

# -----------------------------------------------------------------------
#  Top-level wrapper
# -----------------------------------------------------------------------

analyze_results <- function(results_dir = "sim_results", out_dir = "sim_analysis") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  df <- load_all_results(results_dir)
  
  write.csv(df, file.path(out_dir, "per_replicate_results.csv"), row.names = FALSE)
  summary_tbl <- summarize_by_scenario(df)
  write.csv(summary_tbl, file.path(out_dir, "summary_by_scenario.csv"), row.names = FALSE)
  
  plot_ari_comparison(df,        file.path(out_dir, "ari_comparison.pdf"))
  plot_khat_distribution(df,     file.path(out_dir, "khat_null_scenarios.pdf"))
  plot_delta_rmse_comparison(df, file.path(out_dir, "delta_rmse_comparison.pdf"))
  plot_variable_selection(df,    file.path(out_dir, "variable_selection.pdf"))
  
  plot_psm_scenario(results_dir, "single_hier",      file.path(out_dir, "psm_single_hier.pdf"))
  plot_psm_scenario(results_dir, "continuous_trait", file.path(out_dir, "psm_continuous_trait.pdf"))
  plot_psm_median_comparison(results_dir, PSM_SCENARIOS, file.path(out_dir, "psm_median_comparison.pdf"))
  
  runtime_tbl <- make_runtime_table_bamddm(df, tex_file = file.path(out_dir, "runtime_table.tex"))
  write.csv(runtime_tbl, file.path(out_dir, "runtime_table.csv"), row.names = FALSE)
  runtime_median_tbl <- make_runtime_table_median(df, tex_file = file.path(out_dir, "runtime_table_median.tex"),
                                                  replicate_filter = list(single_hier = c(3,4,7,9,10,11,13,15,19,21,24,25,27,29)))
  write.csv(runtime_median_tbl, file.path(out_dir, "runtime_table_median.csv"), row.names = FALSE)
  
  list(per_replicate = df, summary = summary_tbl, runtime = runtime_tbl, runtime_median = runtime_median_tbl)
}

# -----------------------------------------------------------------------
#  Example usage:
#    source("analyze_results.R")
#    res <- analyze_results("sim_results", "sim_analysis")
   # print(res$summary)
   # print(res$runtime)
   # check_runtime_bands(res$per_replicate)
# -----------------------------------------------------------------------