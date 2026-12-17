# =============================================================================
#  reproduce_simulation_results.R  —  all simulation figures, tables and
#  numbers of the paper (Section 6), from the lightweight result files in
#  results/simulation/. No replicate .rds files and no MCMC needed: runs in
#  seconds with base R only.
#
#  Inputs : results/simulation/per_replicate.csv
#           results/simulation/psm_median_Hierarchical.csv
#           results/simulation/psm_median_Singletons.csv
#  Outputs (in output/simulation/):
#    ari_comparison.pdf, delta_rmse_comparison.pdf, variable_selection.pdf,
#    psm_median_comparison.pdf, summary_by_scenario.csv, runtime_table.tex
#  and prints the summaries quoted in the text.
#
#  Usage, from the repository root:  Rscript simulation/reproduce_simulation_results.R
# =============================================================================

IN_DIR  <- "results/simulation"
OUT_DIR <- "output/simulation"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

d <- read.csv(file.path(IN_DIR, "per_replicate.csv"), stringsAsFactors = FALSE)
SCENARIOS  <- c("Separated", "Weak", "Skewed", "Hierarchical", "Singletons")
CLUSTERED  <- c("Separated", "Weak", "Skewed")       # genuine multi-cluster truth
SCENARIOS  <- intersect(SCENARIOS, unique(d$scenario))
COL <- c(bam = "steelblue", ts = "lightgray", sh = "salmon")
sub_of <- function(sc) d[d$scenario == sc, , drop = FALSE]


# -----------------------------------------------------------------------------
# Figure: cluster recovery (ARI), clustered scenarios only
# -----------------------------------------------------------------------------
pdf(file.path(OUT_DIR, "ari_comparison.pdf"), width = 2.6 * length(CLUSTERED) + 1, height = 5)
par(mfrow = c(1, length(CLUSTERED)), mar = c(5, 4, 3, 1))
ylo <- min(0, d$ARI_bam, d$ARI_ts, na.rm = TRUE)   # ARI can be slightly negative
for (sc in CLUSTERED) {
  s <- sub_of(sc)
  boxplot(list("BAM-DDM" = s$ARI_bam, "TS" = s$ARI_ts), main = sc,
          ylab = "Adjusted Rand Index", ylim = c(ylo, 1), col = COL[c("bam", "ts")])
  # abline(h = 0, lty = 2, col = "darkgray")
}
dev.off()


# -----------------------------------------------------------------------------
# Figure: drift recovery, all scenarios; dashed line = trivial estimator
# -----------------------------------------------------------------------------
pdf(file.path(OUT_DIR, "delta_rmse_comparison.pdf"), width = 2.6 * length(SCENARIOS) + 1, height = 5)
par(mfrow = c(1, length(SCENARIOS)), mar = c(7, 4, 3, 1))
for (sc in SCENARIOS) {
  s <- sub_of(sc)
  boxplot(list("BAM-DDM" = s$RMSE_delta_bam, "TS" = s$RMSE_delta_ts, "SH" = s$RMSE_delta_sh),
          ylim = c(0, max(c(s$RMSE_delta_ts, s$RMSE_delta_zero), na.rm = TRUE)),
          main = sc, ylab = "RMSE(delta)", las = 2, col = COL[c("bam", "ts", "sh")])
  abline(h = median(s$RMSE_delta_zero), lty = 2, col = "darkgray")
}
dev.off()


# -----------------------------------------------------------------------------
# Figure: variable selection (F1 and false-positive rate, boxplots)
# -----------------------------------------------------------------------------
source(file.path("simulation", "plot_variable_selection.R"))
plot_variable_selection(d, file.path(OUT_DIR, "variable_selection.pdf"))


# -----------------------------------------------------------------------------
# Figure: median posterior similarity matrices (Hierarchical, Singletons)
# -----------------------------------------------------------------------------
psm_files <- file.path(IN_DIR, sprintf("psm_median_%s.csv", c("Hierarchical", "Singletons")))
psm_files <- psm_files[file.exists(psm_files)]
if (length(psm_files) > 0) {
  pdf(file.path(OUT_DIR, "psm_median_comparison.pdf"), width = 5 * length(psm_files), height = 5.5)
  par(mfrow = c(1, length(psm_files)))
  for (f in psm_files) {
    P <- as.matrix(read.csv(f)); N <- nrow(P)
    image(1:N, 1:N, P[N:1, ], col = gray.colors(50, start = 0.95, end = 0.15), zlim = c(0, 1),
          axes = FALSE, xlab = "Subject", ylab = "Subject",
          main = sub("psm_median_(.*)\\.csv", "\\1", basename(f)))
    axis(1, at = 1:N, labels = 1:N, cex.axis = 0.45)
    axis(2, at = 1:N, labels = N:1, cex.axis = 0.45, las = 1)
    box()
  }
  dev.off()
}


# -----------------------------------------------------------------------------
# Tables and numbers quoted in the text
# -----------------------------------------------------------------------------
metrics <- setdiff(names(d)[vapply(d, is.numeric, logical(1))], c("replicate", "K_true"))
summ <- do.call(rbind, lapply(SCENARIOS, function(sc) {
  s <- sub_of(sc)
  data.frame(scenario = sc, metric = metrics,
             mean   = vapply(metrics, function(m) mean(s[[m]], na.rm = TRUE), numeric(1)),
             sd     = vapply(metrics, function(m) sd(s[[m]], na.rm = TRUE), numeric(1)),
             median = vapply(metrics, function(m) median(s[[m]], na.rm = TRUE), numeric(1)),
             n      = nrow(s), row.names = NULL, stringsAsFactors = FALSE)
}))
summ$mean[is.nan(summ$mean)] <- NA
write.csv(summ, file.path(OUT_DIR, "summary_by_scenario.csv"), row.names = FALSE, na = "")

show <- function(cols, digits = 3) {
  tab <- sapply(SCENARIOS, function(sc) round(colMeans(sub_of(sc)[, cols, drop = FALSE], na.rm = TRUE), digits))
  print(tab)
}
cat("\n== Means by scenario (Section 6) ==\n")
show(c("accuracy_sim", "mean_rt_sim"), 2)
show(c("ARI_bam", "ARI_ts", "Khat_bam", "Khat_ts"))
show(c("RMSE_delta_bam", "RMSE_delta_sh", "RMSE_delta_ts", "RMSE_delta_zero"))
show(c("RMSE_tau_bam", "RMSE_tau_sh", "RMSE_b_bam", "RMSE_b_sh"))
show(c("TPR_bam", "FPR_bam", "F1_bam", "TPR_sh", "FPR_sh", "F1_sh"))
cat("\nSD of RMSE(tau) across replicates:\n")
print(round(sapply(SCENARIOS, function(sc) sd(sub_of(sc)$RMSE_tau_bam)), 3))
cat("\nShare of replicates with RMSE(delta) lower for BAM-DDM than SH:\n")
print(round(sapply(SCENARIOS, function(sc) with(sub_of(sc), mean(RMSE_delta_bam < RMSE_delta_sh))), 2))

# ---- runtime table (BAM-DDM, minutes) ---------------------------------------
rt <- t(sapply(SCENARIOS, function(sc) {
  v <- sub_of(sc)$runtime_bam_min
  c(Mean = mean(v), Median = median(v), SD = sd(v), Min = min(v), Max = max(v))
}))
cat("\nBAM-DDM runtime per replicate (minutes):\n"); print(round(rt, 1))
writeLines(c(
  "\\begin{table}[ht]", "\\centering",
  "\\caption{BAM-DDM wall-clock runtime per replicate (minutes).}",
  "\\label{tab:runtime}", "\\begin{tabular}{lrrrrr}", "\\toprule",
  "Scenario & Mean & Median & SD & Min & Max \\\\", "\\midrule",
  sprintf("%s & %.1f & %.1f & %.1f & %.1f & %.1f \\\\", rownames(rt),
          rt[, "Mean"], rt[, "Median"], rt[, "SD"], rt[, "Min"], rt[, "Max"]),
  "\\bottomrule", "\\end{tabular}", "\\end{table}"),
  file.path(OUT_DIR, "runtime_table.tex"))

cat("\nOutputs written to", OUT_DIR, "\n")
