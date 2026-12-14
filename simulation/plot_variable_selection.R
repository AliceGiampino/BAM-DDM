# =============================================================================
#  plot_variable_selection.R  —  variable-selection figure of Section 6.
#  Used by analyze_results.R (from the replicate .rds files) and by
#  reproduce_simulation_results.R (from results/simulation/per_replicate.csv).
# =============================================================================

#' Variable selection, two stacked panels with aligned columns:
#' top F1 (Singletons excluded: no active covariate, F1 undefined),
#' bottom false-positive rate (all scenarios). Boxplots across replicates,
#' BAM-DDM and SH side by side. Works with analyze_results.R columns
#' (*_bamddm / *_hier) and with per_replicate.csv columns (*_bam / *_sh).
plot_variable_selection <- function(df, file = "variable_selection.pdf") {
  labels <- c(own_separated = "Separated", own_weak = "Weak", skewed_clusters = "Skewed",
              single_hier = "Hierarchical", continuous_trait = "Singletons")
  sc_name <- ifelse(df$scenario %in% names(labels), labels[df$scenario], df$scenario)
  scen_all <- intersect(unname(labels), unique(sc_name))
  scen_f1  <- Filter(function(s) any(!is.na(df[sc_name == s, if ("F1_bamddm" %in% names(df)) "F1_bamddm" else "F1_bam"])), scen_all)
  suf <- if ("FPR_bamddm" %in% names(df)) c(bam = "_bamddm", sh = "_hier") else c(bam = "_bam", sh = "_sh")
  col <- c(bam = "steelblue", sh = "salmon")
  
  W <- 9; H <- 7                      # device size (inches)
  ml <- 0.8; mr <- 0.15               # left / right margins (inches)
  group_w <- (W - ml - mr) / length(scen_all)
  
  panel <- function(scs, m, ylab, right_margin) {
    par(mai = c(0.45, ml, 0.15, right_margin))
    n <- length(scs); at_b <- 3 * seq_len(n) - 2
    plot(NA, xlim = c(0, 3 * n), ylim = c(0, 1.04), xaxt = "n", xlab = "", ylab = ylab, xaxs = "i")
    if (n > 1) abline(v = 3 * seq_len(n - 1), col = "grey85")
    for (j in seq_len(n)) {
      rows <- sc_name == scs[j]
      boxplot(df[rows, paste0(m, suf["bam"])], at = at_b[j],     add = TRUE, axes = FALSE, col = col["bam"], boxwex = 0.8)
      boxplot(df[rows, paste0(m, suf["sh"])],  at = at_b[j] + 1, add = TRUE, axes = FALSE, col = col["sh"],  boxwex = 0.8)
    }
    axis(1, at = at_b + 0.5, labels = scs, tick = FALSE)
  }
  
  pdf(file, width = W, height = H)
  par(mfrow = c(2, 1), mgp = c(2.4, 0.7, 0))
  # top panel is narrower by the missing scenarios, so its columns line up with the bottom ones
  panel(scen_f1, "F1", "F1", mr + group_w * (length(scen_all) - length(scen_f1)))
  # legend centred in the empty slot to the right of the F1 panel
  n_f1 <- length(scen_f1)
  legend(x = 3 * n_f1 + 1.5, y = 0.5, xjust = 0.5, yjust = 0.5, xpd = NA,
         fill = col, legend = c("BAM-DDM", "SH"), bty = "n")
  panel(scen_all, "FPR", "False-positive rate", mr)
  dev.off()
  invisible(NULL)
}
