# =============================================================================
#  plot_sim_data.R  —  Figure 7 of the paper: example evidence-accumulation
#  paths for one subject of a simulated dataset (Separated scenario).
#
#  Inputs used by the plotting function:
#    truth list with ci, delta, b, tau (from simulate_scenario())
#    x_map, get_x_idx() from simulation/simulate_data.R
#
#  Usage, from the repository root:  Rscript simulation/plot_sim_data.R
#  Output: output/simulation/DDM_example.pdf
# =============================================================================

library(ggplot2)


# =============================================================================
# 1. DDM EXAMPLE: the two accumulators racing on one trial
#    (correct and error accumulator for the same stimulus, cluster
#    boundaries b_{x,k}(r))
# =============================================================================

simulate_plot_path <- function(delta, b, tau, dt = 0.0005, max_t = 3) {
  t <- tau; w <- 0
  ts <- t; ws <- w
  while (t < max_t && w < b) {
    w <- w + delta * dt + rnorm(1, 0, sqrt(dt))
    t <- t + dt
    ts <- c(ts, t); ws <- c(ws, w)
  }
  data.frame(t = ts, w = ws)
}

plot_ddm_example <- function(truth, x_map, subject_i = 1, block_r = 1, stimulus_s = 1,
                             seed_path = 42) {
  k   <- truth$ci[subject_i]
  tau <- truth$tau[subject_i]
  cells <- sapply(seq_len(max(x_map[, 1])), function(d) get_x_idx(d, stimulus_s, x_map))
  lab   <- ifelse(x_map[cells, 1] == stimulus_s, "Correct response", "Error response")
  v <- truth$delta[subject_i, cells, block_r]
  b <- truth$b[cells, k, block_r]

  set.seed(seed_path)
  paths <- do.call(rbind, lapply(seq_along(cells), function(j) {
    pth <- simulate_plot_path(v[j], b[j], tau); pth$accumulator <- lab[j]; pth }))
  # the race stops when the first accumulator reaches its boundary
  t_stop <- min(sapply(split(paths, paths$accumulator), function(d)
    if (tail(d$w, 1) >= b[match(d$accumulator[1], lab)]) max(d$t) else Inf))
  if (is.finite(t_stop)) paths <- paths[paths$t <= t_stop + 1e-9, ]

  grid  <- seq(tau, max(paths$t), length.out = 200)
  means <- do.call(rbind, lapply(seq_along(cells), function(j)
    data.frame(t = grid, w = v[j] * (grid - tau), accumulator = lab[j])))
  bounds <- data.frame(accumulator = lab, b = b)

  ggplot() +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey70") +
    geom_line(data = paths, aes(t, w, colour = accumulator), linewidth = 0.7) +
    geom_line(data = means, aes(t, w, colour = accumulator), linewidth = 0.8, linetype = "dotted") +
    geom_hline(data = bounds, aes(yintercept = b, colour = accumulator), linewidth = 0.8, linetype = "dashed") +
    geom_vline(xintercept = tau, linewidth = 0.5, colour = "grey30") +
    annotate("text", x = tau, y = min(paths$w), label = "tau[i]", parse = TRUE, hjust = 1.2) +
    scale_colour_manual(values = c("Correct response" = "#E41A1C", "Error response" = "#377EB8")) +
    labs(x = "t", y = "W(t)", colour = NULL) +
    theme_bw() +
    theme(legend.position = "right", panel.grid.minor = element_blank())
}


# =============================================================================
# 2. CREATE AND SAVE THE FIGURE
#    Data are simulated with the generator of simulate_data.R.
# =============================================================================

source(file.path("R", "functions_DDM.R"))
source(file.path("simulation", "simulate_data.R"))
out_dir <- file.path("output", "simulation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sim <- simulate_scenario("own_separated", N = 24, R = 3, L = 40, seed = 1)
truth <- sim$truth

p_example     <- plot_ddm_example(truth, x_map, subject_i = 1, block_r = 1, stimulus_s = 1)

ggsave(file.path(out_dir, "DDM_example.pdf"),              p_example,     width = 7, height = 5)
