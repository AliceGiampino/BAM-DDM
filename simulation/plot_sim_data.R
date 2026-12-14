# =============================================================================
#  plot_sim_data.R  —  Figure 7 of the paper: schematic illustration of the
#  evidence-accumulation process. Paths of the accumulator for one response
#  under the two stimulus types; drift and boundary values are illustrative,
#  chosen for graphical clarity (not taken from a simulated dataset).
#
#  Usage, from the repository root:  Rscript simulation/plot_sim_data.R
#  Output: output/simulation/DDM_example.pdf
# =============================================================================

library(ggplot2)
library(dplyr)
library(tibble)

# --- Define parameters for Stimulus 1 and Stimulus 2 ---
# Illustrative values, chosen for graphical clarity.
parameters <- list(
  "Stimulus 1" = list(
    color = "red",
    b = 0.85,
    mu = 1.2,
    b_label = bquote(b[S1][",1"]),
    mu_label = bquote(delta[S1][",1"])
  ),
  "Stimulus 2" = list(
    color = "dodgerblue2",
    b = 1.05,
    mu = 0.8,
    b_label = bquote(b[S2][",1"]),
    mu_label = bquote(delta[S2][",1"])
  )
)

# --- Simulation Parameters ---
set.seed(123)
n_steps <- 100
dt <- 0.001
t0_offset <- 0.1
max_sim_time_buffer <- 0.05

simulated_paths <- tibble()
first_boundary_hit_time <- Inf

for (stim_name in names(parameters)) {
  param <- parameters[[stim_name]]
  b <- param$b
  mu <- param$mu
  color <- param$color
  
  t_diffusion <- seq(0, 1.0, by = dt)
  Wt <- numeric(length(t_diffusion))
  Wt[1] <- 0
  
  hit_time <- NA
  for (j in 2:length(t_diffusion)) {
    dW <- rnorm(1, mean = 0, sd = sqrt(dt))
    Wt[j] <- Wt[j - 1] + mu * dt + dW
    
    if (Wt[j] >= b) {
      slope <- (Wt[j] - Wt[j - 1]) / dt
      time_to_hit_from_prev <- (b - Wt[j - 1]) / slope
      hit_time <- t_diffusion[j - 1] + time_to_hit_from_prev
      Wt[j:length(Wt)] <- b
      break
    }
  }
  
  path_data <- tibble(
    t = t_diffusion + t0_offset,
    W = Wt,
    stimulus = stim_name,
    color_code = color,
    path_id = paste(stim_name, "1")
  ) %>%
    filter(t >= t0_offset)
  
  if (!is.na(hit_time)) {
    actual_hit_time <- hit_time + t0_offset
    path_data <- path_data %>% filter(t <= actual_hit_time)
    if (actual_hit_time < first_boundary_hit_time) {
      first_boundary_hit_time <- actual_hit_time
    }
  } else {
    warning(paste("Stimulus", stim_name, "path did not hit boundary within simulated time."))
  }
  
  simulated_paths <- bind_rows(simulated_paths, path_data)
}

if (is.infinite(first_boundary_hit_time)) {
  max_t_plot_effective <- max(simulated_paths$t) + max_sim_time_buffer
} else {
  max_t_plot_effective <- first_boundary_hit_time + max_sim_time_buffer
}

simulated_paths <- simulated_paths %>%
  filter(t <= max_t_plot_effective)

# --- Drift lines data ---
drift_lines_data <- tibble(
  stimulus = character(),
  t_start = numeric(),
  W_start = numeric(),
  t_end = numeric(),
  W_end = numeric(),
  color_code = character(),
  label = list()
)

for (stim_name in names(parameters)) {
  param <- parameters[[stim_name]]
  b <- param$b
  mu <- param$mu
  color <- param$color
  mu_label <- param$mu_label
  
  t_end_drift <- max_t_plot_effective
  W_end_drift <- mu * (t_end_drift - t0_offset)
  
  time_to_hit_boundary_from_offset <- b / mu
  actual_t_end_for_drift_line <- t0_offset + time_to_hit_boundary_from_offset
  
  if (actual_t_end_for_drift_line < max_t_plot_effective) {
    t_end_drift_actual <- actual_t_end_for_drift_line
    W_end_drift_actual <- b
  } else {
    t_end_drift_actual <- t_end_drift
    W_end_drift_actual <- W_end_drift
  }
  
  if (t_end_drift_actual > first_boundary_hit_time) {
    t_end_drift_actual <- first_boundary_hit_time
    W_end_drift_actual <- mu * (first_boundary_hit_time - t0_offset)
  }
  
  drift_lines_data <- bind_rows(
    drift_lines_data,
    tibble(
      stimulus = stim_name,
      t_start = t0_offset,
      W_start = 0,
      t_end = t_end_drift_actual,
      W_end = W_end_drift_actual,
      color_code = color,
      label = list(mu_label)
    )
  )
}

# --- Boundaries data ---
boundaries_data <- tibble(
  stimulus = names(parameters),
  b = sapply(parameters, `[[`, "b"),
  color_code = sapply(parameters, `[[`, "color"),
  label_display = sapply(parameters, `[[`, "b_label", simplify = FALSE)
)

boundaries_data_filtered <- boundaries_data %>%
  mutate(xend = max_t_plot_effective)

simulated_paths <- simulated_paths[which(simulated_paths$t < drift_lines_data$t_end[1]), ]

# --- Plot ---
p_ddm_example <- ggplot() +
  geom_hline(yintercept = 0, color = "darkgrey") +
  geom_line(data = simulated_paths,
            aes(x = t, y = W, color = stimulus, group = path_id), size = 0.8) +
  geom_segment(data = boundaries_data_filtered,
               aes(x = 0, xend = xend, y = b, yend = b, color = stimulus),
               linetype = "dashed", size = 0.8) +
  geom_segment(data = drift_lines_data,
               aes(x = t_start, xend = t_end, y = W_start, yend = W_end, color = stimulus),
               linetype = "dotted", size = 0.8) +
  geom_vline(xintercept = first_boundary_hit_time, color = "red", size = 1) +
  geom_segment(aes(x = t0_offset, xend = t0_offset, y = -0.05, yend = 0.05), size = 1.5) +
  annotate("text", x = t0_offset - 0.01, y = -0.15,
           label = expression(tau[0]), parse = TRUE, size = 5, hjust = 1) +
  lapply(1:nrow(boundaries_data_filtered), function(i) {
    annotate("text", x = max_t_plot_effective + 0.01, y = boundaries_data_filtered$b[i] + 0.03,
             label = as.expression(boundaries_data_filtered$label_display[[i]]),
             color = boundaries_data_filtered$color_code[i], hjust = 1, size = 4)
  }) +
  lapply(1:nrow(drift_lines_data), function(i) {
    annotate("text", x = drift_lines_data$t_end[i] + 0.02, y = drift_lines_data$W_end[i],
             label = as.expression(drift_lines_data$label[[i]]),                 
             color = drift_lines_data$color_code[i], hjust = 0, size = 4)
  }) +
  scale_color_manual(values = setNames(sapply(parameters, `[[`, "color"), names(parameters)),
                     name = "Stimulus Type",
                     labels = names(parameters)) +
  labs(x = expression(t), y = expression(W(t))) +
  xlim(0, 0.55) +
  ylim(-0.25, 1.25) +
  theme_bw() +
  theme(
    legend.position = "right",
    axis.title.x = element_text(size = 20),
    axis.text.x = element_text(size = 14, angle = 0, hjust = 1),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(size = 20),
    axis.text.y = element_text(size = 15),
    legend.text = element_text(size = 15),
    legend.title = element_text(size = 18),
    strip.text.x = element_text(size = 18)
  )


out_dir <- file.path("output", "simulation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(out_dir, "DDM_example.pdf"), plot = p_ddm_example, width = 15, height = 8)
