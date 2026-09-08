# =============================================================================
# PLOT DDM - VERSION WITHOUT PATCHWORK
# =============================================================================

library(ggplot2)

# -------------------------------------------------------------------------
# INPUT ATTESI:
# df con colonne:
# subject, block, stimulus, decision, rt
#
# truth con:
# truth$ci
# truth$delta
# truth$b
# truth$tau
#
# x_map e get_x_idx() disponibili da simulate_data_new.R
# -------------------------------------------------------------------------


# =============================================================================
# 1. DDM COMBINED - PROBABILITA'
# =============================================================================

plot_ddm_probability <- function(df) {
  
  df$block <- factor(
    df$block,
    levels = sort(unique(as.numeric(as.character(df$block))))
  )
  
  # totale trial per subject/block/stimulus
  n_tot <- aggregate(
    rt ~ subject + block + stimulus,
    data = df,
    FUN = length
  )
  
  names(n_tot)[names(n_tot) == "rt"] <- "n_total"
  
  # conteggio per decision
  n_dec <- aggregate(
    rt ~ subject + block + stimulus + decision,
    data = df,
    FUN = length
  )
  
  names(n_dec)[names(n_dec) == "rt"] <- "n_decision"
  
  prob_df <- merge(
    n_dec,
    n_tot,
    by = c("subject", "block", "stimulus")
  )
  
  prob_df$probability <- prob_df$n_decision / prob_df$n_total
  
  prob_df$decision <- factor(
    prob_df$decision,
    levels = c(1, 2),
    labels = c("1", "2")
  )
  
  prob_df$stimulus <- factor(
    prob_df$stimulus,
    levels = c(1, 2),
    labels = c("Stimulus 1", "Stimulus 2")
  )
  
  # average across subjects
  prob_avg <- aggregate(
    probability ~ block + stimulus + decision,
    data = prob_df,
    FUN = mean
  )
  
  p <- ggplot(
    prob_df,
    aes(
      x = block,
      y = probability,
      color = decision,
      group = interaction(subject, decision)
    )
  ) +
    
    geom_line(
      alpha = 0.25,
      linewidth = 0.45
    ) +
    
    geom_point(
      alpha = 0.25,
      size = 0.8
    ) +
    
    geom_line(
      data = prob_avg,
      aes(
        x = block,
        y = probability,
        color = decision,
        group = decision
      ),
      linewidth = 1.3
    ) +
    
    facet_wrap(
      ~ stimulus,
      nrow = 1
    ) +
    
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25)
    ) +
    
    labs(
      x = "block",
      y = "probability",
      color = "Decision"
    ) +
    
    theme_bw() +
    
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}


# =============================================================================
# 2. DDM COMBINED - RESPONSE TIME
# =============================================================================

plot_ddm_rt <- function(df) {
  
  df$block <- factor(
    df$block,
    levels = sort(unique(as.numeric(as.character(df$block))))
  )
  
  rt_df <- aggregate(
    rt ~ subject + block + stimulus + decision,
    data = df,
    FUN = mean
  )
  
  rt_df$decision <- factor(
    rt_df$decision,
    levels = c(1, 2),
    labels = c("1", "2")
  )
  
  rt_df$stimulus <- factor(
    rt_df$stimulus,
    levels = c(1, 2),
    labels = c("Stimulus 1", "Stimulus 2")
  )
  
  rt_avg <- aggregate(
    rt ~ block + stimulus + decision,
    data = rt_df,
    FUN = mean
  )
  
  p <- ggplot(
    rt_df,
    aes(
      x = block,
      y = rt,
      color = decision,
      group = interaction(subject, decision)
    )
  ) +
    
    geom_line(
      alpha = 0.20,
      linewidth = 0.45
    ) +
    
    geom_line(
      data = rt_avg,
      aes(
        x = block,
        y = rt,
        color = decision,
        group = decision
      ),
      linewidth = 1.3
    ) +
    
    geom_point(
      data = rt_avg,
      aes(
        x = block,
        y = rt,
        color = decision
      ),
      size = 2
    ) +
    
    facet_wrap(
      ~ stimulus,
      nrow = 1
    ) +
    
    labs(
      x = "block",
      y = "response time",
      color = "Decision"
    ) +
    
    theme_bw() +
    
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}


# =============================================================================
# 3. DDM EXAMPLE
# =============================================================================

simulate_plot_path <- function(
    delta,
    b,
    tau,
    dt = 0.0005,
    max_t = 1.5
) {
  
  t <- tau
  w <- 0
  
  ts <- t
  ws <- w
  
  while (t < max_t && w < b) {
    
    w <- w + delta * dt + rnorm(
      1,
      mean = 0,
      sd = sqrt(dt)
    )
    
    t <- t + dt
    
    ts <- c(ts, t)
    ws <- c(ws, w)
    
    if (w >= b) {
      break
    }
  }
  
  data.frame(
    t = ts,
    w = ws
  )
}


plot_ddm_example <- function(
    truth,
    x_map,
    subject_i = 1,
    block_r = 1,
    decision_d = 1,
    seed_path = 42
) {
  
  k <- truth$ci[subject_i]
  tau <- truth$tau[subject_i]
  
  # same decision, two stimuli
  x_s1 <- get_x_idx(
    decision_d,
    1,
    x_map
  )
  
  x_s2 <- get_x_idx(
    decision_d,
    2,
    x_map
  )
  
  delta_s1 <- truth$delta[
    subject_i,
    x_s1,
    block_r
  ]
  
  delta_s2 <- truth$delta[
    subject_i,
    x_s2,
    block_r
  ]
  
  b_s1 <- truth$b[
    x_s1,
    k,
    block_r
  ]
  
  b_s2 <- truth$b[
    x_s2,
    k,
    block_r
  ]
  
  # -------------------------------------------------------
  # percorsi
  # -------------------------------------------------------
  
  set.seed(seed_path)
  
  path1 <- simulate_plot_path(
    delta = delta_s1,
    b = b_s1,
    tau = tau
  )
  
  path1$stimulus <- "Stimulus 1"
  
  set.seed(seed_path + 1)
  
  path2 <- simulate_plot_path(
    delta = delta_s2,
    b = b_s2,
    tau = tau
  )
  
  path2$stimulus <- "Stimulus 2"
  
  paths <- rbind(
    path1,
    path2
  )
  
  # -------------------------------------------------------
  # linee medie
  # -------------------------------------------------------
  
  t_end <- max(paths$t)
  
  mean1 <- data.frame(
    t = seq(
      tau,
      t_end,
      length.out = 200
    )
  )
  
  mean1$w <- delta_s1 * (mean1$t - tau)
  mean1$stimulus <- "Stimulus 1"
  
  
  mean2 <- data.frame(
    t = seq(
      tau,
      t_end,
      length.out = 200
    )
  )
  
  mean2$w <- delta_s2 * (mean2$t - tau)
  mean2$stimulus <- "Stimulus 2"
  
  
  mean_paths <- rbind(
    mean1,
    mean2
  )
  
  boundaries <- data.frame(
    stimulus = c(
      "Stimulus 1",
      "Stimulus 2"
    ),
    b = c(
      b_s1,
      b_s2
    )
  )
  
  # -------------------------------------------------------
  # plot
  # -------------------------------------------------------
  
  p <- ggplot() +
    
    geom_hline(
      yintercept = 0,
      linewidth = 0.3,
      color = "grey70"
    ) +
    
    geom_line(
      data = paths,
      aes(
        x = t,
        y = w,
        color = stimulus
      ),
      linewidth = 0.7
    ) +
    
    geom_line(
      data = mean_paths,
      aes(
        x = t,
        y = w,
        color = stimulus
      ),
      linewidth = 0.8,
      linetype = "dotted"
    ) +
    
    geom_hline(
      data = boundaries,
      aes(
        yintercept = b,
        color = stimulus
      ),
      linewidth = 0.8,
      linetype = "dashed"
    ) +
    
    geom_vline(
      xintercept = tau,
      linewidth = 0.5,
      color = "grey30"
    ) +
    
    annotate(
      "text",
      x = tau,
      y = min(paths$w, na.rm = TRUE),
      label = expression(tau[0]),
      hjust = 1.2
    ) +
    
    labs(
      x = "t",
      y = "W(t)",
      color = "Stimulus Type"
    ) +
    
    theme_bw() +
    
    theme(
      legend.position = "right",
      panel.grid.minor = element_blank()
    )
  
  return(p)
}


# =============================================================================
# 4. CREATE AND SAVE THE PLOTS
# =============================================================================

p_probability <- plot_ddm_probability(df)

p_rt <- plot_ddm_rt(df)

p_example <- plot_ddm_example(
  truth = truth,
  x_map = x_map,
  subject_i = 1,
  block_r = 1,
  decision_d = 1
)


# display
print(p_probability)
print(p_rt)
print(p_example)


# save
fig_dir <- Sys.getenv("BAMDDM_FIG_DIR", unset = "figures")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

ggsave(
  filename = file.path(fig_dir, "DDM_combined_probability.pdf"),
  plot = p_probability,
  width = 8,
  height = 4
)

ggsave(
  filename = file.path(fig_dir, "DDM_combined_rt.pdf"),
  plot = p_rt,
  width = 8,
  height = 4
)

ggsave(
  filename = file.path(fig_dir, "DDM_example.pdf"),
  plot = p_example,
  width = 7,
  height = 5
)