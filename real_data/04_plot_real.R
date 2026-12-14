# =============================================================================
#  04_plot_real.R  —  figures of Section 5 (real-data application)
#
#  Input : <DATA_DIR>/real_data_BAM_DDM_<CHAIN>.RData (03_run_bamddm_real.R;
#          the chain reported in the paper is given as argument)
#          R/functions_DDM.R (for race_sim)
#  Output: output/real_data/plots_chain_<CHAIN>/
#  Usage, from the repository root:  Rscript real_data/04_plot_real.R 332
#
#    observed_data        observed response proportions (top) and mean RTs (bottom)
#    drift_by_cluster     cluster-average drift, 95% credible bands
#    boundary_by_cluster  posterior mean boundaries, relabeled
#    traces               relabeled mixture-weight traces (omega)
#    weights_sizes        posterior mean ordered weights and cluster sizes
#    psm                  posterior similarity matrix
#    rt_by_cluster        observed mean RT by cluster
#    eeg_by_cluster       subject-level EEG covariates by cluster
#    ppc_rt, ppc_resp     posterior predictive checks (same race model)
#    pip_by_cluster.csv   posterior inclusion probabilities and beta
#
#  Coding (as in 03_run_bamddm_real.R): s = 1 left-motion, s = 2 right-motion;
#  d = 1 left response, d = 2 right response; d == s is a correct response.
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(RColorBrewer)
library(salso)
library(clue)

args     <- commandArgs(trailingOnly = TRUE)
CHAIN    <- if (length(args) >= 1) args[1] else "332"
root_dir <- Sys.getenv("BAMDDM_DATA", "data")
MODEL_VERSION <- 1   # drift prior of eq. (5); kept only to switch code paths below

load(file.path(root_dir, sprintf("real_data_BAM_DDM_%s.RData", CHAIN)))
source(file.path("R", "functions_DDM.R"))

out_dir <- file.path("output", "real_data", paste0("plots_chain_", CHAIN))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
save_plot <- function(p, name, width, height)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = width, height = height)

# two ggplots in one pdf: side by side (ncol = 2) or stacked (ncol = 1)
save_two <- function(p1, p2, name, width, height, ncol = 2, rel = c(1, 1)) {
  pdf(file.path(out_dir, paste0(name, ".pdf")), width = width, height = height)
  grid::grid.newpage()
  lay <- if (ncol == 2) grid::grid.layout(1, 2, widths = grid::unit(rel, "null"))
         else grid::grid.layout(2, 1, heights = grid::unit(rel, "null"))
  grid::pushViewport(grid::viewport(layout = lay))
  print(p1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  if (ncol == 2) print(p2, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  else           print(p2, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  dev.off()
}

theme_set(
  theme_bw(base_size = 14) +
    theme(
      strip.background = element_rect(fill = "grey92", colour = NA),
      strip.text       = element_text(face = "bold", size = 12),
      panel.grid.minor = element_blank()
    )
)

cluster_pal <- function(n) {
  if (n <= 9) brewer.pal(max(3, n), "Set1")[seq_len(n)]
  else        colorRampPalette(brewer.pal(9, "Set1"))(n)
}

smp      <- fit_real$samples
K        <- hyper$K
N        <- hyper$N
nX       <- hyper$nX
R        <- hyper$R
p        <- hyper$p
x_map    <- fit_real$x_map
post_idx <- fit_real$posterior$post_idx
n_post   <- length(post_idx)

stim_labels  <- c("Left", "Right")[seq_len(hyper$S)]
dec_labels   <- c("Left", "Right")[seq_len(hyper$D)]
class_labels <- c("Correct", "Error")
x_class      <- ifelse(x_map[, 1] == x_map[, 2], 1L, 2L)
cov_names    <- colnames(fit_real$Z_matrix)

q_lo <- function(x) quantile(x, 0.025, na.rm = TRUE)
q_hi <- function(x) quantile(x, 0.975, na.rm = TRUE)


# =============================================================================
#  1. POINT-ESTIMATE PARTITION AND PER-ITERATION RELABELING
# =============================================================================

ci_post  <- smp$ci[post_idx, , drop = FALSE]
psm_mat  <- salso::psm(ci_post)
# salso point estimate: Binder loss (same partition as VI for a single chain)
set.seed(2026)      # salso is randomised: fix the seed so the partition is reproducible
ci_salso <- as.integer(salso::salso(ci_post, loss = "binder", maxNClusters = K))
print(table(ci_salso))

# reference labels: Cluster 1 = largest
size_ord  <- as.integer(names(sort(table(ci_salso), decreasing = TRUE)))
ci_plot   <- match(ci_salso, size_ord)
K_hat     <- max(ci_plot)
cl_levels <- paste("Cluster", seq_len(K_hat))
pal_k     <- setNames(cluster_pal(K_hat), cl_levels)

# raw_for_ref[m, k] = raw sampler component matching reference cluster k at
# retained draw m (Hungarian algorithm on subject overlap)
raw_for_ref <- matrix(NA_integer_, n_post, K_hat)
for (m in seq_len(n_post)) {
  overlap <- matrix(vapply(seq_len(K), function(rk)
    tabulate(ci_plot[ci_post[m, ] == rk], nbins = K_hat), numeric(K_hat)), nrow = K_hat)
  raw_for_ref[m, ] <- as.integer(clue::solve_LSAP(overlap, maximum = TRUE))
}

# relabeled cluster-level draws
b_ref <- array(NA_real_, c(nX, R, n_post, K_hat))
for (m in seq_len(n_post)) for (k in seq_len(K_hat))
  b_ref[, , m, k] <- smp$b[, raw_for_ref[m, k], , post_idx[m]]

n_class   <- if (MODEL_VERSION == 1) 1 else 2
omega_ref <- matrix(NA_real_, n_post, K_hat)
for (m in seq_len(n_post)) omega_ref[m, ] <- smp$omega[post_idx[m], raw_for_ref[m, ]]


# =============================================================================
#  2. BASE DATA FRAME
# =============================================================================

plot_df <- df_prepared %>%
  mutate(
    s_label = factor(s, levels = seq_len(hyper$S), labels = stim_labels),
    d_label = factor(d, levels = seq_len(hyper$D), labels = dec_labels),
    cluster = factor(paste("Cluster", ci_plot[ind]), levels = cl_levels),
    correct = as.integer(d == s)
  )


# =============================================================================
#  FIG — Observed responses and RTs
# =============================================================================

resp_subj <- plot_df %>%
  count(ind, block, s_label, d_label) %>%
  complete(ind, block, s_label, d_label, fill = list(n = 0)) %>%
  group_by(ind, block, s_label) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

resp_agg <- resp_subj %>%
  group_by(block, s_label, d_label) %>%
  summarise(prop = mean(prop, na.rm = TRUE), .groups = "drop")

rt_subj <- plot_df %>%
  group_by(ind, block, s_label, d_label) %>%
  summarise(mean_rt = mean(r_time), .groups = "drop")

rt_agg <- plot_df %>%
  group_by(block, s_label, d_label) %>%
  summarise(mean_rt = mean(r_time), .groups = "drop")

obs_panel <- function(subj, agg, yvar, ylab) {
  ggplot() +
    geom_line(data = subj, aes(block, .data[[yvar]], colour = s_label,
                               group = interaction(ind, s_label)),
              alpha = 0.18, linewidth = 0.4) +
    geom_line(data = agg, aes(block, .data[[yvar]], colour = s_label), linewidth = 1.4) +
    facet_wrap(~ d_label) +
    scale_x_continuous(breaks = seq_len(R)) +
    scale_colour_brewer(name = "Stimulus", palette = "Set1") +
    labs(x = "Block", y = ylab)
}

# one file, proportions on top and mean RTs below (Figure "observed data")
save_two(obs_panel(resp_subj, resp_agg, "prop", "Proportion"),
         obs_panel(rt_subj, rt_agg, "mean_rt", "Mean RT (s)"),
         "observed_data", 10, 9, ncol = 1)


# =============================================================================
#  FIG — Cluster-average drift with 95% credible bands
#  (average over the subjects of the cluster at each draw, then summarise)
# =============================================================================

delta_post <- smp$delta[, , , post_idx, drop = FALSE]

drift_df <- bind_rows(lapply(seq_len(K_hat), function(k) {
  mem <- which(ci_plot == k)
  avg <- apply(delta_post[mem, , , , drop = FALSE], c(2, 3, 4), mean)   # nX x R x draws
  expand.grid(x_idx = seq_len(nX), block = seq_len(R)) %>%
    mutate(
      mean    = apply(avg, c(1, 2), mean)[cbind(x_idx, block)],
      lo      = apply(avg, c(1, 2), q_lo)[cbind(x_idx, block)],
      hi      = apply(avg, c(1, 2), q_hi)[cbind(x_idx, block)],
      cluster = factor(cl_levels[k], levels = cl_levels)
    )
})) %>%
  mutate(
    d_label = factor(x_map[x_idx, 1], levels = seq_len(hyper$D), labels = dec_labels),
    s_label = factor(x_map[x_idx, 2], levels = seq_len(hyper$S), labels = stim_labels)
  )

p_drift <- ggplot(drift_df, aes(block, mean, colour = s_label, fill = s_label)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1.2) +
  facet_grid(cluster ~ d_label) +
  scale_x_continuous(breaks = seq_len(R)) +
  scale_colour_brewer(name = "Stimulus", palette = "Set1") +
  scale_fill_brewer(name = "Stimulus", palette = "Set1") +
  labs(x = "Block", y = expression(bar(delta)[k*","*x](r)))
save_plot(p_drift, "drift_by_cluster", 10, 3 * K_hat + 1)




# =============================================================================
#  FIG — Boundaries by cluster (posterior means, relabeled)
# =============================================================================

boundary_df <- bind_rows(lapply(seq_len(K_hat), function(k)
  expand.grid(x_idx = seq_len(nX), block = seq_len(R)) %>%
    mutate(
      mean    = apply(b_ref[, , , k, drop = FALSE], c(1, 2), mean)[cbind(x_idx, block)],
      lo      = apply(b_ref[, , , k, drop = FALSE], c(1, 2), q_lo)[cbind(x_idx, block)],
      hi      = apply(b_ref[, , , k, drop = FALSE], c(1, 2), q_hi)[cbind(x_idx, block)],
      cluster = factor(cl_levels[k], levels = cl_levels)
    ))) %>%
  mutate(
    d_label = factor(x_map[x_idx, 1], levels = seq_len(hyper$D), labels = dec_labels),
    s_label = factor(x_map[x_idx, 2], levels = seq_len(hyper$S), labels = stim_labels)
  )

p_boundary <- ggplot(boundary_df, aes(block, mean, colour = s_label, group = s_label)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 1.8) +
  facet_grid(cluster ~ d_label, scales = "free_y") +
  scale_x_continuous(breaks = seq_len(R)) +
  scale_colour_brewer(name = "Stimulus", palette = "Set1") +
  labs(x = "Block", y = expression(b[x*","*k](r)))
save_plot(p_boundary, "boundary_by_cluster", 10, 3 * K_hat + 1)



# =============================================================================
#  FIG — Trace of the mixture weights (relabeled; empty components summed)
# =============================================================================

trace_long <- function(mat, labels) {
  as.data.frame(mat) %>%
    setNames(labels) %>%
    mutate(iter = seq_len(nrow(mat))) %>%
    pivot_longer(-iter, names_to = "cluster", values_to = "value") %>%
    mutate(cluster = factor(cluster, levels = unique(labels)))
}

omega_empty <- vapply(seq_len(n_post), function(m)
  sum(smp$omega[post_idx[m], -raw_for_ref[m, ]]), numeric(1))
tr_omega <- trace_long(cbind(omega_ref, omega_empty), c(cl_levels, "Empty (sum)"))

# one panel per cluster (overlaid traces hide each other)
p_tr_omega <- ggplot(tr_omega, aes(iter, value, colour = cluster)) +
  geom_line(linewidth = 0.3) +
  facet_wrap(~ cluster, ncol = 1, scales = "free_y", strip.position = "right") +
  scale_colour_manual(values = c(pal_k, "Empty (sum)" = "grey50"), guide = "none") +
  labs(x = "Retained iteration", y = expression(omega[k]))


save_plot(p_tr_omega,  "traces",  9, 1.4 * (K_hat + 1) + 0.8)




# =============================================================================
#  FIG — Mixture weights (posterior mean of the ordered weights) + sizes
#  Ordering each draw before averaging makes the summary label-invariant.
# =============================================================================

omega_sorted <- t(apply(smp$omega[post_idx, , drop = FALSE], 1, sort, decreasing = TRUE))
weights_df <- data.frame(component = factor(seq_len(K)), omega = colMeans(omega_sorted))
sizes_df   <- data.frame(cluster = factor(cl_levels, levels = cl_levels),
                         n = tabulate(ci_plot, nbins = K_hat))

p_weights <- ggplot(weights_df, aes(component, omega)) +
  geom_col(fill = "grey45", width = 0.65) +
  geom_text(aes(label = round(omega, 3)), vjust = -0.4, size = 3.5) +
  labs(x = "Component (ordered by weight)", y = expression(bar(omega)[(k)])) +
  ylim(0, max(weights_df$omega) * 1.15)

p_sizes <- ggplot(sizes_df, aes(cluster, n, fill = cluster)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = n), vjust = -0.4, size = 3.5) +
  scale_fill_manual(values = pal_k, guide = "none") +
  labs(x = NULL, y = "Subjects") +
  ylim(0, max(sizes_df$n) * 1.15)

save_two(p_weights, p_sizes, "weights_sizes", 13, 5, ncol = 2, rel = c(8, 5))


# =============================================================================
#  FIG — Posterior similarity matrix
# =============================================================================

hc  <- hclust(as.dist(1 - psm_mat), method = "average")
ord <- unlist(lapply(seq_len(K_hat), function(k) hc$order[hc$order %in% which(ci_plot == k)]))

psm_df <- expand.grid(i = seq_len(N), j = seq_len(N)) %>%
  mutate(prob = as.vector(psm_mat[ord, ord]))

p_psm <- ggplot(psm_df, aes(i, j, fill = prob)) +
  geom_raster() +
  scale_fill_gradientn(colours = c("#FFFFFF", "#D9D9D9", "grey39", "grey32", "grey21"),
                       values = c(0, 0.05, 0.25, 0.6, 1), limits = c(0, 1),
                       name = expression(hat(p)[ij])) +
  scale_x_continuous(expand = c(0, 0), breaks = seq_len(N), labels = ord) +
  scale_y_reverse(expand = c(0, 0), breaks = seq_len(N), labels = ord) +
  labs(x = "Subject (ordered by cluster)", y = "Subject (ordered by cluster)") +
  theme(axis.text = element_text(size = 7), axis.text.x = element_text(angle = 90, vjust = 0.5),
        axis.ticks = element_blank(), panel.grid = element_blank())
save_plot(p_psm, "psm", 8, 7)



# =============================================================================
#  FIG — Observed mean RT by cluster
# =============================================================================

rt_cluster <- plot_df %>%
  group_by(cluster, block, s_label, d_label) %>%
  summarise(mean_rt = mean(r_time), .groups = "drop")

p_rt_cluster <- ggplot(rt_cluster, aes(block, mean_rt, colour = s_label, linetype = cluster)) +
  geom_line(linewidth = 1) +
  facet_wrap(~ d_label) +
  scale_x_continuous(breaks = seq_len(R)) +
  scale_colour_brewer(name = "Stimulus", palette = "Set1") +
  labs(x = "Block", y = "Mean RT (s)", linetype = NULL)
save_plot(p_rt_cluster, "rt_by_cluster", 10, 6)


# =============================================================================
#  FIG — EEG covariates by cluster
# =============================================================================

eeg_df <- as.data.frame(fit_real$Z_matrix) %>%
  mutate(ind = as.integer(rownames(fit_real$Z_matrix)),
         cluster = factor(paste("Cluster", ci_plot[ind]), levels = cl_levels)) %>%
  pivot_longer(all_of(cov_names), names_to = "feature", values_to = "value") %>%
  mutate(feature = factor(feature,
                          levels = c("cpp_mean", "n200_mean", "theta_mean"),
                          labels = c("CPP", "N200", "Frontal theta")))

p_eeg <- ggplot(eeg_df, aes(cluster, value, fill = cluster)) +
  geom_violin(alpha = 0.35, trim = TRUE) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8, colour = "grey20") +
  facet_wrap(~ feature, scales = "free_y") +
  scale_fill_manual(values = pal_k, guide = "none") +
  labs(x = NULL, y = "Standardized value")
save_plot(p_eeg, "eeg_by_cluster", 10, 5)


# =============================================================================
#  TABLE — Posterior inclusion probabilities and coefficients (relabeled)
# =============================================================================

pip_table <- bind_rows(lapply(seq_len(K_hat), function(k) {
  bind_rows(lapply(seq_len(n_class), function(cc) {
    g <- b <- matrix(NA_real_, n_post, p)
    for (m in seq_len(n_post)) {
      rk <- raw_for_ref[m, k]
      if (MODEL_VERSION == 1) {
        g[m, ] <- smp$gamma[rk, , post_idx[m]]; b[m, ] <- smp$beta[rk, , post_idx[m]]
      } else {
        g[m, ] <- smp$gamma[rk, , cc, post_idx[m]]; b[m, ] <- smp$beta[rk, , cc, post_idx[m]]
      }
    }
    data.frame(cluster = cl_levels[k],
               class = if (MODEL_VERSION == 1) "All cells" else class_labels[cc],
               covariate = cov_names, PIP = colMeans(g),
               beta_mean = colMeans(b), beta_lo = apply(b, 2, q_lo), beta_hi = apply(b, 2, q_hi))
  }))
}))
write.csv(pip_table, file.path(out_dir, "pip_by_cluster.csv"), row.names = FALSE)


# =============================================================================
#  POSTERIOR PREDICTIVE CHECKS  (same race model as the fit: race_sim)
#  For each retained draw, every (subject, block, stimulus) group is
#  re-simulated with its observed number of trials, using that draw's
#  drifts, non-decision time and the boundaries of the subject's sampled
#  cluster at that draw.
# =============================================================================

set.seed(335)
B_ppc    <- min(200, n_post)
ppc_iter <- sample(post_idx, B_ppc)
cache    <- mcmc_data$cache

obs_trials <- data.frame(subject = cache$subject, block = cache$block,
                         stim = mcmc_data$stimulus, resp = cache$resp, rt = cache$rt)
groups <- split(seq_len(nrow(obs_trials)),
                paste(obs_trials$subject, obs_trials$block, obs_trials$stim))

simulate_draw <- function(it) {
  bind_rows(lapply(groups, function(rows) {
    i <- obs_trials$subject[rows[1]]; r <- obs_trials$block[rows[1]]
    st <- obs_trials$stim[rows[1]]
    cells <- cache$xcell[rows[1], ]
    k <- smp$ci[it, i]
    sim <- race_sim(length(rows), smp$delta[i, cells, r, it], smp$b[cells, k, r, it], smp$tau[it, i])
    data.frame(subject = i, block = r, stim = st, resp = sim$resp, rt = sim$rt)
  }))
}

summarise_trials <- function(df) {
  df %>%
    mutate(cluster = factor(paste("Cluster", ci_plot[subject]), levels = cl_levels)) %>%
    group_by(cluster, block, stim) %>%
    mutate(n_stim = n()) %>%
    group_by(cluster, block, stim, resp) %>%
    summarise(prop = n() / first(n_stim), med_rt = median(rt), .groups = "drop") %>%
    complete(cluster, block, stim, resp, fill = list(prop = 0))
}

obs_summary <- summarise_trials(obs_trials)
sim_summary <- bind_rows(lapply(seq_along(ppc_iter), function(b)
  summarise_trials(simulate_draw(ppc_iter[b])) %>% mutate(draw = b)))

ppc_df <- sim_summary %>%
  group_by(cluster, block, stim, resp) %>%
  summarise(prop_mean = mean(prop), prop_lo = quantile(prop, 0.05), prop_hi = quantile(prop, 0.95),
            rt_mean = mean(med_rt, na.rm = TRUE),
            rt_lo = quantile(med_rt, 0.05, na.rm = TRUE), rt_hi = quantile(med_rt, 0.95, na.rm = TRUE),
            .groups = "drop") %>%
  inner_join(obs_summary, by = c("cluster", "block", "stim", "resp")) %>%
  mutate(s_label = factor(stim, levels = seq_len(hyper$S), labels = stim_labels),
         d_label = factor(resp, levels = seq_len(hyper$D), labels = dec_labels))

# 90% posterior predictive intervals
p_ppc_rt <- ggplot(filter(ppc_df, !is.na(med_rt)),
                   aes(med_rt, rt_mean, colour = s_label, shape = cluster)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbar(aes(ymin = rt_lo, ymax = rt_hi), width = 0, alpha = 0.45) +
  geom_point(size = 2.5) +
  facet_wrap(~ d_label) +
  scale_colour_brewer(name = "Stimulus", palette = "Set1") +
  labs(x = "Observed median RT (s)", y = "Predicted median RT (s)", shape = NULL)
save_plot(p_ppc_rt, "ppc_rt", 10, 6)

p_ppc_resp <- ggplot(ppc_df, aes(prop, prop_mean, colour = s_label, shape = cluster)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbar(aes(ymin = prop_lo, ymax = prop_hi), width = 0, alpha = 0.45) +
  geom_point(size = 2.5) +
  facet_wrap(~ d_label) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_colour_brewer(name = "Stimulus", palette = "Set1") +
  labs(x = "Observed response proportion", y = "Predicted response proportion", shape = NULL)
save_plot(p_ppc_resp, "ppc_resp", 10, 5.5)

ppc_fit <- ppc_df %>%
  summarise(rmse_prop = sqrt(mean((prop - prop_mean)^2)),
            rmse_rt   = sqrt(mean((med_rt - rt_mean)^2, na.rm = TRUE)))


# =============================================================================
#  WAIC (subject-level log-likelihood stored during the fit)
# =============================================================================

ll <- smp$loglik_subj[post_idx, , drop = FALSE]
lppd   <- sum(apply(ll, 2, function(x) max(x) + log(mean(exp(x - max(x))))))
p_waic <- sum(apply(ll, 2, var))
waic   <- c(waic = -2 * (lppd - p_waic), lppd = lppd, p_waic = p_waic)

