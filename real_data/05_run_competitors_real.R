# =============================================================================
#  05_run_competitors_real.R  —  Competitor models on the ds002739 data
#  (Appendix D of the paper)
#
#  Fits, on the same trials, covariates and priors as the BAM-DDM fit:
#    TS : two-stage, per-subject maximum likelihood with the race likelihood
#         (race_loglik), then k-means on the drift vectors (R/competitors.R)
#    SH : the BAM-DDM with K = 1 (single hierarchical regression model),
#         same hyperparameters and sampler, same iterations as the real fit
#  and compares them with the selected BAM-DDM chain:
#    1. partition agreement BAM-DDM vs TS (ARI, contingency table)
#    2. EEG coefficients and posterior inclusion probabilities, BAM-DDM per
#       cluster vs SH
#    3. predictive fit (RMSE on mean RT and accuracy) of the three models
#    4. WAIC of BAM-DDM vs SH (same conditional likelihood, per subject)
#
#  Cluster-specific coefficients and PIPs are summarised after the
#  per-iteration relabeling of Section 4.1 (same as 04_plot_real.R); the
#  predictive fit uses, for each subject, the boundaries of the cluster it
#  belongs to at each draw.
#
#  Input : <DATA_DIR>/real_data_BAM_DDM_<CHAIN>.RData  (03_run_bamddm_real.R)
#  Output: <OUT_DIR>/results_competitors_real.rds, tab_contingency.tex,
#          tab_beta.tex, tab_fit.tex; compact copies (csv + tex) in
#          results/real_data/
#
#  Usage, from the repository root:
#    Rscript real_data/05_run_competitors_real.R            # chain 332
#    Rscript real_data/05_run_competitors_real.R 332
#  TS and SH are fitted once and reused from results_competitors_real.rds;
#  only the BAM-DDM part is recomputed for the chain given as argument.
# =============================================================================

library(salso)

args     <- commandArgs(trailingOnly = TRUE)
CHAIN    <- if (length(args) >= 1) args[1] else "332"   # chain reported in the paper
DATA_DIR <- Sys.getenv("BAMDDM_DATA", "data")
OUT_DIR  <- file.path("output", "real_data")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

source(file.path("R", "functions_DDM.R"))
source(file.path("R", "fit_bamddm.R"))
source(file.path("R", "competitors.R"))

load(file.path(DATA_DIR, sprintf("real_data_BAM_DDM_%s.RData", CHAIN)))
# -> fit_real, cfg, hyper, df_prepared, mcmc_data

if (is.null(mcmc_data$cache)) mcmc_data <- prepare_race_data(mcmc_data, hyper)
N <- hyper$N; R <- hyper$R; nX <- hyper$nX; K <- hyper$K; p <- hyper$p
x_map <- fit_real$x_map
covariate_names <- colnames(fit_real$Z_matrix)
dims <- list(N = N, R = R, nX = nX, D = hyper$D, S = hyper$S)

smp      <- fit_real$samples
post_idx <- fit_real$posterior$post_idx
n_post   <- length(post_idx)


# =============================================================================
#  BAM-DDM: partition and subject-level summaries
# =============================================================================

ci_post <- smp$ci[post_idx, , drop = FALSE]
# salso point estimate: Binder loss (same partition as VI for a single chain)
set.seed(2026)      # salso is randomised: fix the seed so the partition is reproducible
ci_raw  <- as.integer(salso::salso(ci_post, loss = "binder", maxNClusters = K))
ord     <- order(tabulate(ci_raw), decreasing = TRUE)        # cluster 1 = largest
ci_bam  <- match(ci_raw, ord)
K_hat   <- max(ci_bam)
cat(sprintf("BAM-DDM (chain %s): %d clusters, sizes %s\n", CHAIN, K_hat,
            paste(tabulate(ci_bam), collapse = "/")))

delta_bam <- apply(smp$delta[, , , post_idx, drop = FALSE], 1:3, mean)   # N x nX x R
tau_bam   <- colMeans(smp$tau[post_idx, , drop = FALSE])

b_bam <- array(0, c(N, nX, R))            # boundaries of the subject's own cluster
for (m in seq_len(n_post)) {
  it <- post_idx[m]; cm <- smp$ci[it, ]
  for (i in seq_len(N)) b_bam[i, , ] <- b_bam[i, , ] + smp$b[, cm[i], , it]
}
b_bam <- b_bam / n_post

# per-iteration relabeling (Section 4.1): raw_for_ref[m, k] = sampler component
# matched to cluster k of the salso partition at draw m (Hungarian algorithm on
# subject overlap), exactly as in 04_plot_real.R
raw_for_ref <- matrix(NA_integer_, n_post, K_hat)
for (m in seq_len(n_post)) {
  overlap <- matrix(vapply(seq_len(K), function(rk)
    tabulate(ci_bam[ci_post[m, ] == rk], nbins = K_hat), numeric(K_hat)), nrow = K_hat)
  raw_for_ref[m, ] <- as.integer(clue::solve_LSAP(overlap, maximum = TRUE))
}

# per-cluster summaries of beta and PIP from the relabeled draws
beta_tab_bam <- do.call(rbind, lapply(seq_len(K_hat), function(k) {
  bd <- t(vapply(seq_len(n_post), function(m) smp$beta[raw_for_ref[m, k], , post_idx[m]], numeric(p)))
  gd <- t(vapply(seq_len(n_post), function(m) smp$gamma[raw_for_ref[m, k], , post_idx[m]], numeric(p)))
  bd <- matrix(bd, n_post, p); gd <- matrix(gd, n_post, p)
  data.frame(Cluster = k, Size = sum(ci_bam == k), Covariate = covariate_names,
             beta_mean = colMeans(bd),                beta_sd = apply(bd, 2, sd),
             beta_lo = apply(bd, 2, quantile, 0.025), beta_hi = apply(bd, 2, quantile, 0.975),
             pip = colMeans(gd))
}))


# =============================================================================
#  COMPETITOR A: two-stage
# =============================================================================

# TS and SH depend only on the data, not on the BAM-DDM chain: if a previous
# run saved them, reuse them (set BAMDDM_REFIT_COMPETITORS=1 to refit).
cache_file <- file.path(OUT_DIR, "results_competitors_real.rds")
cache <- if (file.exists(cache_file) && Sys.getenv("BAMDDM_REFIT_COMPETITORS") != "1")
  readRDS(cache_file) else NULL

if (!is.null(cache$fit_ts) && !is.null(cache$fit_sh)) {
  cat("\nReusing TS and SH fits from", cache_file, "\n")
  fit_ts <- cache$fit_ts; fit_sh <- cache$fit_sh
  delta_ts <- array(fit_ts$delta_hat, c(N, nX, R))
  b_ts     <- array(fit_ts$b_hat, c(N, nX, R))
  delta_sh <- fit_sh$posterior_mean_delta; tau_sh <- fit_sh$posterior_mean_tau
  b_sh_cl  <- fit_sh$posterior_mean_b
  b_sh     <- array(rep(b_sh_cl, each = N), c(N, nX, R))
  sh_beta  <- fit_sh$beta_draws; sh_gamma <- fit_sh$gamma_draws; sh_ll <- fit_sh$loglik_subj
  beta_tab_sh <- data.frame(Covariate = covariate_names,
                            beta_mean = colMeans(sh_beta), beta_sd = apply(sh_beta, 2, sd),
                            beta_lo = apply(sh_beta, 2, quantile, 0.025),
                            beta_hi = apply(sh_beta, 2, quantile, 0.975),
                            pip = colMeans(sh_gamma))
} else {

cat("\n=== Two-stage (TS) ===\n")
t0 <- Sys.time()
fit_ts <- fit_two_stage(mcmc_data, dims, hyper, k_max = K, seed = 42)
cat(sprintf("Done in %.1f min | K_hat %d | sizes %s | silhouette %.3f | converged %d/%d\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), fit_ts$K_hat,
            paste(tabulate(fit_ts$ci_hat), collapse = "/"), fit_ts$silhouette,
            sum(fit_ts$converged), N))

delta_ts <- array(fit_ts$delta_hat, c(N, nX, R))    # columns of delta_hat are (x, r), x fastest
b_ts     <- array(fit_ts$b_hat, c(N, nX, R))        # one boundary per subject


# =============================================================================
#  COMPETITOR B: single hierarchical model (BAM-DDM with K = 1)
#  Same hyperparameters as the real fit; draws of beta and gamma are stored
#  (run_bamddm_chain keeps only running means), plus subject log-likelihoods
#  for WAIC.
# =============================================================================

cat("\n=== Single hierarchical (SH, K = 1) ===\n")
hyper_sh <- modifyList(hyper, list(K = 1, alpha0 = 0.1))
set.seed(99)
params_sh <- init_bamddm_params(mcmc_data, hyper_sh)
prop_sd   <- init_proposal_sd()
tracker   <- track_acceptance_rates()

keep_sh   <- seq(cfg$our_burn_in + 1, cfg$our_n_iter, by = cfg$our_thin)
sh_beta   <- matrix(NA_real_, length(keep_sh), p)
sh_gamma  <- matrix(NA_real_, length(keep_sh), p)
sh_ll     <- matrix(NA_real_, length(keep_sh), N)
delta_sh  <- array(0, c(N, nX, R)); tau_sh <- numeric(N); b_sh_cl <- array(0, c(nX, R))

t0 <- Sys.time()
for (iter in seq_len(cfg$our_n_iter)) {
  params_sh <- mcmc_iteration(params_sh, mcmc_data, hyper_sh, prop_sd,
                              acceptance_tracker = tracker, iter = iter)
  if (iter <= cfg$our_burn_in && iter %% 100 == 0)        # same tuning as 03_run_bamddm_real.R
    prop_sd <- adaptive_tuning(tracker, prop_sd, target_rate = 0.30)
  m <- match(iter, keep_sh)
  if (!is.na(m)) {
    sh_beta[m, ]  <- params_sh$beta[1, ]
    sh_gamma[m, ] <- params_sh$gamma[1, ]
    sh_ll[m, ]    <- subject_loglik_all(params_sh, mcmc_data, hyper_sh)
    delta_sh <- delta_sh + params_sh$delta
    tau_sh   <- tau_sh + params_sh$tau
    b_sh_cl  <- b_sh_cl + params_sh$b[, 1, ]
  }
  if (iter %% 1000 == 0)
    cat(sprintf("  iter %d / %d (%.1f min)\n", iter, cfg$our_n_iter,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
n_sh <- length(keep_sh)
delta_sh <- delta_sh / n_sh; tau_sh <- tau_sh / n_sh; b_sh_cl <- b_sh_cl / n_sh
b_sh <- array(rep(b_sh_cl, each = N), c(N, nX, R))
cat("Post-burn-in acceptance rates:\n"); tracker$print_rates()

beta_tab_sh <- data.frame(Covariate = covariate_names,
                          beta_mean = colMeans(sh_beta), beta_sd = apply(sh_beta, 2, sd),
                          beta_lo = apply(sh_beta, 2, quantile, 0.025),
                          beta_hi = apply(sh_beta, 2, quantile, 0.975),
                          pip = colMeans(sh_gamma))

fit_sh <- list(beta_draws = sh_beta, gamma_draws = sh_gamma, loglik_subj = sh_ll,
               posterior_mean_delta = delta_sh, posterior_mean_tau = tau_sh,
               posterior_mean_b = b_sh_cl, acceptance_rates = tracker$get_rates(),
               proposal_sd_final = prop_sd,
               runtime_secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))


}   # end of TS/SH fitting


# =============================================================================
#  1. PARTITION AGREEMENT: BAM-DDM vs TS
# =============================================================================

ari <- function(a, b) {
  tab <- table(a, b); n <- length(a)
  s  <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  e  <- sa * sb / choose(n, 2); den <- 0.5 * (sa + sb) - e
  if (den == 0) 1 else (s - e) / den
}
ari_val <- ari(ci_bam, fit_ts$ci_hat)
contingency_tab <- table("BAM-DDM" = ci_bam, "TS" = fit_ts$ci_hat)
cat(sprintf("\nARI (BAM-DDM vs TS): %.3f\n", ari_val)); print(contingency_tab)


# =============================================================================
#  2. EEG COEFFICIENTS
# =============================================================================

cat("\nBAM-DDM, per cluster:\n"); print(beta_tab_bam, digits = 3, row.names = FALSE)
cat("\nSH:\n");                    print(beta_tab_sh,  digits = 3, row.names = FALSE)


# =============================================================================
#  3. PREDICTIVE FIT (plug-in of posterior means / ML estimates, exact
#     simulation from the race model, race_sim in R/functions_DDM.R)
#     RT   : mean RT per subject x block x (d, s) cell
#     Acc  : proportion correct per subject x block x stimulus
# =============================================================================

obs <- data.frame(i = mcmc_data$subject, r = mcmc_data$block, s = mcmc_data$stimulus,
                  d = mcmc_data$decision, rt = mcmc_data$y[, 1])
obs_rt  <- aggregate(rt ~ i + r + s + d, data = obs, FUN = mean)
obs_acc <- aggregate(acc ~ i + r + s, data = transform(obs, acc = as.numeric(d == s)), FUN = mean)
xcell_of <- function(d, s) which(x_map[, 1] == d & x_map[, 2] == s)

predict_race <- function(delta, tau, b, n_sim = 2000, seed = 7) {
  set.seed(seed)
  out <- list()
  for (i in seq_len(N)) for (r in seq_len(R)) for (s in seq_len(hyper$S)) {
    xc  <- vapply(seq_len(hyper$D), function(d) xcell_of(d, s), integer(1))
    sim <- race_sim(n_sim, delta[i, xc, r], b[i, xc, r], tau[i])
    out[[length(out) + 1]] <- data.frame(
      i = i, r = r, s = s, d = seq_len(hyper$D),
      rt_pred  = vapply(seq_len(hyper$D), function(d)
        if (any(sim$resp == d)) mean(sim$rt[sim$resp == d]) else NA_real_, numeric(1)),
      acc_pred = mean(sim$resp == s))
  }
  do.call(rbind, out)
}

rmse_fit <- function(pred, model) {
  m_rt  <- merge(obs_rt, pred, by = c("i", "r", "s", "d"))
  m_acc <- merge(obs_acc, unique(pred[, c("i", "r", "s", "acc_pred")]), by = c("i", "r", "s"))
  data.frame(Model = model,
             RMSE_RT  = sqrt(mean((m_rt$rt - m_rt$rt_pred)^2, na.rm = TRUE)),
             RMSE_Acc = sqrt(mean((m_acc$acc - m_acc$acc_pred)^2)))
}

cat("\nSimulating predictions...\n")
fit_tab <- rbind(rmse_fit(predict_race(delta_bam, tau_bam, b_bam), "BAM-DDM"),
                 rmse_fit(predict_race(delta_ts, fit_ts$tau_hat, b_ts), "TS"),
                 rmse_fit(predict_race(delta_sh, tau_sh, b_sh), "SH"))
print(fit_tab, digits = 4, row.names = FALSE)


# =============================================================================
#  4. WAIC, BAM-DDM vs SH (per-subject conditional log-likelihood)
# =============================================================================

waic <- function(ll) {
  lppd <- sum(apply(ll, 2, function(x) max(x) + log(mean(exp(x - max(x))))))
  pw   <- sum(apply(ll, 2, var))
  c(WAIC = -2 * (lppd - pw), p_WAIC = pw)
}
waic_tab <- rbind("BAM-DDM" = waic(smp$loglik_subj[post_idx, , drop = FALSE]),
                  "SH"      = waic(sh_ll))
cat("\n"); print(round(waic_tab, 1))


# =============================================================================
#  LATEX TABLES AND SAVE
# =============================================================================

f3 <- function(x) formatC(x, format = "f", digits = 3)
f2 <- function(x) formatC(x, format = "f", digits = 2)
pretty_cov <- c(cpp_mean = "CPP", n200_mean = "N200", theta_mean = "Frontal theta")
cov_tex <- function(x) ifelse(x %in% names(pretty_cov), pretty_cov[x], gsub("_", "\\\\_", x))

tex_contingency <- c(
  paste0("\\begin{tabular}{l", strrep("r", ncol(contingency_tab)), "}"), "\\toprule",
  paste0(" & ", paste0("TS-", colnames(contingency_tab), collapse = " & "), " \\\\"), "\\midrule",
  vapply(rownames(contingency_tab), function(k)
    paste0("BAM-", k, " & ", paste(contingency_tab[k, ], collapse = " & "), " \\\\"), ""),
  "\\bottomrule", "\\end{tabular}")

tex_beta <- c(
  "\\begin{tabular}{llrrcr}", "\\toprule",
  "Model & Covariate & $\\hat\\beta$ & SD & 95\\% interval & PIP \\\\", "\\midrule",
  with(beta_tab_bam, paste0("BAM-DDM, C", Cluster, " ($n=", Size, "$) & ", cov_tex(Covariate), " & ",
                            f3(beta_mean), " & ", f3(beta_sd), " & [", f2(beta_lo), ", ", f2(beta_hi),
                            "] & ", f3(pip), " \\\\")),
  "\\midrule",
  with(beta_tab_sh, paste0("SH & ", cov_tex(Covariate), " & ", f3(beta_mean), " & ", f3(beta_sd),
                           " & [", f2(beta_lo), ", ", f2(beta_hi), "] & ", f3(pip), " \\\\")),
  "\\bottomrule", "\\end{tabular}")

tex_fit <- c("\\begin{tabular}{lrr}", "\\toprule", "Model & RMSE (RT, s) & RMSE (Acc) \\\\", "\\midrule",
             with(fit_tab, paste0(Model, " & ", f3(RMSE_RT), " & ", f3(RMSE_Acc), " \\\\")),
             "\\bottomrule", "\\end{tabular}")

writeLines(tex_contingency, file.path(OUT_DIR, "tab_contingency.tex"))
writeLines(tex_beta,        file.path(OUT_DIR, "tab_beta.tex"))
writeLines(tex_fit,         file.path(OUT_DIR, "tab_fit.tex"))

saveRDS(list(chain = CHAIN, ci_bam = ci_bam, K_hat = K_hat,
             fit_ts = fit_ts, fit_sh = fit_sh,
             ari = ari_val, contingency_tab = contingency_tab,
             beta_tab_bam = beta_tab_bam, beta_tab_sh = beta_tab_sh,
             fit_tab = fit_tab, waic_tab = waic_tab,
             sampler = "v1 (race_loglik)", date = Sys.time()),
        file.path(OUT_DIR, "results_competitors_real.rds"))
cat("\nSaved results and LaTeX tables in", OUT_DIR, "\n")

# compact copies committed to the repository (results/real_data/)
res_dir <- file.path("results", "real_data")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(rbind(cbind(Model = "BAM-DDM", beta_tab_bam),
                cbind(Model = "SH", Cluster = NA, Size = N,
                      beta_tab_sh)[, c("Model", names(beta_tab_bam))]),
          file.path(res_dir, "beta_pip.csv"), row.names = FALSE, na = "")
write.csv(fit_tab, file.path(res_dir, "fit_comparison.csv"), row.names = FALSE)
write.csv(data.frame(Model = rownames(waic_tab), waic_tab, row.names = NULL),
          file.path(res_dir, "waic.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(contingency_tab), file.path(res_dir, "contingency_bam_ts.csv"))
file.copy(file.path(OUT_DIR, c("tab_contingency.tex", "tab_beta.tex", "tab_fit.tex")), res_dir,
          overwrite = TRUE)
cat("Saved tables in", res_dir, "\n")
