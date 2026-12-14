# =============================================================================
#  fit_bamddm.R  —  hyperparameters, initialization and chain driver for the
#  BAM-DDM (functions_DDM.R must be sourced first).
#
#  The fitting priors are the SAME as in the real-data application
#  (real_data/03_run_bamddm_real.R): K = 10, e0 = 0.1/K, alpha_k ~ N(2, 2^2),
#  sigma_k^2 ~ IG(2, 1) truncated at 0.05^2, boundary range (0.4, 3.5),
#  Gamma(2, 1) on the Beta shapes, tau ~ U(0, 0.6), slab variance 1,
#  eta ~ Beta(1, 1). They do not depend on the scenario's true values.
# =============================================================================

build_hyper <- function(N, R, p, K = 10, D = 2, S = 2, tau_max = 0.6) {
  list(
    N = N, K = K, D = D, S = S, nX = D * S, R = R, p = p,
    tau_max = tau_max,
    u_b = 0.4, v_b = 3.5,
    kappa1 = 2, lambda1 = 1, kappa2 = 2, lambda2 = 1,
    alpha0 = rep(0.1 / K, K),
    mu0 = 2, sigma0 = 2,
    a0 = 2, b0 = 1, sigma_min = 0.05,
    sigma_slab = 1,
    u_eta = 1, v_eta = 1
  )
}

init_bamddm_params <- function(data, hyper) {
  N <- hyper$N; K <- hyper$K; p <- hyper$p; nX <- hyper$nX; R <- hyper$R
  min_rt <- data$cache$min_rt
  list(
    ci     = sample.int(K, N, replace = TRUE),
    omega  = rep(1 / K, K),
    alpha  = rnorm(K, 0, 0.3),
    sigma2 = rep(0.5, K),
    beta   = matrix(0, K, p),
    gamma  = matrix(0L, K, p),
    eta    = rep(0.5, p),
    tau    = pmin(runif(N, 0.12, 0.30), 0.5 * min_rt, 0.9 * hyper$tau_max),
    delta  = array(rnorm(N * nX * R, 0.7, 0.3), dim = c(N, nX, R)),
    b      = array(runif(nX * K * R, 0.8, 1.6), dim = c(nX, K, R)),
    a1     = rep(2, K),
    a2     = rep(2, K)
  )
}

init_proposal_sd <- function() list(tau = 0.05, delta = 0.5, b = 0.75, a_shape = 0.10)

#' Run one BAM-DDM chain (random initial partition). Proposal SDs adapt only
#' during burn-in. Stored output: running posterior means of the subject-level,
#' label-switching-invariant quantities (drifts, tau, the boundaries of the
#' subject's cluster, the inclusion indicators gamma_{c_i, j}) plus the raw
#' allocation draws.
run_bamddm_chain <- function(data, hyper, n_iter = 5000, burnin = 1500, thin = 2,
                             adapt_every = 50, seed = NULL, verbose = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(data$cache)) data <- prepare_race_data(data, hyper)
  N <- hyper$N; nX <- hyper$nX; R <- hyper$R; p <- hyper$p

  params      <- init_bamddm_params(data, hyper)
  proposal_sd <- init_proposal_sd()
  tracker     <- track_acceptance_rates()

  n_keep <- length(seq(burnin + 1, n_iter, by = thin))
  ci_samples         <- matrix(NA_integer_, n_keep, N)
  n_occupied_samples <- integer(n_keep)
  delta_sum  <- array(0, dim = c(N, nX, R))
  tau_sum    <- numeric(N)
  b_subj_sum <- array(0, dim = c(N, nX, R))
  gamma_subj_sum <- matrix(0, N, p)
  keep_idx <- 0L

  t0 <- Sys.time()
  for (iter in seq_len(n_iter)) {
    params <- mcmc_iteration(params, data, hyper, proposal_sd,
                             acceptance_tracker = tracker, iter = iter)

    if (iter <= burnin && iter %% adapt_every == 0)
      proposal_sd <- adaptive_tuning(tracker, proposal_sd, tuning_interval = adapt_every)

    if (iter > burnin && (iter - burnin - 1) %% thin == 0) {
      keep_idx <- keep_idx + 1L
      ci_samples[keep_idx, ]       <- params$ci
      n_occupied_samples[keep_idx] <- length(unique(params$ci))
      delta_sum <- delta_sum + params$delta
      tau_sum   <- tau_sum + params$tau
      for (i in seq_len(N)) b_subj_sum[i, , ] <- b_subj_sum[i, , ] + params$b[, params$ci[i], ]
      gamma_subj_sum <- gamma_subj_sum + params$gamma[params$ci, , drop = FALSE]
    }
    if (verbose && iter %% 500 == 0)
      cat(sprintf("  iter %d / %d  (%.1f min)\n", iter, n_iter,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }

  list(
    posterior_mean_delta     = delta_sum / n_keep,
    posterior_mean_tau       = tau_sum / n_keep,
    posterior_mean_b_subject = b_subj_sum / n_keep,
    PIP_subject              = gamma_subj_sum / n_keep,   # N x p
    ci_samples               = ci_samples,
    n_occupied_samples       = n_occupied_samples,
    final_params             = params,
    acceptance_rates         = tracker$get_rates(),
    proposal_sd_final        = proposal_sd,
    runtime_secs             = as.numeric(difftime(Sys.time(), t0, units = "secs")),
    n_keep                   = n_keep
  )
}
