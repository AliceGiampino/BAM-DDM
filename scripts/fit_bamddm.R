# =============================================================================
#  fit_bamddm.R  —  initialization + chain driver for BAM-DDM
#  (wraps the patched functions_DDM.R; does not redefine any of its
#   sampler internals)
# =============================================================================

#' Build the (fixed, non-generative) hyperparameter list used for FITTING.
#' This is deliberately independent of whatever true values were used to
#' simulate the data -- exactly as in a real analysis, where the truth is
#' unknown. K is the upper bound on the number of mixture components.
build_hyper <- function(N, R, p, K, D = 2, S = 2, tau_max = 1.2) {
  x_map <- as.matrix(expand.grid(d = 1:D, s = 1:S))
  list(
    N = N, K = K, D = D, S = S, nX = nrow(x_map), R = R, p = p,
    tau_max = tau_max,
    u_b = 0.3, v_b = 3.0,
    kappa1 = 2, lambda1 = 1, kappa2 = 2, lambda2 = 1,   # Gamma hyperpriors on (a1_k,a2_k)
    alpha0 = 1,                                         # Dirichlet concentration on omega
    mu0 = 0, sigma0 = 1.5,                               # prior on alpha_k
    a0 = 2, b0 = 0.5, sigma_min = 0.05,                  # Inv-Gamma prior on sigma_k^2
    sigma_slab = 1,                                      # slab variance for beta
    u_eta = 1, v_eta = 1                                 # Beta prior on eta_j
  )
}

#' Data-informed initial values, so the chain does not start in a region
#' that is immediately incompatible with the observed response times
#' (e.g. tau_i below every observed rt for that subject).
init_bamddm_params <- function(data, hyper) {
  N <- hyper$N; K <- hyper$K; p <- hyper$p; nX <- hyper$nX; R <- hyper$R

  tau_init <- sapply(1:N, function(i) {
    rts_i <- data$y[data$subject == i, 1]
    max(0.05, 0.5 * min(rts_i))
  })

  params <- list(
    ci     = sample.int(K, N, replace = TRUE),
    omega  = rep(1 / K, K),
    alpha  = seq(-1, 1, length.out = K),
    sigma2 = rep(0.5, K),
    beta   = matrix(0, K, p),
    gamma  = matrix(0L, K, p),
    eta    = rep(0.5, p),
    tau    = tau_init,
    delta  = array(rnorm(N * nX * R, 0, 0.3), dim = c(N, nX, R)),
    b      = array((hyper$u_b + hyper$v_b) / 2, dim = c(nX, K, R)),
    a1     = rep(2, K),
    a2     = rep(2, K)
  )
  params
}

init_proposal_sd <- function() {
  list(tau = 0.05, delta = 0.2, b = 0.3, beta = 0.2, a_shape = 0.1)
}

#' Run a full BAM-DDM MCMC chain.
#'
#' Adaptation (adaptive_tuning) is only ever applied while iter <= burnin:
#' continuing to adapt proposal SDs after burn-in breaks the fixed-kernel
#' assumption that makes MH a valid sampler from the stationary
#' distribution (diminishing-adaptation schemes exist but are not
#' implemented here, so we simply freeze the kernel at the end of burn-in).
#'
#' Memory: rather than storing the full (N x nX x R) delta array and the
#' full (nX x K x R) boundary array at every kept iteration (which would be
#' the dominant memory cost over thousands of iterations), we exploit the
#' fact that delta_{i,x}(r), tau_i, the subject-implied boundary
#' b_{x,ci_i}(r), and the subject-implied inclusion probability
#' gamma_{ci_i,j} are all *label-switching invariant* (Section "Identifiability
#' and label-switching" of the paper): we accumulate running sums of these
#' subject-level quantities on the fly and only keep the raw ci_i draws
#' (needed for the PSM-based partition estimate and for ARI).
run_bamddm_chain <- function(data, hyper, n_iter = 4000, burnin = 2000,
                             thin = 2, adapt_every = 50, init = NULL,
                             proposal_sd0 = NULL, seed = NULL, verbose = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  N <- hyper$N; nX <- hyper$nX; R <- hyper$R; p <- hyper$p

  params <- if (!is.null(init)) init else init_bamddm_params(data, hyper)
  proposal_sd <- if (!is.null(proposal_sd0)) proposal_sd0 else init_proposal_sd()
  tracker <- track_acceptance_rates()

  n_keep <- length(seq(burnin + 1, n_iter, by = thin))
  ci_samples <- matrix(NA_integer_, n_keep, N)
  n_occupied_samples <- integer(n_keep)
  delta_sum <- array(0, dim = c(N, nX, R))
  tau_sum   <- numeric(N)
  b_subj_sum    <- array(0, dim = c(N, nX, R))
  gamma_subj_sum <- matrix(0, N, p)
  keep_idx <- 0L

  t0 <- Sys.time()
  for (iter in 1:n_iter) {
    params <- mcmc_iteration(params, data, hyper, proposal_sd,
                             acceptance_tracker = tracker, iter = iter)

    if (iter <= burnin && iter %% adapt_every == 0) {
      proposal_sd <- adaptive_tuning(tracker, proposal_sd, tuning_interval = adapt_every)
    }

    if (iter > burnin && (iter - burnin) %% thin == 0) {
      keep_idx <- keep_idx + 1L
      ci_samples[keep_idx, ] <- params$ci
      n_occupied_samples[keep_idx] <- length(unique(params$ci))
      delta_sum <- delta_sum + params$delta
      tau_sum   <- tau_sum + params$tau
      for (i in 1:N) {
        b_subj_sum[i, , ]     <- b_subj_sum[i, , ] + params$b[, params$ci[i], ]
        gamma_subj_sum[i, ]   <- gamma_subj_sum[i, ] + params$gamma[params$ci[i], ]
      }
    }
    if (verbose && iter %% 500 == 0) cat(sprintf("  iter %d / %d\n", iter, n_iter))
  }
  runtime <- as.numeric(Sys.time() - t0, units = "secs")

  list(
    posterior_mean_delta    = delta_sum / n_keep,
    posterior_mean_tau      = tau_sum / n_keep,
    posterior_mean_b_subject = b_subj_sum / n_keep,
    PIP_subject              = gamma_subj_sum / n_keep,
    ci_samples               = ci_samples,
    n_occupied_samples       = n_occupied_samples,
    final_params              = params,
    acceptance_rates          = tracker$get_rates(),
    proposal_sd_final         = proposal_sd,
    runtime_secs              = runtime,
    n_keep                    = n_keep
  )
}
