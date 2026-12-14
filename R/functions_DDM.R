# =============================================================================
#  functions_DDM.R  --  BAM-DDM likelihood, simulator and MCMC sampler
#
#  Likelihood : race of D independent single-boundary Wiener accumulators
#               (inverse Gaussian first-passage times), eq. (1)-(2) of the
#               paper, diffusion coefficient = 1. Every step of the sampler
#               uses the SAME likelihood (race_loglik).
#  Drift prior: delta_{i,x}(r) | c_i = k ~ N(alpha_k + beta_k' Z_i, sigma_k^2)
#               (one mean for all cells x and blocks r, as in eq. (5)).
#
#  Sampler (one iteration of mcmc_iteration):
#    1. tau_i            MH, log-normal random walk (Hastings term included)
#    2. (gamma_k, beta_k) Gibbs: gamma_kj with beta integrated out, then
#                        beta_k from its Gaussian full conditional
#    3. delta_{i,x}(r)   MH, Gaussian random walk
#    4. c_i              Gibbs (full conditional over k = 1..K)
#    5. omega            Dirichlet
#    6. alpha_k, sigma_k^2  conjugate (sigma_k^2 truncated below at sigma_min^2)
#    7. b_{x,k}(r)       MH on logit scale (Jacobian included)
#    8. (a_1k, a_2k)     MH on log scale (Jacobian included)
#    9. eta_j            Beta
#
#  Used by real_data/03_run_bamddm_real.R and R/fit_bamddm.R;
#  params, data, hyper, proposal_sd are lists (see those scripts).
#  Call prepare_race_data() once on the data list before the MCMC loop
#  (if omitted, the cache is rebuilt at every iteration: correct but slower).
# =============================================================================


# =============================================================================
#  1. LIKELIHOOD: race of Wald accumulators (eq. 1-2)
# =============================================================================

# log density of the first-passage time to b, t = rt - tau > 0 (eq. 1).
# For v < 0 it is a defective density with total mass exp(2 v b).
log_dwald <- function(t, v, b) {
  out <- rep(-Inf, length(t))
  ok  <- t > 0
  tt  <- t[ok]; vv <- rep_len(v, length(t))[ok]; bb <- rep_len(b, length(t))[ok]
  out[ok] <- log(bb) - 0.5 * log(2 * pi) - 1.5 * log(tt) - (bb - vv * tt)^2 / (2 * tt)
  out
}

# log survival log{1 - G(t)}, G(t) = Phi((vt-b)/sqrt t) + exp(2vb) Phi(-(vt+b)/sqrt t)
log_swald <- function(t, v, b) {
  n  <- length(t)
  v  <- rep_len(v, n); b <- rep_len(b, n)
  out <- rep(0, n)                          # t <= 0: not started, S = 1
  ok  <- t > 0
  tt <- t[ok]; vv <- v[ok]; bb <- b[ok]
  st <- sqrt(tt)
  l1 <- pnorm((vv * tt - bb) / st, log.p = TRUE)
  l2 <- 2 * vv * bb + pnorm(-(vv * tt + bb) / st, log.p = TRUE)
  logG <- pmax(l1, l2) + log1p(exp(-abs(l1 - l2)))
  logG <- pmin(logG, 0)
  out[ok] <- log1p(-exp(logG))
  out
}

# probability that an accumulator ever reaches its boundary
p_hit <- function(v, b) ifelse(v >= 0, 1, exp(2 * v * b))

# trial-level log-likelihood of (response, rt), eq. (2), conditional on a
# response being made. V, B: n x D matrices (drift / boundary of every
# candidate response under the stimulus shown on each trial).
race_loglik <- function(rt, resp, tau, V, B) {
  n <- length(rt); D <- ncol(V)
  t  <- rt - rep_len(tau, n)
  ll <- rep(-Inf, n)
  ok <- t > 0                               # rt <= tau impossible
  if (!any(ok)) return(ll)
  idx <- cbind(which(ok), resp[ok])
  ll_ok <- log_dwald(t[ok], V[idx], B[idx])
  for (d in seq_len(D)) {
    comp <- resp[ok] != d
    if (any(comp)) {
      rows <- which(ok)[comp]
      ll_ok[comp] <- ll_ok[comp] + log_swald(t[rows], V[rows, d], B[rows, d])
    }
  }
  log_none <- rowSums(log1p(-pmin(p_hit(V[ok, , drop = FALSE], B[ok, , drop = FALSE]),
                                  1 - 1e-16)))
  ll[ok] <- ll_ok - log1p(-exp(log_none))
  ll
}

# ---- exact simulator from the same model (for simulation study and PPC) ----
rinvgauss_msh <- function(n, mu, lambda) {
  mu <- rep_len(mu, n); lambda <- rep_len(lambda, n)
  y <- rnorm(n)^2
  x <- mu + mu^2 * y / (2 * lambda) - mu / (2 * lambda) * sqrt(4 * mu * lambda * y + mu^2 * y^2)
  ifelse(runif(n) <= mu / (mu + x), x, mu^2 / x)
}

rwald_fpt <- function(n, v, b) {
  v <- rep_len(v, n); b <- rep_len(b, n)
  out <- rep(Inf, n)
  hit <- runif(n) < p_hit(v, b)
  va <- abs(v[hit]); bb <- b[hit]
  pos <- va > 0
  tmp <- numeric(sum(hit))
  tmp[pos]  <- rinvgauss_msh(sum(pos), mu = bb[pos] / va[pos], lambda = bb[pos]^2)
  tmp[!pos] <- bb[!pos]^2 / rnorm(sum(!pos))^2
  out[hit] <- tmp
  out
}

# n trials for one stimulus; v, b length-D vectors. Conditional on a response.
race_sim <- function(n, v, b, tau) {
  D <- length(v)
  rt <- numeric(0); resp <- integer(0)
  while (length(rt) < n) {
    m <- n - length(rt)
    T <- matrix(sapply(seq_len(D), function(d) rwald_fpt(m, v[d], b[d])), nrow = m)
    fin <- is.finite(apply(T, 1, min))
    w <- max.col(-T[fin, , drop = FALSE], ties.method = "first")
    rt   <- c(rt, tau + T[cbind(which(fin), w)])
    resp <- c(resp, w)
  }
  list(rt = rt[1:n], resp = resp[1:n])
}


# =============================================================================
#  2. DATA CACHE (index structures used by every step)
# =============================================================================

prepare_race_data <- function(data, hyper) {
  n  <- length(data$subject)
  xm <- data$x_map
  key_x <- paste(xm[, 1], xm[, 2])
  xcell <- sapply(seq_len(hyper$D), function(d) match(paste(d, data$stimulus), key_x))
  xcell <- matrix(xcell, nrow = n)
  if (anyNA(xcell)) stop("prepare_race_data: some (d, s) cells are missing from x_map")
  data$cache <- list(
    rt        = as.numeric(data$y[, 1]),
    resp      = as.integer(data$decision),
    subject   = as.integer(data$subject),
    block     = as.integer(data$block),
    xcell     = xcell,
    rows_subj = split(seq_len(n), factor(data$subject, levels = seq_len(hyper$N))),
    rows_isr  = split(seq_len(n), paste(data$subject, data$block, data$stimulus)),
    rows_rs   = split(seq_len(n), paste(data$block, data$stimulus)),
    x_stim    = as.integer(xm[, 2]),
    x_class   = ifelse(xm[, 1] == xm[, 2], 1L, 2L),   # 1 = correct (d = s), 2 = error
    min_rt    = tapply(as.numeric(data$y[, 1]), factor(data$subject, levels = seq_len(hyper$N)), min)
  )
  data
}

get_cache <- function(data, hyper) {
  if (is.null(data$cache)) prepare_race_data(data, hyper)$cache else data$cache
}

# summed log-likelihood of a set of trials; cls = cluster whose boundaries
# are used (scalar, or one value per row)
rows_loglik <- function(rows, delta, b, tau, cls, cache) {
  if (length(rows) == 0) return(0)
  subj <- cache$subject[rows]; blk <- cache$block[rows]
  xc   <- cache$xcell[rows, , drop = FALSE]
  cls  <- rep_len(cls, length(rows))
  D <- ncol(xc)
  V <- B <- matrix(0, length(rows), D)
  for (d in seq_len(D)) {
    V[, d] <- delta[cbind(subj, xc[, d], blk)]
    B[, d] <- b[cbind(xc[, d], cls, blk)]
  }
  sum(race_loglik(cache$rt[rows], cache$resp[rows], tau[subj], V, B))
}

# log-likelihood of each subject under its current cluster (for WAIC / LOO)
subject_loglik_all <- function(params, data, hyper) {
  cache <- get_cache(data, hyper)
  vapply(seq_len(hyper$N), function(i)
    rows_loglik(cache$rows_subj[[i]], params$delta, params$b, params$tau,
                params$ci[i], cache), numeric(1))
}


# =============================================================================
#  3. UTILITIES
# =============================================================================

rdirichlet <- function(alpha, n_components = NULL) {
  if (length(alpha) == 1) {
    if (is.null(n_components)) stop("rdirichlet: n_components needed for scalar alpha")
    alpha <- rep(alpha, n_components)
  }
  x <- rgamma(length(alpha), alpha, 1)
  x / sum(x)
}

mh_accept <- function(log_accept) {
  if (is.nan(log_accept)) return(FALSE)
  isTRUE(log(runif(1)) < log_accept)
}

logit    <- function(p) log(p / (1 - p))
invlogit <- function(z) 1 / (1 + exp(-z))

# draw sigma^2 ~ Inv-Gamma(shape, rate) truncated to [lower, Inf)
rinvgamma_trunc <- function(shape, rate, lower) {
  pmax_prec <- pgamma(1 / lower, shape = shape, rate = rate)
  u <- runif(1, 0, pmax_prec)
  prec <- qgamma(u, shape = shape, rate = rate)
  if (!is.finite(prec) || prec <= 0) prec <- 1 / lower
  1 / prec
}

# Gibbs update of (gamma, beta) for one linear-Gaussian block:
#   y = X beta + e,  e ~ N(0, s2 I),  beta_j | gamma_j ~ (1-gamma_j) delta_0 + gamma_j N(0, v_slab)
# using sufficient statistics XtX, Xty, yty. gamma_j is drawn with beta
# integrated out, then beta | gamma from its Gaussian full conditional.
gibbs_spike_slab <- function(gamma, XtX, Xty, yty, s2, v_slab, eta) {
  p <- length(gamma)
  eta <- pmin(pmax(eta, 1e-12), 1 - 1e-12)
  lml <- function(S) {
    q <- length(S)
    if (q == 0) return(-0.5 * yty / s2)
    A <- XtX[S, S, drop = FALSE] / s2 + diag(1 / v_slab, q)
    R <- chol(A)
    u <- backsolve(R, Xty[S] / s2, transpose = TRUE)
    -0.5 * (yty / s2 - sum(u^2)) - 0.5 * (q * log(v_slab) + 2 * sum(log(diag(R))))
  }
  for (j in sample.int(p)) {
    S1 <- sort(unique(c(which(gamma == 1), j)))
    S0 <- setdiff(which(gamma == 1), j)
    lo <- log(eta[j]) - log(1 - eta[j]) + lml(S1) - lml(S0)
    gamma[j] <- rbinom(1, 1, plogis(lo))
  }
  beta <- numeric(p)
  S <- which(gamma == 1)
  if (length(S) > 0) {
    A <- XtX[S, S, drop = FALSE] / s2 + diag(1 / v_slab, length(S))
    R <- chol(A)
    u <- backsolve(R, Xty[S] / s2, transpose = TRUE)
    beta[S] <- backsolve(R, u) + backsolve(R, rnorm(length(S)))
  }
  list(gamma = gamma, beta = beta)
}


# =============================================================================
#  4. PRIOR MEAN OF THE DRIFTS (the only part that differs between v1 and v2)
# =============================================================================

# matrix nX x R of prior means of delta_{i,.,.} if subject i were in cluster k
drift_prior_mean <- function(i, k, params, data, hyper, cache) {
  mu <- params$alpha[k] + sum(params$beta[k, ] * data$Z[i, ])
  matrix(mu, hyper$nX, hyper$R)
}


# =============================================================================
#  5. BOUNDARY UPDATES
# =============================================================================

update_boundary <- function(x_idx, k, r, params, data, hyper, proposal_sd, cache) {
  b_curr <- params$b[x_idx, k, r]
  bt_c   <- min(max((b_curr - hyper$u_b) / (hyper$v_b - hyper$u_b), 1e-6), 1 - 1e-6)
  z_prop <- rnorm(1, logit(bt_c), proposal_sd$b)
  bt_p   <- min(max(invlogit(z_prop), 1e-6), 1 - 1e-6)
  b_prop <- hyper$u_b + (hyper$v_b - hyper$u_b) * bt_p

  log_prior <- dbeta(bt_p, params$a1[k], params$a2[k], log = TRUE) -
               dbeta(bt_c, params$a1[k], params$a2[k], log = TRUE)
  log_jac   <- (log(bt_p) + log(1 - bt_p)) - (log(bt_c) + log(1 - bt_c))

  # trials of block r with stimulus s(x), subjects currently in cluster k
  rows <- cache$rows_rs[[paste(r, cache$x_stim[x_idx])]]
  rows <- rows[params$ci[cache$subject[rows]] == k]
  b2 <- params$b; b2[x_idx, k, r] <- b_prop
  log_lik <- rows_loglik(rows, params$delta, b2, params$tau, k, cache) -
             rows_loglik(rows, params$delta, params$b, params$tau, k, cache)

  if (mh_accept(log_prior + log_jac + log_lik)) b_prop else b_curr
}

update_boundary_shape <- function(k, params, data, hyper, proposal_sd) {
  a1_c <- params$a1[k]; a2_c <- params$a2[k]
  la1 <- min(max(rnorm(1, log(a1_c), proposal_sd$a_shape), -20), 20)
  la2 <- min(max(rnorm(1, log(a2_c), proposal_sd$a_shape), -20), 20)
  a1_p <- exp(la1); a2_p <- exp(la2)
  bt <- (as.vector(params$b[, k, ]) - hyper$u_b) / (hyper$v_b - hyper$u_b)
  bt <- pmin(pmax(bt, 1e-6), 1 - 1e-6)
  lp <- sum(dbeta(bt, a1_p, a2_p, log = TRUE)) +
        dgamma(a1_p, hyper$kappa1, rate = hyper$lambda1, log = TRUE) +
        dgamma(a2_p, hyper$kappa2, rate = hyper$lambda2, log = TRUE)
  lc <- sum(dbeta(bt, a1_c, a2_c, log = TRUE)) +
        dgamma(a1_c, hyper$kappa1, rate = hyper$lambda1, log = TRUE) +
        dgamma(a2_c, hyper$kappa2, rate = hyper$lambda2, log = TRUE)
  log_jac <- (la1 - log(a1_c)) + (la2 - log(a2_c))
  if (mh_accept(lp - lc + log_jac)) c(a1_p, a2_p) else c(a1_c, a2_c)
}


# =============================================================================
#  6. MAIN MCMC ITERATION
# =============================================================================

mcmc_iteration <- function(params, data, hyper, proposal_sd,
                           acceptance_tracker = NULL, iter = NULL) {
  cache <- get_cache(data, hyper)
  N <- hyper$N; K <- hyper$K; nX <- hyper$nX; R <- hyper$R; p <- hyper$p
  trk <- function(name, acc) if (!is.null(acceptance_tracker)) acceptance_tracker$update(name, acc)

  # ---- 1. tau_i -------------------------------------------------------------
  for (i in seq_len(N)) {
    tau_c <- params$tau[i]
    tau_p <- rlnorm(1, log(tau_c), proposal_sd$tau)
    if (tau_p >= hyper$tau_max || tau_p >= cache$min_rt[i]) { trk("tau", FALSE); next }
    rows <- cache$rows_subj[[i]]
    tau2 <- params$tau; tau2[i] <- tau_p
    k <- params$ci[i]
    log_lik <- rows_loglik(rows, params$delta, params$b, tau2, k, cache) -
               rows_loglik(rows, params$delta, params$b, params$tau, k, cache)
    log_hastings <- log(tau_p) - log(tau_c)       # log-normal proposal
    acc <- mh_accept(log_lik + log_hastings)      # uniform prior: ratio 1
    if (acc) params$tau[i] <- tau_p
    trk("tau", acc)
  }

  # ---- 2. (gamma_k, beta_k): Gibbs --------------------------------------------
  m <- nX * R
  for (k in seq_len(K)) {
    idx <- which(params$ci == k)
    if (length(idx) == 0) {
      g <- rbinom(p, 1, params$eta)
      params$gamma[k, ] <- g
      params$beta[k, ]  <- ifelse(g == 1, rnorm(p, 0, sqrt(hyper$sigma_slab)), 0)
      next
    }
    Zk  <- data$Z[idx, , drop = FALSE]
    res <- sapply(idx, function(i) as.vector(params$delta[i, , ]) - params$alpha[k])
    res <- matrix(res, nrow = m)
    XtX <- m * crossprod(Zk)
    Xty <- as.vector(crossprod(Zk, colSums(res)))
    yty <- sum(res^2)
    out <- gibbs_spike_slab(params$gamma[k, ], XtX, Xty, yty,
                            params$sigma2[k], hyper$sigma_slab, params$eta)
    params$gamma[k, ] <- out$gamma
    params$beta[k, ]  <- out$beta
  }

  # ---- 3. delta_{i,x}(r) ------------------------------------------------------
  for (i in seq_len(N)) {
    k  <- params$ci[i]
    mu <- drift_prior_mean(i, k, params, data, hyper, cache)
    sd_k <- sqrt(params$sigma2[k])
    for (x in seq_len(nX)) for (r in seq_len(R)) {
      rows <- cache$rows_isr[[paste(i, r, cache$x_stim[x])]]
      d_c <- params$delta[i, x, r]
      d_p <- rnorm(1, d_c, proposal_sd$delta)
      delta2 <- params$delta; delta2[i, x, r] <- d_p
      log_prior <- dnorm(d_p, mu[x, r], sd_k, log = TRUE) - dnorm(d_c, mu[x, r], sd_k, log = TRUE)
      log_lik <- rows_loglik(rows, delta2, params$b, params$tau, k, cache) -
                 rows_loglik(rows, params$delta, params$b, params$tau, k, cache)
      acc <- mh_accept(log_prior + log_lik)
      if (acc) params$delta[i, x, r] <- d_p
      trk("delta", acc)
    }
  }

  # ---- 4. c_i (Gibbs) ---------------------------------------------------------
  for (i in seq_len(N)) {
    rows <- cache$rows_subj[[i]]
    lp <- vapply(seq_len(K), function(k) {
      mu <- drift_prior_mean(i, k, params, data, hyper, cache)
      log(params$omega[k] + 1e-300) +
        sum(dnorm(params$delta[i, , ], mu, sqrt(params$sigma2[k]), log = TRUE)) +
        rows_loglik(rows, params$delta, params$b, params$tau, k, cache)
    }, numeric(1))
    if (all(!is.finite(lp))) next
    pr <- exp(lp - max(lp))
    params$ci[i] <- sample.int(K, 1, prob = pr)
  }

  # ---- 5. omega ---------------------------------------------------------------
  n_k <- tabulate(params$ci, nbins = K)
  params$omega <- rdirichlet(hyper$alpha0 + n_k, n_components = K)

  # ---- 6. alpha_k, sigma_k^2 --------------------------------------------------
  for (k in seq_len(K)) {
    idx <- which(params$ci == k)
    if (length(idx) == 0) {
      params$alpha[k]  <- rnorm(1, hyper$mu0, hyper$sigma0)
      params$sigma2[k] <- rinvgamma_trunc(hyper$a0, hyper$b0, hyper$sigma_min^2)
      next
    }
    res <- sapply(idx, function(i) as.vector(params$delta[i, , ]) - sum(params$beta[k, ] * data$Z[i, ]))
    prec   <- 1 / hyper$sigma0^2 + length(res) / params$sigma2[k]
    m_post <- (hyper$mu0 / hyper$sigma0^2 + sum(res) / params$sigma2[k]) / prec
    params$alpha[k] <- rnorm(1, m_post, sqrt(1 / prec))
    SS <- sum((res - params$alpha[k])^2)
    params$sigma2[k] <- rinvgamma_trunc(hyper$a0 + length(res) / 2, hyper$b0 + SS / 2,
                                        hyper$sigma_min^2)
  }

  # ---- 7. b_{x,k}(r) ----------------------------------------------------------
  for (k in seq_len(K)) for (x in seq_len(nX)) for (r in seq_len(R)) {
    b_new <- update_boundary(x, k, r, params, data, hyper, proposal_sd, cache)
    trk("b", b_new != params$b[x, k, r])
    params$b[x, k, r] <- b_new
  }

  # ---- 8. (a_1k, a_2k) --------------------------------------------------------
  for (k in seq_len(K)) {
    a_new <- update_boundary_shape(k, params, data, hyper, proposal_sd)
    trk("a_shape", a_new[1] != params$a1[k])
    params$a1[k] <- a_new[1]; params$a2[k] <- a_new[2]
  }

  # ---- 9. eta_j -----------------------------------------------------------------
  for (j in seq_len(p)) {
    sg <- sum(params$gamma[, j])
    params$eta[j] <- rbeta(1, hyper$u_eta + sg, hyper$v_eta + K - sg)
  }

  params
}


# =============================================================================
#  7. ACCEPTANCE TRACKER AND ADAPTIVE TUNING (burn-in only)
# =============================================================================

track_acceptance_rates <- function() {
  keys <- c("tau", "delta", "b", "a_shape")
  ac <- setNames(as.list(rep(0, 2 * length(keys))),
                 c(paste0(keys, "_accept"), paste0(keys, "_total")))
  update <- function(parameter, accepted) {
    if (isTRUE(accepted)) ac[[paste0(parameter, "_accept")]] <<- ac[[paste0(parameter, "_accept")]] + 1
    ac[[paste0(parameter, "_total")]] <<- ac[[paste0(parameter, "_total")]] + 1
  }
  get_rates <- function() {
    sapply(keys, function(k) {
      tot <- ac[[paste0(k, "_total")]]
      if (tot > 0) ac[[paste0(k, "_accept")]] / tot else 0
    }, simplify = FALSE)
  }
  print_rates <- function() {
    r <- get_rates()
    cat("Metropolis acceptance rates (since last reset):\n")
    for (k in names(r)) cat(sprintf("  %s: %.1f%%\n", k, 100 * r[[k]]))
  }
  reset <- function() for (nm in names(ac)) ac[[nm]] <<- 0
  list(update = update, get_rates = get_rates, print_rates = print_rates, reset = reset)
}

default_sd_bounds <- list(
  tau     = c(0.01, 0.5),
  delta   = c(0.01, 1.0),
  b       = c(0.05, 1.5),
  a_shape = c(0.02, 1.0)
)

# Adjusts proposal SDs from the acceptance rates observed since the previous
# call, then resets the tracker (window-based adaptation). Call only during
# burn-in.
adaptive_tuning <- function(acceptance_tracker, proposal_sd, target_rate = 0.3,
                            tuning_interval = 100, sd_bounds = default_sd_bounds,
                            verbose = FALSE) {
  rates <- acceptance_tracker$get_rates()
  adjust <- function(sd, rate) {
    if      (rate > 0.50)              sd * 1.10
    else if (rate < 0.10)              sd * 0.90
    else if (rate > target_rate * 1.2) sd * 1.05
    else if (rate < target_rate * 0.8) sd * 0.95
    else                               sd
  }
  for (nm in names(rates)) {
    if (is.null(proposal_sd[[nm]])) next
    new <- adjust(proposal_sd[[nm]], rates[[nm]])
    proposal_sd[[nm]] <- max(sd_bounds[[nm]][1], min(sd_bounds[[nm]][2], new))
    if (verbose) cat(sprintf("  %s: rate %.1f%% -> sd %.4f\n", nm, 100 * rates[[nm]], proposal_sd[[nm]]))
  }
  if (!is.null(acceptance_tracker$reset)) acceptance_tracker$reset()
  proposal_sd
}
