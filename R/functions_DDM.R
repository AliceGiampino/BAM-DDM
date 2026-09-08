# =============================================================================
#  functions_DDM.R  —  BAM-DDM  (Bayesian finite-mixture Drift-Diffusion Model)
#  Full-race version: adds ddm_likelihood_race() (eq. 2 of the paper — own
#  cell density x product of competitor-cell survival probabilities) and
#  uses it in Step 4 (cluster-allocation Gibbs step), which previously only
#  scored the observed cell's own density. update_boundary()/delta update
#  (Steps 3 and 7) keep the "decision==d filter removed" fix from the
#  previous patch — see CHANGELOG at bottom for the full history.
# =============================================================================

library(rtdists)


# =============================================================================
#  DDM LIKELIHOOD — single cell (own accumulator's density)
# =============================================================================

ddm_likelihood <- function(y, delta, tau, b, decision_index = NULL) {
  rt       <- y[1]
  response <- y[2]
  
  if (!is.null(decision_index) && !is.na(response)) {
    resp <- ifelse(response == decision_index, "upper", "lower")
  } else {
    resp <- ifelse(response == 1, "upper", "lower")
  }
  
  dens <- ddiffusion(rt, response = resp, a = b, v = delta, t0 = tau, z = b / 2)
  if (is.na(dens) || dens < 1e-10) dens <- 1e-10
  return(dens)
}


# =============================================================================
#  DDM LIKELIHOOD — FULL RACE (eq. 2 of the paper)
#
#  f(d, t | s, tau, delta, b) = g(t | tau, delta_x, b_x) *
#                                prod_{d' != d} [1 - G(t | tau, delta_x', b_x')]
#
#  g(.) is scored via ddiffusion() (as ddm_likelihood() already does, coded
#  as "upper" since decision_index is always the winning accumulator's own
#  d). The survival term 1-G(.) for each COMPETING accumulator d' (same
#  stimulus s, different candidate response) is scored via pdiffusion(),
#  rtdists' CDF, again coded "upper" (i.e. the probability that accumulator
#  d' would itself have already hit its own boundary by time rt, regardless
#  of what was actually observed) and then complemented.
#
#  This is the function that was MISSING from both the cluster-allocation
#  Gibbs step (functions_DDM.R Step 4) and the two-stage competitor
#  (competitors.R neg_loglik_subject): both previously only ever scored the
#  observed cell's own density, never the competing accumulators' survival,
#  so neither ever penalised/rewarded how "close" the race was.
#
#  @param y              c(rt, response) for this trial
#  @param delta_cell     length-D vector, drift of each candidate response
#                        d = 1..D, all sharing the same stimulus s as this
#                        trial
#  @param b_cell         length-D vector, boundary of each candidate
#                        response, same order as delta_cell
#  @param tau            subject-level non-decision time
#  @param decision_index observed response d (1-indexed, matches the
#                        position in delta_cell/b_cell)
# =============================================================================

ddm_likelihood_race <- function(y, delta_cell, b_cell, tau, decision_index) {
  rt <- y[1]
  D_local <- length(delta_cell)
  
  if (is.na(decision_index) || decision_index < 1 || decision_index > D_local) {
    return(1e-10)
  }
  
  # Winning accumulator's own density (always "upper": decision_index IS
  # this accumulator's own response index by construction)
  g_win <- ddiffusion(rt, response = "upper",
                      a = b_cell[decision_index], v = delta_cell[decision_index],
                      t0 = tau, z = b_cell[decision_index] / 2)
  if (is.na(g_win) || g_win < 1e-10) g_win <- 1e-10
  
  lik <- g_win
  
  for (d in seq_len(D_local)) {
    if (d == decision_index) next
    
    if (rt <= tau) {
      surv <- 1  # competitor accumulator hasn't even started yet
    } else {
      Gt <- tryCatch(
        pdiffusion(rt, response = "upper",
                   a = b_cell[d], v = delta_cell[d], t0 = tau, z = b_cell[d] / 2),
        error = function(e) NA_real_
      )
      surv <- if (is.na(Gt)) 1 else 1 - Gt
    }
    surv <- max(surv, 1e-10)
    lik  <- lik * surv
  }
  
  if (is.na(lik) || lik < 1e-10) lik <- 1e-10
  lik
}


# =============================================================================
#  DIRICHLET RNG
# =============================================================================

rdirichlet <- function(alpha, n_components = NULL) {
  if (length(alpha) == 1) {
    if (is.null(n_components)) n_components <- if (exists("K")) K else 3
    alpha <- rep(alpha, n_components)
  }
  x <- rgamma(length(alpha), alpha, 1)
  return(x / sum(x))
}


# =============================================================================
#  NaN-SAFE METROPOLIS-HASTINGS ACCEPTANCE
# =============================================================================

mh_accept <- function(log_accept) {
  if (is.nan(log_accept)) return(FALSE)
  isTRUE(log(runif(1)) < log_accept)
}


# =============================================================================
#  Conjugate posterior for alpha_k  (Normal-Normal, sigma_k^2 known)
# =============================================================================

update_alpha <- function(k, params, data, hyper) {
  idx_k <- which(params$ci == k)
  
  if (length(idx_k) == 0) {
    return(rnorm(1, mean = hyper$mu0, sd = hyper$sigma0))
  }
  
  prior_prec <- 1 / hyper$sigma0^2
  lik_prec   <- 1 / params$sigma2[k]
  
  sum_prec   <- prior_prec
  sum_prec_y <- prior_prec * hyper$mu0
  
  for (i in idx_k) {
    mu_beta <- sum(params$beta[k, ] * data$Z[i, ])
    for (x in 1:hyper$nX) {
      for (r in 1:hyper$R) {
        resid      <- params$delta[i, x, r] - mu_beta
        sum_prec   <- sum_prec   + lik_prec
        sum_prec_y <- sum_prec_y + lik_prec * resid
      }
    }
  }
  
  v_post <- 1 / sum_prec
  m_post <- sum_prec_y * v_post
  return(rnorm(1, mean = m_post, sd = sqrt(v_post)))
}


# =============================================================================
#  Conjugate posterior for sigma_k^2  (Inverse-Gamma)
# =============================================================================

update_sigma2 <- function(k, params, data, hyper) {
  idx_k <- which(params$ci == k)
  
  if (length(idx_k) == 0) {
    return(1 / rgamma(1, shape = hyper$a0, rate = hyper$b0))
  }
  
  SS <- 0
  n  <- 0
  for (i in idx_k) {
    mu <- params$alpha[k] + sum(params$beta[k, ] * data$Z[i, ])
    for (x in 1:hyper$nX) {
      for (r in 1:hyper$R) {
        resid <- params$delta[i, x, r] - mu
        SS    <- SS + resid^2
        n     <- n  + 1
      }
    }
  }
  
  a_post <- hyper$a0 + n / 2
  b_post <- hyper$b0 + SS / 2
  sigma2_draw <- 1 / rgamma(1, shape = a_post, rate = b_post)
  sigma2_draw <- max(sigma2_draw, hyper$sigma_min^2)
  return(sigma2_draw)
}


# =============================================================================
#  Update of the boundary b_{x,k}(r)  (MH on (0,1) scale, then rescaled)
# =============================================================================

logit  <- function(p) log(p / (1 - p))
invlogit <- function(z) 1 / (1 + exp(-z))

update_boundary <- function(x_idx, k, r, params, data, hyper, proposal_sd) {
  
  b_curr      <- params$b[x_idx, k, r]
  btilde_curr <- (b_curr - hyper$u_b) / (hyper$v_b - hyper$u_b)
  btilde_curr <- min(max(btilde_curr, 1e-6), 1 - 1e-6)
  
  z_curr  <- logit(btilde_curr)
  z_prop  <- rnorm(1, mean = z_curr, sd = proposal_sd$b)
  btilde_prop <- invlogit(z_prop)
  btilde_prop <- min(max(btilde_prop, 1e-6), 1 - 1e-6)
  b_prop  <- hyper$u_b + (hyper$v_b - hyper$u_b) * btilde_prop
  
  a1_k <- params$a1[k]
  a2_k <- params$a2[k]
  
  log_prior_ratio <- dbeta(btilde_prop, a1_k, a2_k, log = TRUE) -
    dbeta(btilde_curr, a1_k, a2_k, log = TRUE)
  
  log_jac_prop <- log(btilde_prop) + log(1 - btilde_prop)
  log_jac_curr <- log(btilde_curr) + log(1 - btilde_curr)
  log_jac_ratio <- log_jac_prop - log_jac_curr
  
  idx_k <- which(params$ci == k)
  log_lik_ratio <- 0
  
  d_s <- data$x_map[x_idx, ]
  d   <- d_s[1]
  s   <- d_s[2]
  
  # "decision==d" filter removed (previous patch): scores BOTH trials this
  # accumulator won ("upper") and trials it lost to a same-stimulus
  # competitor ("lower"), instead of only the won trials.
  for (i in idx_k) {
    idx_obs <- which(data$subject == i &
                       data$stimulus == s & data$block == r)
    for (ii in idx_obs) {
      y  <- data$y[ii, ]
      lp <- ddm_likelihood(y, params$delta[i, x_idx, r], params$tau[i],
                           b_prop, decision_index = d)
      lc <- ddm_likelihood(y, params$delta[i, x_idx, r], params$tau[i],
                           b_curr, decision_index = d)
      if (lp > 0 && lc > 0) log_lik_ratio <- log_lik_ratio + log(lp) - log(lc)
    }
  }
  
  log_accept <- log_prior_ratio + log_jac_ratio + log_lik_ratio
  accepted   <- mh_accept(log_accept)
  
  if (accepted) return(b_prop)
  return(b_curr)
}


# =============================================================================
#  Update of the shape hyperparameters (a1_k, a2_k)
# =============================================================================

update_boundary_shape <- function(k, params, data, hyper, proposal_sd) {
  
  a1_curr <- params$a1[k]
  a2_curr <- params$a2[k]
  
  log_a1_prop <- rnorm(1, mean = log(a1_curr), sd = proposal_sd$a_shape)
  log_a2_prop <- rnorm(1, mean = log(a2_curr), sd = proposal_sd$a_shape)
  
  log_a_clamp <- c(-20, 20)
  log_a1_prop <- min(max(log_a1_prop, log_a_clamp[1]), log_a_clamp[2])
  log_a2_prop <- min(max(log_a2_prop, log_a_clamp[1]), log_a_clamp[2])
  
  a1_prop <- exp(log_a1_prop)
  a2_prop <- exp(log_a2_prop)
  
  btilde_vals <- numeric(0)
  for (x_idx in 1:hyper$nX) {
    for (r in 1:hyper$R) {
      b_val <- params$b[x_idx, k, r]
      bt    <- (b_val - hyper$u_b) / (hyper$v_b - hyper$u_b)
      bt    <- min(max(bt, 1e-6), 1 - 1e-6)
      btilde_vals <- c(btilde_vals, bt)
    }
  }
  
  log_lik_prop <- sum(dbeta(btilde_vals, a1_prop, a2_prop, log = TRUE))
  log_lik_curr <- sum(dbeta(btilde_vals, a1_curr, a2_curr, log = TRUE))
  
  log_prior_prop <- dgamma(a1_prop, shape = hyper$kappa1, rate = hyper$lambda1, log = TRUE) +
    dgamma(a2_prop, shape = hyper$kappa2, rate = hyper$lambda2, log = TRUE)
  log_prior_curr <- dgamma(a1_curr, shape = hyper$kappa1, rate = hyper$lambda1, log = TRUE) +
    dgamma(a2_curr, shape = hyper$kappa2, rate = hyper$lambda2, log = TRUE)
  
  log_jac_ratio <- log(a1_prop) - log(a1_curr) + log(a2_prop) - log(a2_curr)
  
  log_accept <- (log_lik_prop + log_prior_prop) - (log_lik_curr + log_prior_curr) +
    log_jac_ratio
  
  accepted <- mh_accept(log_accept)
  
  if (accepted) return(c(a1_prop, a2_prop))
  return(c(a1_curr, a2_curr))
}


# =============================================================================
#  MAIN MCMC ITERATION
# =============================================================================

mcmc_iteration <- function(params, data, hyper, proposal_sd,
                           acceptance_tracker = NULL, iter = NULL) {
  
  # ----------------------------------------------------------
  # 1. Update tau_i  (MH, log-normal proposal, per subject)
  # ----------------------------------------------------------
  for (i in 1:hyper$N) {
    tau_curr <- params$tau[i]
    tau_prop <- rlnorm(1, log(tau_curr), proposal_sd$tau)
    
    if (tau_prop <= 0 || tau_prop >= hyper$tau_max) {
      if (!is.null(acceptance_tracker)) acceptance_tracker$update("tau", FALSE)
      next
    }
    
    log_prior_ratio <- dunif(tau_prop, min = 0, max = hyper$tau_max, log = TRUE) -
      dunif(tau_curr, min = 0, max = hyper$tau_max, log = TRUE)
    
    log_lik_ratio <- 0
    idx <- which(data$subject == i)
    for (ii in idx) {
      x_idx <- data$x_idx[ii]
      r     <- data$block[ii]
      d     <- data$decision[ii]
      y     <- data$y[ii, ]
      k     <- params$ci[i]
      b_val <- params$b[x_idx, k, r]
      lp <- ddm_likelihood(y, params$delta[i, x_idx, r], tau_prop, b_val, decision_index = d)
      lc <- ddm_likelihood(y, params$delta[i, x_idx, r], tau_curr, b_val, decision_index = d)
      if (lp > 0 && lc > 0) log_lik_ratio <- log_lik_ratio + log(lp) - log(lc)
    }
    
    log_accept <- log_prior_ratio + log_lik_ratio +
      dlnorm(tau_curr, log(tau_prop), proposal_sd$tau, log = TRUE) -
      dlnorm(tau_prop, log(tau_curr), proposal_sd$tau, log = TRUE)
    
    accepted <- mh_accept(log_accept)
    if (accepted) params$tau[i] <- tau_prop
    if (!is.null(acceptance_tracker)) acceptance_tracker$update("tau", accepted)
  }
  
  # ----------------------------------------------------------
  # 2. Update beta_k / gamma_k  (spike-and-slab, per cluster)
  # ----------------------------------------------------------
  for (k in 1:hyper$K) {
    gamma_curr <- params$gamma[k, ]
    j          <- sample(1:hyper$p, 1)
    gamma_prop <- gamma_curr
    gamma_prop[j] <- 1 - gamma_curr[j]
    
    beta_prop <- params$beta[k, ]
    if (gamma_prop[j] == 1) {
      beta_prop[j] <- rnorm(1, mean = params$beta[k, j], sd = proposal_sd$beta)
    } else {
      beta_prop[j] <- 0
    }
    
    eta_j <- params$eta[j]
    log_prior_gamma_prop <- dbinom(gamma_prop[j], 1, eta_j, log = TRUE)
    log_prior_gamma_curr <- dbinom(gamma_curr[j], 1, eta_j, log = TRUE)
    log_prior_beta_prop  <- if (gamma_prop[j] == 1) dnorm(beta_prop[j],        0, sqrt(hyper$sigma_slab), log = TRUE) else 0
    log_prior_beta_curr  <- if (gamma_curr[j] == 1) dnorm(params$beta[k, j],   0, sqrt(hyper$sigma_slab), log = TRUE) else 0
    log_prior_ratio <- (log_prior_gamma_prop + log_prior_beta_prop) -
      (log_prior_gamma_curr + log_prior_beta_curr)
    
    idx_k <- which(params$ci == k)
    log_lik_ratio <- 0
    sd_k <- sqrt(params$sigma2[k])
    
    for (i in idx_k) {
      mu_prop <- sum(beta_prop        * data$Z[i, ])
      mu_curr <- sum(params$beta[k, ] * data$Z[i, ])
      for (x_idx in 1:hyper$nX) {
        for (r in 1:hyper$R) {
          dv <- params$delta[i, x_idx, r]
          log_lik_ratio <- log_lik_ratio +
            dnorm(dv, mean = params$alpha[k] + mu_prop, sd = sd_k, log = TRUE) -
            dnorm(dv, mean = params$alpha[k] + mu_curr, sd = sd_k, log = TRUE)
        }
      }
    }
    
    log_accept <- log_prior_ratio + log_lik_ratio
    accepted   <- mh_accept(log_accept)
    if (accepted) {
      params$gamma[k, ] <- gamma_prop
      params$beta[k, ]  <- beta_prop
    }
    if (!is.null(acceptance_tracker)) acceptance_tracker$update("gamma_beta", accepted)
  }
  
  # ----------------------------------------------------------
  # 3. Update delta_{i,x}(r)  (MH, normal proposal)
  # ----------------------------------------------------------
  for (i in 1:hyper$N) {
    k <- params$ci[i]
    mu_i <- params$alpha[k] + sum(params$beta[k, ] * data$Z[i, ])
    sd_k <- sqrt(params$sigma2[k])
    
    for (x_idx in 1:hyper$nX) {
      for (r in 1:hyper$R) {
        delta_curr <- params$delta[i, x_idx, r]
        delta_prop <- rnorm(1, mean = delta_curr, sd = proposal_sd$delta)
        
        log_prior_ratio <- dnorm(delta_prop, mean = mu_i, sd = sd_k, log = TRUE) -
          dnorm(delta_curr, mean = mu_i, sd = sd_k, log = TRUE)
        
        log_lik_ratio <- 0
        d_s <- data$x_map[x_idx, ]
        d   <- d_s[1]; s <- d_s[2]
        b_val <- params$b[x_idx, k, r]
        
        # "decision==d" filter removed (previous patch) — see update_boundary()
        idx <- which(data$subject == i &
                       data$stimulus == s & data$block == r)
        for (ii in idx) {
          y  <- data$y[ii, ]
          lp <- ddm_likelihood(y, delta_prop, params$tau[i], b_val, decision_index = d)
          lc <- ddm_likelihood(y, delta_curr, params$tau[i], b_val, decision_index = d)
          if (lp > 0 && lc > 0) log_lik_ratio <- log_lik_ratio + log(lp) - log(lc)
        }
        
        log_accept <- log_prior_ratio + log_lik_ratio
        accepted   <- mh_accept(log_accept)
        if (accepted) params$delta[i, x_idx, r] <- delta_prop
        if (!is.null(acceptance_tracker)) acceptance_tracker$update("delta", accepted)
      }
    }
  }
  
  # ----------------------------------------------------------
  # 4. Update cluster assignments c_i  (Gibbs, log-sum-exp)
  #
  #  [FIXED] Now uses ddm_likelihood_race() (full eq. 2: own-cell density
  #  x product of competitor-cell survival probabilities), instead of only
  #  scoring the observed cell's own density. For each trial we need the
  #  (delta, b) of every candidate response d'=1..D for that trial's
  #  stimulus s, not just the observed cell x_idx.
  # ----------------------------------------------------------
  for (i in 1:hyper$N) {
    idx_i     <- which(data$subject == i)
    log_probs <- numeric(hyper$K)
    
    for (k in 1:hyper$K) {
      log_prob <- log(params$omega[k] + 1e-300)
      
      mu_i <- params$alpha[k] + sum(params$beta[k, ] * data$Z[i, ])
      sd_k <- sqrt(params$sigma2[k])
      
      for (x_idx in 1:hyper$nX) {
        for (r in 1:hyper$R) {
          log_prob <- log_prob +
            dnorm(params$delta[i, x_idx, r], mean = mu_i, sd = sd_k, log = TRUE)
        }
      }
      
      for (obs_idx in idx_i) {
        s     <- data$stimulus[obs_idx]
        d     <- data$decision[obs_idx]
        r     <- data$block[obs_idx]
        y     <- data$y[obs_idx, ]
        
        # all candidate cells x'=(d', s) sharing this trial's stimulus,
        # ordered by d' = 1..D, so index d directly picks the winner
        x_idx_cells <- vapply(seq_len(hyper$D), function(dd)
          which(data$x_map[, 1] == dd & data$x_map[, 2] == s), integer(1))
        
        delta_cell <- params$delta[i, x_idx_cells, r]
        b_cell     <- params$b[x_idx_cells, k, r]
        
        lik <- ddm_likelihood_race(y, delta_cell, b_cell, params$tau[i],
                                   decision_index = d)
        if (lik > 0) log_prob <- log_prob + log(lik)
      }
      
      log_probs[k] <- log_prob
    }
    
    log_probs <- log_probs - max(log_probs)
    probs     <- exp(log_probs)
    probs     <- probs / sum(probs)
    
    if (any(is.nan(probs)) || sum(probs) < 1e-10) {
      probs <- rep(1 / hyper$K, hyper$K)
    }
    
    params$ci[i] <- sample(seq_len(hyper$K), 1, prob = probs)
  }
  
  # ----------------------------------------------------------
  # 5. Update mixture weights omega  (Dirichlet conjugate)
  # ----------------------------------------------------------
  n_k <- tabulate(params$ci, nbins = hyper$K)
  params$omega <- rdirichlet(hyper$alpha0 + n_k, n_components = hyper$K)
  
  # ----------------------------------------------------------
  # 6. Update alpha_k and sigma_k^2  (conjugate, scalar)
  # ----------------------------------------------------------
  for (k in 1:hyper$K) {
    params$alpha[k]  <- update_alpha(k, params, data, hyper)
    params$sigma2[k] <- update_sigma2(k, params, data, hyper)
  }
  
  # ----------------------------------------------------------
  # 7. Update boundary b_{x,k}(r)  (MH, logit-Normal proposal)
  # ----------------------------------------------------------
  for (k in 1:hyper$K) {
    for (x_idx in 1:hyper$nX) {
      for (r in 1:hyper$R) {
        b_new <- update_boundary(x_idx, k, r, params, data, hyper, proposal_sd)
        accepted <- !isTRUE(all.equal(b_new, params$b[x_idx, k, r]))
        params$b[x_idx, k, r] <- b_new
        if (!is.null(acceptance_tracker)) acceptance_tracker$update("b", accepted)
      }
    }
  }
  
  # ----------------------------------------------------------
  # 8. Update boundary shape hyperparameters (a1_k, a2_k)
  # ----------------------------------------------------------
  for (k in 1:hyper$K) {
    a_new <- update_boundary_shape(k, params, data, hyper, proposal_sd)
    accepted <- !isTRUE(all.equal(a_new, c(params$a1[k], params$a2[k])))
    params$a1[k] <- a_new[1]
    params$a2[k] <- a_new[2]
    if (!is.null(acceptance_tracker)) acceptance_tracker$update("a_shape", accepted)
  }
  
  # ----------------------------------------------------------
  # 9. Update eta_j  (Beta conjugate)
  # ----------------------------------------------------------
  for (j in 1:hyper$p) {
    sum_gamma <- sum(params$gamma[, j])
    params$eta[j] <- rbeta(1,
                           hyper$u_eta + sum_gamma,
                           hyper$v_eta + hyper$K - sum_gamma)
  }
  
  return(params)
}


# =============================================================================
#  Acceptance tracker
# =============================================================================

track_acceptance_rates <- function() {
  ac <- list(tau_accept = 0, tau_total = 0,
             delta_accept = 0, delta_total = 0,
             b_accept = 0, b_total = 0,
             gamma_beta_accept = 0, gamma_beta_total = 0,
             a_shape_accept = 0, a_shape_total = 0)
  
  update_acceptance <- function(parameter, accepted) {
    if (accepted) ac[[paste0(parameter, "_accept")]] <<- ac[[paste0(parameter, "_accept")]] + 1
    ac[[paste0(parameter, "_total")]] <<- ac[[paste0(parameter, "_total")]] + 1
  }
  
  get_acceptance_rates <- function() {
    rates <- list()
    for (param in c("tau", "delta", "b", "gamma_beta", "a_shape")) {
      tot <- ac[[paste0(param, "_total")]]
      rates[[param]] <- if (tot > 0) ac[[paste0(param, "_accept")]] / tot else 0
    }
    rates
  }
  
  print_acceptance_rates <- function() {
    rates <- get_acceptance_rates()
    cat("Metropolis Acceptance Rates:\n==========================\n")
    for (param in names(rates)) {
      cat(sprintf("%s: %.1f%% (%d/%d)\n", param, rates[[param]] * 100,
                  ac[[paste0(param, "_accept")]], ac[[paste0(param, "_total")]]))
    }
  }
  
  list(update = update_acceptance, get_rates = get_acceptance_rates,
       print_rates = print_acceptance_rates)
}


# =============================================================================
#  Adaptive tuning
# =============================================================================

default_sd_bounds <- list(
  tau     = c(0.01, 0.5),
  delta   = c(0.01, 1.0),
  b       = c(0.05, 1.5),
  beta    = c(0.01, 1.0),
  a_shape = c(0.02, 1.0)
)

adaptive_tuning <- function(acceptance_tracker, proposal_sd, target_rate = 0.3,
                            tuning_interval = 100,
                            sd_bounds = default_sd_bounds) {
  rates <- acceptance_tracker$get_rates()
  
  adjust_sd <- function(current_sd, current_rate) {
    if      (current_rate > 0.50)               current_sd * 1.10
    else if (current_rate < 0.10)               current_sd * 0.90
    else if (current_rate > target_rate * 1.2)  current_sd * 1.05
    else if (current_rate < target_rate * 0.8)  current_sd * 0.95
    else                                         current_sd
  }
  
  clamp <- function(value, bounds) max(bounds[1], min(bounds[2], value))
  
  param_key <- list(tau = "tau", delta = "delta", b = "b",
                    gamma_beta = "beta", a_shape = "a_shape")
  
  new_proposal_sd <- proposal_sd
  cat("Adaptive Tuning:\n================\n")
  for (rate_name in names(rates)) {
    if (rates[[rate_name]] <= 0) next
    key      <- param_key[[rate_name]]
    bounds   <- sd_bounds[[key]]
    raw_new  <- adjust_sd(proposal_sd[[key]], rates[[rate_name]])
    new_val  <- clamp(raw_new, bounds)
    new_proposal_sd[[key]] <- new_val
    cat(sprintf("%s: rate=%.1f%%  SD: %.4f -> %.4f  (bounds [%.4f, %.4f])\n",
                rate_name, rates[[rate_name]] * 100,
                proposal_sd[[key]], new_val, bounds[1], bounds[2]))
  }
  cat(sprintf("Target: %.0f%%\n", target_rate * 100))
  
  new_proposal_sd
}

# =============================================================================
#  CHANGELOG
#  1. ddm_likelihood_race() [NEW]: scores the full race likelihood of
#     eq. (2) — own-cell density x product of competitor-cell survival
#     probabilities 1-G(t|.), via pdiffusion(). Used in Step 4.
#  2. mcmc_iteration(), Step 4 (cluster allocation): now uses
#     ddm_likelihood_race() instead of ddm_likelihood() on the observed
#     cell alone — the previously flagged KNOWN REMAINING ISSUE is fixed.
#  3. update_boundary(), Step 3 (delta update): "& data$decision == d"
#     filter removed (carried over from previous patch) — lets
#     ddm_likelihood() score both "won" and "lost" trials for a cell.
#  4. ddm_likelihood(): response==1 special case removed (carried over) —
#     both response==1 and response==2 matched consistently against
#     decision_index.
#  5. mh_accept(), update_boundary_shape() clamps: NaN-safety (carried
#     over, unchanged).
#  6. adaptive_tuning(): per-parameter proposal-SD bounds (carried over,
#     unchanged).
# =============================================================================