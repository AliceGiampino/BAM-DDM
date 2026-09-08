# =============================================================================
#  competitors.R  —  Competitor models for the BAM-DDM simulation study
#  Full-race version: neg_loglik_subject() now uses ddm_likelihood_race()
#  (functions_DDM.R) instead of scoring only the observed cell's own
#  density, consistent with eq. (2) and with the fixed Step 4 Gibbs step.
#  Requires functions_DDM.R (for ddm_likelihood_race()) to be sourced first.
# =============================================================================

# -----------------------------------------------------------------------
#  Hand-rolled silhouette score (cluster::silhouette is not available)
# -----------------------------------------------------------------------
silhouette_score <- function(X, cluster_labels) {
  n <- nrow(X)
  k <- length(unique(cluster_labels))
  if (k <= 1 || k >= n) return(NA_real_)
  
  Dmat <- as.matrix(dist(X))
  s <- numeric(n)
  for (i in 1:n) {
    own <- cluster_labels[i]
    same_idx <- which(cluster_labels == own & seq_len(n) != i)
    a_i <- if (length(same_idx) > 0) mean(Dmat[i, same_idx]) else 0
    other_clusters <- setdiff(unique(cluster_labels), own)
    b_i <- min(vapply(other_clusters, function(kk) mean(Dmat[i, cluster_labels == kk]), numeric(1)))
    s[i] <- if (max(a_i, b_i) > 0) (b_i - a_i) / max(a_i, b_i) else 0
  }
  mean(s)
}

choose_k_kmeans <- function(X, k_max = 6, sil_threshold = 0.05, nstart = 10, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(X)
  k_max <- max(2, min(k_max, n - 1))
  
  sil  <- rep(NA_real_, k_max)
  fits <- vector("list", k_max)
  for (k in 2:k_max) {
    fit <- tryCatch(kmeans(X, centers = k, nstart = nstart), error = function(e) NULL)
    if (is.null(fit)) next
    fits[[k]] <- fit
    sil[k] <- silhouette_score(X, fit$cluster)
  }
  
  if (all(is.na(sil))) return(list(k = 1L, cluster = rep(1L, n), silhouette = NA_real_))
  
  best_k <- which.max(sil)
  if (is.na(sil[best_k]) || sil[best_k] < sil_threshold) {
    return(list(k = 1L, cluster = rep(1L, n), silhouette = sil[best_k]))
  }
  list(k = best_k, cluster = fits[[best_k]]$cluster, silhouette = sil[best_k])
}

# -----------------------------------------------------------------------
#  Competitor A: two-stage (per-subject MLE + k-means)
# -----------------------------------------------------------------------

#' Per-subject negative log-likelihood: tau, a single shared boundary b,
#' and one drift value per (cell, block).
#'
#' [FIXED] Now scores the FULL race likelihood of eq. (2) via
#' ddm_likelihood_race(): for each trial, the observed cell's density is
#' multiplied by the survival probability of every competing accumulator
#' (same stimulus s, different candidate response d'). Previously only the
#' observed cell's own density was scored (the same underlying issue as
#' the pre-fix Step 4 Gibbs step in functions_DDM.R), so the likelihood
#' implicitly ignored how "close" the race was on each trial.
neg_loglik_subject <- function(theta, idx_i, data, nX, R) {
  tau <- theta[1]
  b   <- theta[2]
  delta_mat <- matrix(theta[-(1:2)], nX, R)
  
  D_local <- max(data$x_map[, 1])
  
  ll <- 0
  for (ii in idx_i) {
    r <- data$block[ii]
    s <- data$stimulus[ii]
    d <- data$decision[ii]
    y <- data$y[ii, ]
    
    x_idx_cells <- vapply(seq_len(D_local), function(dd)
      which(data$x_map[, 1] == dd & data$x_map[, 2] == s), integer(1))
    
    delta_cell <- delta_mat[x_idx_cells, r]
    b_cell     <- rep(b, D_local)   # two-stage assumes a single shared boundary
    
    lik <- ddm_likelihood_race(y, delta_cell, b_cell, tau, decision_index = d)
    ll  <- ll + log(max(lik, 1e-10))
  }
  -ll
}

#' Fit the two-stage competitor on a full dataset.
fit_two_stage <- function(data, dims, k_max = 6, seed = NULL) {
  N <- dims$N; R <- dims$R; nX <- dims$nX
  
  delta_hat <- matrix(NA_real_, N, nX * R)
  tau_hat   <- numeric(N)
  b_hat     <- numeric(N)
  converged <- logical(N)
  
  for (i in 1:N) {
    idx_i <- which(data$subject == i)
    rt_i  <- data$y[idx_i, 1]
    
    lower <- c(0.01, 0.1, rep(-10, nX * R))
    upper <- c(max(0.02, min(rt_i) - 0.001), 5, rep(10, nX * R))
    init  <- c(max(0.05, 0.5 * min(rt_i)), 1.5, rep(0, nX * R))
    init  <- pmin(pmax(init, lower), upper)
    
    fit <- tryCatch(
      optim(init, neg_loglik_subject, idx_i = idx_i, data = data, nX = nX, R = R,
            method = "L-BFGS-B", lower = lower, upper = upper,
            control = list(maxit = 200)),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      tau_hat[i] <- init[1]; b_hat[i] <- init[2]
      delta_hat[i, ] <- init[-(1:2)]
      converged[i] <- FALSE
    } else {
      tau_hat[i] <- fit$par[1]; b_hat[i] <- fit$par[2]
      delta_hat[i, ] <- fit$par[-(1:2)]
      converged[i] <- (fit$convergence == 0)
    }
  }
  
  km <- choose_k_kmeans(delta_hat, k_max = k_max, seed = seed)
  
  list(tau_hat = tau_hat, b_hat = b_hat, delta_hat = delta_hat,
       ci_hat = km$cluster, K_hat = km$k, silhouette = km$silhouette,
       converged = converged)
}

# -----------------------------------------------------------------------
#  Competitor B: single hierarchical regression DDM (HDDM/HDDMRegression
#  style), obtained as the K=1 special case of the BAM-DDM engine.
#  No changes needed here — inherits the Step 4 race-likelihood fix
#  automatically via run_bamddm_chain() -> mcmc_iteration().
# -----------------------------------------------------------------------

fit_single_hier <- function(data, dims, p, n_iter = 3000, burnin = 1500,
                            thin = 2, adapt_every = 50, seed = NULL,
                            verbose = FALSE, tau_max = 1.2) {
  hyper1 <- build_hyper(N = dims$N, R = dims$R, p = p, K = 1,
                        D = dims$D, S = dims$S, tau_max = tau_max)
  run_bamddm_chain(data, hyper1, n_iter = n_iter, burnin = burnin, thin = thin,
                   adapt_every = adapt_every, seed = seed, verbose = verbose)
}