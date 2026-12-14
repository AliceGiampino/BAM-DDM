# =============================================================================
#  competitors.R  —  Competitor models. Requires functions_DDM.R and
#  fit_bamddm.R to be sourced first.
#
#  TS : per-subject maximum likelihood with the SAME race likelihood as the
#       BAM-DDM (race_loglik), one boundary per subject, then k-means on the
#       estimated drift vectors (number of clusters by silhouette).
#  SH : the BAM-DDM with K = 1, same priors and sampler (Proposition 1).
# =============================================================================

silhouette_score <- function(X, cluster_labels) {
  n <- nrow(X)
  k <- length(unique(cluster_labels))
  if (k <= 1 || k >= n) return(NA_real_)
  Dmat <- as.matrix(dist(X))
  s <- numeric(n)
  for (i in seq_len(n)) {
    own <- cluster_labels[i]
    same <- which(cluster_labels == own & seq_len(n) != i)
    a_i <- if (length(same) > 0) mean(Dmat[i, same]) else 0
    b_i <- min(vapply(setdiff(unique(cluster_labels), own),
                      function(kk) mean(Dmat[i, cluster_labels == kk]), numeric(1)))
    s[i] <- if (max(a_i, b_i) > 0) (b_i - a_i) / max(a_i, b_i) else 0
  }
  mean(s)
}

choose_k_kmeans <- function(X, k_max = 10, sil_threshold = 0.05, nstart = 10, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(X)
  k_max <- max(2, min(k_max, n - 1))
  sil <- rep(NA_real_, k_max); fits <- vector("list", k_max)
  for (k in 2:k_max) {
    fit <- tryCatch(kmeans(X, centers = k, nstart = nstart), error = function(e) NULL)
    if (is.null(fit)) next
    fits[[k]] <- fit
    sil[k] <- silhouette_score(X, fit$cluster)
  }
  if (all(is.na(sil))) return(list(k = 1L, cluster = rep(1L, n), silhouette = NA_real_))
  best_k <- which.max(sil)
  if (sil[best_k] < sil_threshold) return(list(k = 1L, cluster = rep(1L, n), silhouette = sil[best_k]))
  list(k = best_k, cluster = fits[[best_k]]$cluster, silhouette = sil[best_k])
}

# negative log-likelihood of one subject: theta = (tau, b, delta[nX x R])
neg_loglik_subject <- function(theta, rows, cache, nX, R) {
  tau <- theta[1]; b <- theta[2]
  delta <- matrix(theta[-(1:2)], nX, R)
  xc  <- cache$xcell[rows, , drop = FALSE]
  blk <- cache$block[rows]
  V <- matrix(0, length(rows), ncol(xc))
  for (d in seq_len(ncol(xc))) V[, d] <- delta[cbind(xc[, d], blk)]
  B <- matrix(b, length(rows), ncol(xc))
  ll <- sum(race_loglik(cache$rt[rows], cache$resp[rows], tau, V, B))
  if (!is.finite(ll)) return(1e10)
  -ll
}

fit_two_stage <- function(data, dims, hyper, k_max = 10, seed = NULL) {
  if (is.null(data$cache)) data <- prepare_race_data(data, hyper)
  cache <- data$cache
  N <- dims$N; R <- dims$R; nX <- dims$nX
  delta_hat <- matrix(NA_real_, N, nX * R)
  tau_hat <- b_hat <- numeric(N)
  converged <- logical(N)

  for (i in seq_len(N)) {
    rows  <- cache$rows_subj[[i]]
    lower <- c(0.01, 0.2, rep(-10, nX * R))
    upper <- c(max(0.02, cache$min_rt[i] - 0.001), 5, rep(10, nX * R))
    init  <- pmin(pmax(c(0.5 * cache$min_rt[i], 1.3, rep(1, nX * R)), lower), upper)
    fit <- tryCatch(optim(init, neg_loglik_subject, rows = rows, cache = cache, nX = nX, R = R,
                          method = "L-BFGS-B", lower = lower, upper = upper,
                          control = list(maxit = 500)),
                    error = function(e) NULL)
    par <- if (is.null(fit)) init else fit$par
    tau_hat[i] <- par[1]; b_hat[i] <- par[2]; delta_hat[i, ] <- par[-(1:2)]
    converged[i] <- !is.null(fit) && fit$convergence == 0
  }

  km <- choose_k_kmeans(delta_hat, k_max = k_max, seed = seed)
  list(tau_hat = tau_hat, b_hat = b_hat, delta_hat = delta_hat,
       ci_hat = km$cluster, K_hat = km$k, silhouette = km$silhouette, converged = converged)
}

fit_single_hier <- function(data, dims, p, n_iter = 5000, burnin = 1500, thin = 2,
                            adapt_every = 50, seed = NULL, verbose = FALSE) {
  hyper1 <- build_hyper(N = dims$N, R = dims$R, p = p, K = 1, D = dims$D, S = dims$S)
  run_bamddm_chain(data, hyper1, n_iter = n_iter, burnin = burnin, thin = thin,
                   adapt_every = adapt_every, seed = seed, verbose = verbose)
}
