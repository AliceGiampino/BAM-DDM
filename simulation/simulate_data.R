# =============================================================================
#  simulate_data.R  —  Data generators for the BAM-DDM simulation study
#  (model of functions_DDM.R: race of Wald accumulators, drift prior
#   N(alpha_k + beta_k'Z_i, sigma_k^2), cluster-level boundaries)
#
#  Requires functions_DDM.R to be sourced first (race_sim).
#
#  Two generators (argument `generator`):
#    "realistic" (default): as the fitted model, except that the mean drift
#        of the error accumulator is lower than that of the correct one
#        (alpha_k + offset for d = s, alpha_k - offset for d != s). Gives
#        accuracy and RTs in the range of the motivating data
#        (accuracy ~0.75-0.8, mean RT ~0.85-0.95 s). The fitted model treats
#        this offset through the subject-level drifts, as on the real data.
#    "model": exactly the fitted prior (same mean for all cells). Correct and
#        error accumulators then have the same expected drift, so accuracy
#        is ~0.5 on average: correctly specified but unlike the real data.
#  Covariate effects beta_k act on all cells, as in the fitted model, so
#  the true inclusion indicators are well defined in both generators.
# =============================================================================

D <- 2L; S <- 2L
x_map <- as.matrix(expand.grid(d = 1:D, s = 1:S))
x_map <- x_map[order(x_map[, 1], x_map[, 2]), , drop = FALSE]
rownames(x_map) <- NULL
nX <- nrow(x_map)
x_class <- ifelse(x_map[, 1] == x_map[, 2], 1L, 2L)   # 1 = correct, 2 = error

get_x_idx <- function(d, s, xmap) which(xmap[, 1] == d & xmap[, 2] == s)

# skew-normal with the requested mean and sd (alpha_skew = 0: Gaussian)
rskewnorm_matched <- function(n, mean, sd, alpha_skew = 0) {
  if (alpha_skew == 0) return(rnorm(n, mean = mean, sd = sd))
  dl <- alpha_skew / sqrt(1 + alpha_skew^2)
  u0 <- rnorm(n); v <- rnorm(n)
  z  <- ifelse(u0 >= 0, dl * u0 + sqrt(1 - dl^2) * v, -(dl * u0 + sqrt(1 - dl^2) * v))
  z_std <- (z - dl * sqrt(2 / pi)) / sqrt(1 - 2 * dl^2 / pi)
  mean + sd * z_std
}

# Beta shape parameters giving boundaries centred on b_mean
beta_shapes <- function(b_mean, u_b, v_b, conc = 40) {
  m <- (b_mean - u_b) / (v_b - u_b)
  c(a1 = m * conc, a2 = (1 - m) * conc)
}

# alpha_true: K0 x 2 matrix of mean drifts (correct, error) used by the
# realistic generator; the cluster mean of the fitted model is their average.
simulate_core <- function(N, R, L, p, ci_true, alpha_true, beta_true, sigma2_true,
                          b_mean_true, u_b, v_b, generator = c("realistic", "model"),
                          tau_range = c(0.25, 0.45), skew_true = NULL) {
  generator <- match.arg(generator)
  K0 <- nrow(alpha_true)
  if (is.null(skew_true)) skew_true <- rep(0, K0)
  stopifnot(L %% S == 0)
  alpha_k <- rowMeans(alpha_true)                       # cluster mean of the fitted model
  cell_mean <- if (generator == "realistic") alpha_true else cbind(alpha_k, alpha_k)

  Z        <- matrix(rnorm(N * p), N, p)
  tau_true <- runif(N, tau_range[1], tau_range[2])

  delta_true <- array(NA_real_, dim = c(N, nX, R))
  for (i in seq_len(N)) {
    k <- ci_true[i]
    for (cc in 1:2) {
      cells <- which(x_class == cc)
      mu <- cell_mean[k, cc] + sum(beta_true[k, ] * Z[i, ])
      delta_true[i, cells, ] <- rskewnorm_matched(length(cells) * R, mu, sqrt(sigma2_true[k]),
                                                  skew_true[k])
    }
  }

  shapes  <- t(sapply(b_mean_true, beta_shapes, u_b = u_b, v_b = v_b))
  a1_true <- shapes[, "a1"]; a2_true <- shapes[, "a2"]
  b_true  <- array(NA_real_, dim = c(nX, K0, R))
  for (k in seq_len(K0)) b_true[, k, ] <- u_b + (v_b - u_b) * rbeta(nX * R, a1_true[k], a2_true[k])

  rows <- vector("list", N * R * S); cnt <- 0L
  for (i in seq_len(N)) {
    k <- ci_true[i]
    for (r in seq_len(R)) for (s in seq_len(S)) {
      cells <- vapply(seq_len(D), function(d) get_x_idx(d, s, x_map), integer(1))
      sim <- race_sim(L / S, delta_true[i, cells, r], b_true[cells, k, r], tau_true[i])
      cnt <- cnt + 1L
      rows[[cnt]] <- data.frame(subject = i, block = r, stimulus = s,
                                decision = sim$resp, rt = sim$rt)
    }
  }
  obs <- do.call(rbind, rows)
  obs <- obs[order(obs$subject, obs$block), ]
  obs$trial <- ave(obs$rt, obs$subject, obs$block, FUN = seq_along)
  obs$x_idx <- mapply(get_x_idx, obs$decision, obs$stimulus, MoreArgs = list(xmap = x_map))

  data <- list(y = cbind(obs$rt, obs$decision), subject = obs$subject, block = obs$block,
               stimulus = obs$stimulus, decision = obs$decision, x_idx = obs$x_idx,
               x_map = x_map, Z = Z)

  truth <- list(
    K0 = K0, ci = ci_true, generator = generator,
    alpha = alpha_k, alpha_cells = cell_mean, beta = beta_true,
    gamma = (beta_true != 0) * 1L, sigma2 = sigma2_true,
    delta = delta_true, tau = tau_true, b = b_true,
    b_subject = aperm(sapply(seq_len(N), function(i) b_true[, ci_true[i], ], simplify = "array"),
                      c(3, 1, 2)),
    a1 = a1_true, a2 = a2_true,
    omega = as.numeric(table(factor(ci_true, levels = seq_len(K0)))) / N,
    accuracy = mean(obs$decision == obs$stimulus), mean_rt = mean(obs$rt)
  )
  list(data = data, truth = truth, dims = list(N = N, R = R, L = L, p = p, D = D, S = S, nX = nX))
}

simulate_scenario <- function(scenario = c("own_separated", "own_weak", "skewed_clusters",
                                           "continuous_trait", "single_hier"),
                              N = 24, R = 3, L = 40, p = 3,
                              u_b = 0.4, v_b = 3.5, generator = "realistic", seed = NULL) {
  scenario <- match.arg(scenario)
  if (!is.null(seed)) set.seed(seed)
  skew_true <- NULL
  three_sizes <- function(N) { s <- rep(N %/% 3, 3); s[3] <- N - sum(s[-3]); rep(1:3, times = s) }

  if (scenario %in% c("own_separated", "skewed_clusters")) {
    ci_true     <- three_sizes(N)
    alpha_true  <- rbind(c(2.00, 0.80),     # moderate        (acc ~0.76, RT ~0.90 s)
                         c(2.80, 0.60),     # fast, accurate  (acc ~0.85, RT ~0.69 s)
                         c(1.60, 0.80))     # slow, cautious  (acc ~0.72, RT ~1.23 s)
    b_mean_true <- c(1.30, 1.05, 1.70)
    sigma2_true <- rep(0.15^2, 3)
    beta_true   <- matrix(0, 3, p)
    beta_true[1, 1] <-  0.25
    beta_true[2, 2] <- -0.20
    if (scenario == "skewed_clusters") skew_true <- c(6, -6, 0)

  } else if (scenario == "own_weak") {
    ci_true     <- three_sizes(N)
    alpha_true  <- rbind(c(2.00, 0.80),
                         c(2.25, 0.75),
                         c(1.80, 0.80))
    b_mean_true <- c(1.30, 1.20, 1.40)
    sigma2_true <- rep(0.20^2, 3)
    beta_true   <- matrix(0, 3, p)
    beta_true[1, 1] <-  0.15
    beta_true[2, 2] <- -0.12
    beta_true[3, 1] <-  0.08

  } else if (scenario == "continuous_trait") {
    # no discrete clusters: every subject has its own parameters, smooth in a trait
    ci_true     <- seq_len(N)
    trait       <- runif(N, -1, 1)
    alpha_true  <- cbind(2.10 + 0.50 * trait, 0.75 - 0.05 * trait)
    b_mean_true <- 1.35 - 0.25 * trait
    sigma2_true <- rep(0.15^2, N)
    beta_true   <- matrix(0, N, p)

  } else if (scenario == "single_hier") {
    ci_true     <- rep(1L, N)
    alpha_true  <- matrix(c(2.00, 0.80), 1, 2)
    b_mean_true <- 1.30
    sigma2_true <- 0.15^2
    beta_true   <- matrix(c(0.25, -0.20, 0), 1, p)
  }

  simulate_core(N = N, R = R, L = L, p = p, ci_true = ci_true, alpha_true = alpha_true,
                beta_true = beta_true, sigma2_true = sigma2_true, b_mean_true = b_mean_true,
                u_b = u_b, v_b = v_b, generator = generator, skew_true = skew_true)
}
