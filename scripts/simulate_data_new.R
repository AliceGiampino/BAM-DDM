# =============================================================================
#  simulate_data.R  —  Data generators for the BAM-DDM simulation study
#  Patched version: replaces "unstructured" with "continuous_trait", adds
#  "skewed_clusters", strengthens "single_hier". See PATCH NOTE below and
#  the scenario list further down for the full rationale.
# =============================================================================
#
#  GENERATIVE MECHANISM (read this before changing anything)
#  ------------------------------------------------------------------------
#  functions_DDM.R never evaluates a literal "race" likelihood: for every
#  observed trial (subject i, stimulus s, response d), the cell x=(d,s) is
#  looked up and ddm_likelihood() is called with decision_index = d, which is
#  always equal to the observed response at every call site in
#  mcmc_iteration(). That means resp is *always* coded "upper" -- the model
#  scores rt as the upper-hitting-time density of a private two-boundary
#  Wiener process specific to cell (d,s), with parameters (delta_{(d,s)},
#  b_{(d,s)}) and start z = b/2. The model never separately specifies a
#  choice-probability term P(d | s): only the response-conditional RT
#  density (paper's eq. 1) is ever scored.
#
#  For a symmetric-start (z = a/2) Wiener process, the probability of
#  hitting the upper boundary before the lower one has the closed form
#       P(upper) = (1 - exp(-v a)) / (1 - exp(-2 v a)) = plogis(v * a).
#  To generate data whose likelihood is *exactly* what ddm_likelihood()
#  will score, we therefore:
#    1. choose the response d for stimulus s with probability proportional
#       to p_d = plogis(delta_{(d,s)} * b_{(d,s)})  (one p_d per candidate d)
#    2. draw rt from the cell-(d,s) process *conditional on hitting upper*
#       (rejection sampling from rtdists::rdiffusion)
#  This is the unique generative recipe under which "larger delta_{(d,s)}"
#  means "response d more likely, and not pathologically slow when it
#  happens" -- i.e. it matches the substantive interpretation of drift rate
#  used throughout the paper, and it is internally consistent with the
#  likelihood used for fitting. See the validation in the chat for a numeric
#  check (delta = +-1.2, b = 1.5 gives ~84% accuracy and 0.3-1s RTs).
#
#  Throughout we hard-code D = S = 2 (binary stimulus/response), matching
#  both the paper's application and its simulation-study design.
#
#  -----------------------------------------------------------------------
#  PATCH NOTE (this version)
#  -----------------------------------------------------------------------
#  The previous "single_hier" (K0=1) and "unstructured" (K0=N, i.i.d. per-
#  subject truth) scenarios both give a degenerate TRUE partition (a single
#  cluster, or all-singletons), which is exactly the edge case where ARI is
#  either undefined-by-convention or flat at 0 regardless of how well any
#  method is doing (see analyze_results.R's header note on VI). That's a
#  property of comparing against a degenerate true partition, not evidence
#  about model quality -- but it also meant these two scenarios weren't
#  telling us much substantively. Changes:
#    1. NEW "skewed_clusters": true K0=3, identical cluster geometry to
#       own_separated, but the within-cluster shape of delta is skew-normal
#       instead of Gaussian. Tests whether BAM-DDM's Normal-mixture
#       assumption breaks under a shape (not location/scale) mismatch, and
#       whether the two-stage/k-means competitor -- which never assumed
#       Gaussian clusters to begin with -- is relatively more robust here.
#    2. "unstructured" is REPLACED by "continuous_trait": no discrete
#       clusters at all. Subject-level drift mean and boundary asymmetry
#       are smooth functions of one continuous latent trait that is NOT one
#       of the observed covariates Z (so Z carries no signal: true gamma=0
#       everywhere). This is a genuine "no correctly specified model" null,
#       richer than i.i.d. noise: neighboring subjects (in trait space) are
#       genuinely similar, so a hard partition estimate is testing "how much
#       does BAM-DDM invent spurious clean clusters out of a continuum",
#       which is a more informative question than "can you recover N
#       singletons" (which no method ever will, and shouldn't).
#    3. "single_hier" is KEPT (still the data-generating analogue of the
#       HDDMRegression-style competitor, still checks BAM-DDM doesn't
#       over-cluster a truly unclustered dataset) but strengthened: the two
#       active |beta| coefficients raised (0.6/-0.5 -> 0.9/-0.8) and the
#       within-subject noise tightened (sigma2: 0.20 -> 0.12). It is also
#       now run at a larger N/L than the shared default -- see
#       scenario_overrides in run_simulation_study.R -- since a single
#       hierarchical group only has one component's worth of subjects to
#       pool over, so it needs more of them to pin down beta/PIP precisely.
#       None of this fixes the fact that ARI/VI against a K0=1 truth is
#       intrinsically uninformative -- only delta/tau/boundary RMSE and the
#       PIP/F1 variable-selection metrics were the target of this change.
#  Backward compatibility: simulate_core() gained an optional `skew_true`
#  argument that defaults to all-zero, in which case it takes the exact
#  same code path (plain rnorm(), same RNG draws) as before this patch, so
#  own_separated / own_weak / single_hier are numerically unchanged at a
#  given seed except for the single_hier constant changes described above.
# =============================================================================

library(rtdists)

D <- 2L; S <- 2L
x_map <- as.matrix(expand.grid(d = 1:D, s = 1:S))   # 4 rows: (1,1) (2,1) (1,2) (2,2)
nX <- nrow(x_map)

get_x_idx <- function(d, s, xmap) which(xmap[, 1] == d & xmap[, 2] == s)

p_upper <- function(v, a) plogis(v * a)

#' Draw n values from a skew-normal with EXACT target mean and sd (Azzalini's
#' construction, built from rnorm() alone -- no extra package needed). The
#' shape parameter alpha_skew controls skewness only; mean/sd are matched
#' exactly regardless of alpha_skew, by standardizing the raw skew-normal
#' draw's theoretical mean/variance before rescaling.
#' alpha_skew = 0 is handled as a special case that calls plain rnorm()
#' directly, so every existing (non-skewed) scenario is byte-for-byte
#' unaffected by this patch: same code path, same RNG draws, as before.
rskewnorm_matched <- function(n, mean, sd, alpha_skew = 0) {
  if (alpha_skew == 0) return(rnorm(n, mean = mean, sd = sd))
  delta <- alpha_skew / sqrt(1 + alpha_skew^2)
  u0 <- rnorm(n); v <- rnorm(n)
  u1 <- delta * u0 + sqrt(1 - delta^2) * v
  z  <- ifelse(u0 >= 0, u1, -u1)
  mean_z <- delta * sqrt(2 / pi)
  var_z  <- 1 - 2 * delta^2 / pi
  z_std  <- (z - mean_z) / sqrt(var_z)
  mean + sd * z_std
}

#' Draw one (response, rt) pair for a given stimulus, given the two
#' candidate cells' (delta, b) and a subject's non-decision time.
sim_one_trial <- function(delta_cell, b_cell, tau, max_try = 500) {
  # delta_cell, b_cell: length-D vectors, one entry per candidate response d
  pu <- p_upper(delta_cell, b_cell)
  pu[!is.finite(pu)] <- 0.5
  probs <- pu / sum(pu)
  d <- sample.int(D, 1, prob = probs)
  v <- delta_cell[d]; b <- b_cell[d]
  for (k in 1:max_try) {
    draw <- rdiffusion(1, a = b, v = v, t0 = tau, z = b / 2)
    if (draw$response == "upper") return(c(d = d, rt = draw$rt))
  }
  # extremely unlikely fallback (p_d underflowed to ~0): just return the draw
  c(d = d, rt = draw$rt)
}

#' Core generator: given a FULLY specified set of true parameters, simulate
#' a complete BAM-DDM-format dataset (any K0 >= 1, including K0 = 1 or
#' K0 = N as special/degenerate cases used by the "single_hier" and
#' "continuous_trait" scenarios below).
#'
#' @param N,R,L          number of subjects, blocks, trials-per-block
#' @param p              number of subject-level covariates
#' @param ci_true         length-N vector of true cluster labels in 1..K0
#' @param alpha_true,beta_true,sigma2_true  length-K0 / K0 x p / length-K0
#' @param a1_true,a2_true length-K0 boundary shape parameters
#' @param u_b,v_b         boundary rescaling range
#' @param tau_range       c(min,max) for the *true* non-decision times
#' @param Z               N x p covariate matrix (generated if NULL)
#' @param skew_true       length-K0 skew-normal shape parameter per
#'                        component, applied to delta's within-component
#'                        noise. Defaults to all-zero (i.e. plain Gaussian,
#'                        identical to the pre-patch behavior). Only
#'                        "skewed_clusters" below passes anything nonzero.
simulate_core <- function(N, R, L, p, ci_true, alpha_true, beta_true,
                          sigma2_true, a1_true, a2_true, u_b, v_b,
                          tau_range = c(0.15, 0.45), Z = NULL,
                          skew_true = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  K0 <- length(alpha_true)
  if (is.null(Z)) Z <- matrix(rnorm(N * p), N, p)
  if (is.null(skew_true)) skew_true <- rep(0, K0)

  tau_true <- runif(N, tau_range[1], tau_range[2])

  delta_true <- array(NA_real_, dim = c(N, nX, R))
  for (i in 1:N) {
    k <- ci_true[i]
    mu_i <- alpha_true[k] + sum(beta_true[k, ] * Z[i, ])
    delta_true[i, , ] <- rskewnorm_matched(nX * R, mean = mu_i, sd = sqrt(sigma2_true[k]),
                                           alpha_skew = skew_true[k])
  }

  btilde_true <- array(NA_real_, dim = c(nX, K0, R))
  for (k in 1:K0) btilde_true[, k, ] <- rbeta(nX * R, a1_true[k], a2_true[k])
  b_true <- u_b + (v_b - u_b) * btilde_true

  rows <- vector("list", N * R * L)
  cnt <- 0L
  for (i in 1:N) {
    k <- ci_true[i]
    for (r in 1:R) {
      for (l in 1:L) {
        s <- sample.int(S, 1)                 # balanced random stimulus
        cells_d <- 1:D
        x_idx_d <- sapply(cells_d, function(d) get_x_idx(d, s, x_map))
        delta_cell <- delta_true[i, x_idx_d, r]
        b_cell     <- b_true[x_idx_d, k, r]
        out <- sim_one_trial(delta_cell, b_cell, tau_true[i])
        cnt <- cnt + 1L
        rows[[cnt]] <- data.frame(subject = i, block = r, trial = l,
                                  stimulus = s, decision = out["d"],
                                  rt = out["rt"])
      }
    }
  }
  obs <- do.call(rbind, rows)
  obs$x_idx <- mapply(get_x_idx, obs$decision, obs$stimulus, MoreArgs = list(xmap = x_map))

  data <- list(
    y        = cbind(obs$rt, obs$decision),
    subject  = obs$subject,
    block    = obs$block,
    stimulus = obs$stimulus,
    decision = obs$decision,
    x_idx    = obs$x_idx,
    x_map    = x_map,
    Z        = Z
  )

  truth <- list(
    K0 = K0, ci = ci_true, alpha = alpha_true, beta = beta_true,
    gamma = (beta_true != 0) * 1, sigma2 = sigma2_true,
    delta = delta_true, tau = tau_true, b = b_true,
    a1 = a1_true, a2 = a2_true, omega = as.numeric(table(factor(ci_true, levels = 1:K0))) / N
  )

  list(data = data, truth = truth, dims = list(N = N, R = R, L = L, p = p, D = D, S = S, nX = nX))
}

# -----------------------------------------------------------------------
#  Scenario configurations
# -----------------------------------------------------------------------
#  1. own_separated    : data generated from BAM-DDM itself, K0 = 3 well
#                        separated clusters, sparse covariate signal.
#  2. own_weak         : same generative family, K0 = 3 but weakly separated
#                        cluster means and a weaker, partially-overlapping
#                        covariate signal -- stresses cluster/partition and
#                        variable-selection recovery (paper's points i & iv).
#  3. skewed_clusters  : SAME cluster geometry as own_separated (K0 = 3,
#                        identical alpha/beta/boundary-shape truth), but the
#                        within-cluster distribution of delta is skew-normal
#                        instead of Gaussian (cluster 1 strongly right-
#                        skewed, cluster 2 strongly left-skewed, cluster 3
#                        left as a symmetric in-dataset control), with mean
#                        and variance matched exactly to the Gaussian
#                        version. This isolates the effect of BAM-DDM's
#                        Normal-mixture assumption being wrong in SHAPE
#                        ONLY, and lets you compare against two_stage, whose
#                        k-means step makes no Gaussianity assumption at all.
#  4. continuous_trait : NO true cluster structure of any kind. Every
#                        subject's drift mean AND boundary asymmetry are
#                        smooth, monotone functions of a single continuous
#                        latent trait, and that trait is NOT one of the
#                        observed covariates Z (so Z is pure noise: true
#                        gamma = 0 everywhere). K0 is set to N purely so the
#                        data structures line up with the rest of the
#                        pipeline (one "own cluster" per subject) -- there
#                        is no K to recover and no correct number of
#                        components, so ARI/VI here should be read as "how
#                        much does BAM-DDM over-cluster a smooth continuum"
#                        rather than genuine partition recovery. This
#                        replaces the old "unstructured" scenario (i.i.d.
#                        per-subject truth, K0 = N), which had the same
#                        degenerate-partition problem but no substantive
#                        continuum story attached to it.
#  5. single_hier      : data generated from a *single* hierarchical
#                        regression DDM with EEG covariates and NO cluster
#                        structure (K0 = 1) -- the data-generating analogue
#                        of the HDDM-style competitor, and a check for
#                        whether BAM-DDM over-fits spurious clusters when
#                        the truth has none. Compared to the original
#                        version of this scenario, the covariate signal is
#                        stronger (|beta| raised from {0.6,-0.5} to
#                        {0.9,-0.8}) and the within-subject noise is
#                        tighter (sigma2: 0.20 -> 0.12), and
#                        run_simulation_study.R now runs this scenario at
#                        N=40, L=60 instead of the shared N=24, L=40
#                        default (see scenario_overrides there). This does
#                        NOT fix the fact that ARI/VI-vs-partition is
#                        meaningless at K0=1 -- that is intrinsic to having
#                        a single true cluster, not a calibration issue --
#                        but it gives delta/tau/boundary RMSE and the
#                        PIP/F1 variable-selection metrics enough signal
#                        and enough subjects to be informative instead of
#                        noise-dominated.
# -----------------------------------------------------------------------

simulate_scenario <- function(scenario = c("own_separated", "own_weak", "skewed_clusters",
                                           "continuous_trait", "single_hier"),
                              N = 24, R = 3, L = 40, p = 3,
                              u_b = 0.3, v_b = 3.0, seed = NULL) {
  scenario <- match.arg(scenario)
  skew_true <- NULL   # only skewed_clusters sets this to something nonzero

  if (scenario == "own_separated") {
    K0 <- 3
    cluster_sizes <- rep(N %/% K0, K0); cluster_sizes[K0] <- N - sum(cluster_sizes[-K0])
    ci_true <- rep(1:K0, times = cluster_sizes)
    alpha_true  <- c(-1.2, 0.0, 1.2)
    beta_true   <- matrix(0, K0, p)
    beta_true[1, 1] <-  0.9     # cluster 1 driven by covariate 1 (e.g. CPP)
    beta_true[2, 2] <- -0.7     # cluster 2 driven by covariate 2 (e.g. N200)
    beta_true[3, ]  <- 0        # cluster 3: no active covariate
    sigma2_true <- c(0.12, 0.12, 0.12)
    a1_true <- c(4, 2, 6); a2_true <- c(4, 6, 2)   # symmetric / impulsive / cautious

  } else if (scenario == "own_weak") {
    K0 <- 3
    cluster_sizes <- rep(N %/% K0, K0); cluster_sizes[K0] <- N - sum(cluster_sizes[-K0])
    ci_true <- rep(1:K0, times = cluster_sizes)
    alpha_true  <- c(-0.35, 0.0, 0.35)             # weak separation
    beta_true   <- matrix(0, K0, p)
    beta_true[1, 1] <-  0.35
    beta_true[2, 2] <- -0.30
    beta_true[3, 1] <-  0.15                       # partial covariate overlap
    sigma2_true <- c(0.25, 0.25, 0.25)              # noisier component
    a1_true <- c(4, 3, 5); a2_true <- c(4, 5, 3)    # weaker boundary contrast

  } else if (scenario == "skewed_clusters") {
    K0 <- 3
    cluster_sizes <- rep(N %/% K0, K0); cluster_sizes[K0] <- N - sum(cluster_sizes[-K0])
    ci_true <- rep(1:K0, times = cluster_sizes)
    alpha_true  <- c(-1.2, 0.0, 1.2)                # identical to own_separated
    beta_true   <- matrix(0, K0, p)
    beta_true[1, 1] <-  0.9
    beta_true[2, 2] <- -0.7
    beta_true[3, ]  <- 0
    sigma2_true <- c(0.12, 0.12, 0.12)
    a1_true <- c(4, 2, 6); a2_true <- c(4, 6, 2)
    # cluster 1: strong right skew, cluster 2: strong left skew,
    # cluster 3: symmetric (Gaussian) in-dataset control
    skew_true <- c(6, -6, 0)

  } else if (scenario == "continuous_trait") {
    # No true clusters at all: drift mean AND boundary asymmetry are smooth
    # functions of one continuous latent trait u_i, unrelated to Z (so Z is
    # pure noise, true gamma = 0 for everyone). K0 = N is bookkeeping only,
    # to keep the data structures (b indexed by "own cluster") consistent
    # with the rest of the pipeline -- there is no true partition, and
    # every subject having a different u_i (hence a different alpha/a1/a2)
    # is a fact about the trait being continuous, not about there being N
    # true clusters. Explicitly seeded here (before simulate_core reseeds
    # internally) so the trait itself is reproducible at a given seed too.
    K0 <- N
    ci_true <- 1:N
    if (!is.null(seed)) set.seed(seed)
    u_trait <- runif(N, -1, 1)
    alpha_true  <- 1.3 * u_trait
    beta_true   <- matrix(0, N, p)
    sigma2_true <- rep(0.15, N)
    a1_true <- pmax(0.5, 4 + 1.5 * u_trait)
    a2_true <- pmax(0.5, 4 - 1.5 * u_trait)

  } else if (scenario == "single_hier") {
    K0 <- 1
    ci_true <- rep(1L, N)
    alpha_true  <- 0.3
    beta_true   <- matrix(c(0.9, -0.8, 0), nrow = 1)  # 2 of 3 covariates active, strengthened
    sigma2_true <- 0.12                                # tightened (was 0.20)
    a1_true <- 4; a2_true <- 4
  }

  simulate_core(N = N, R = R, L = L, p = p, ci_true = ci_true,
                alpha_true = alpha_true, beta_true = beta_true,
                sigma2_true = sigma2_true, a1_true = a1_true, a2_true = a2_true,
                u_b = u_b, v_b = v_b, skew_true = skew_true, seed = seed)
}
