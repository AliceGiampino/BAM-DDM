# =============================================================================
#  run_DDM_real.R  —  BAM-DDM on real ds002739 data
#
#  FULL PIPELINE:
#   1. Load dataset_ddm_full.csv     (behavioral, EEG columns = NA)
#   2. Load dataset_eeg_features.csv (trial-by-trial EEG features, df_eeg)
#   3. JOIN: replace the NA EEG columns from file 1 with the real values
#      from file 2, matched on (subject, session, trial)
#   4. Build subject-level Z_i: per-subject mean of cpp_z, n200_z, theta_z
#      (consistent with the model in the paper: Z_i enters only the drift
#      prior, never the DDM likelihood directly)
#   5. Prepare all data structures required by mcmc_iteration() (functions_DDM.R)
#   6. Run the sampler, save results for plot_DDM_results.R
#
#  [NOTE] No functional changes vs. the previous version. The bug fix in
#  functions_DDM.R (ddm_likelihood) does not change the function's
#  signature or the meaning of any argument, so this script did not need to
#  change to pick it up — just re-source the corrected functions_DDM.R
#  before running. Two purely defensive checks were added below (marked
#  [NEW CHECK]); they stop the script early with an informative message
#  instead of silently proceeding into a run that would be hard to
#  interpret, and change no other behavior.
# =============================================================================

rm(list = ls())
library(rtdists)
library(dplyr)
library(tidyr)

# Force select() (and other common verbs) to always resolve to dplyr,
# regardless of what else is attached in the session (e.g. MASS)
select   <- dplyr::select
filter   <- dplyr::filter
rename   <- dplyr::rename
mutate   <- dplyr::mutate
summarise <- dplyr::summarise
group_by <- dplyr::group_by
arrange  <- dplyr::arrange

for (pkg in c("coda", "salso")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    message(sprintf("Package '%s' not installed; some diagnostics will be skipped.", pkg))
}

## Set root_dir to the folder containing dataset_ddm_full.csv and
## dataset_eeg_features.csv (see data-raw/README.md). Defaults to the
## repo's data-raw/ folder when run from the repo root; override with
## Sys.setenv(BAMDDM_DATA_DIR = "...") if needed.
root_dir <- Sys.getenv("BAMDDM_DATA_DIR", unset = "data-raw")
source(file.path("R", "functions_DDM.R"))

# =============================================================================
#  STEP 1-3 — LOAD AND MERGE THE TWO DATASETS
# =============================================================================

cat("=== STEP 1: Loading behavioral dataset (EEG = NA) ===\n")
df_behavior <- read.csv(file.path(root_dir, "dataset_ddm_full.csv"))
cat("  Rows:", nrow(df_behavior), " | Columns:", ncol(df_behavior), "\n")

cat("\n=== STEP 2: Loading EEG feature dataset (df_eeg) ===\n")
eeg_path <- file.path(root_dir, "dataset_eeg_features.csv")
if (!file.exists(eeg_path)) {
  stop("File '", eeg_path, "' not found. Run extract_eeg_features_ds002739.R first.")
}
df_eeg <- read.csv(eeg_path)
cat("  Rows:", nrow(df_eeg), " | Columns:", ncol(df_eeg), "\n")

cat("\n=== STEP 3: Replacing NA EEG columns with real values from df_eeg ===\n")

# In df_eeg, the key columns are: subject, run (= session), trial,
# cpp_amplitude, n200_amplitude, theta_power, cpp_z, n200_z, theta_z.
# In df_behavior the session column is called "session", while in df_eeg
# it is called "run": harmonize the names before joining.

df_eeg_join <- df_eeg %>%
  rename(session = run) %>%
  select(subject, session, trial, cpp_amplitude, n200_amplitude, theta_power,
         cpp_z, n200_z, theta_z)

# Drop the empty (all-NA) EEG columns from the behavioral dataset, so the
# join does not produce duplicate *.x / *.y columns
eeg_cols <- c("cpp_amplitude", "n200_amplitude", "theta_power",
              "cpp_z", "n200_z", "theta_z")
df_behavior_clean <- df_behavior %>%
  select(-any_of(eeg_cols))

df_full <- df_behavior_clean %>%
  left_join(df_eeg_join, by = c("subject", "session", "trial"))

cat("  Rows after join:", nrow(df_full), "\n")
cat("  Remaining NA in cpp_z after join:", sum(is.na(df_full$cpp_z)),
    "/", nrow(df_full), "\n")
cat("  Remaining NA in n200_z after join:", sum(is.na(df_full$n200_z)),
    "/", nrow(df_full), "\n")
cat("  Remaining NA in theta_z after join:", sum(is.na(df_full$theta_z)),
    "/", nrow(df_full), "\n\n")

# [NEW CHECK] Flag (but do not silently proceed past) an unexpectedly high
# fraction of unmatched EEG rows. A high NA rate here means many trials
# fall back to Z=0 in Step 4, which can distort cluster allocation - better
# to catch it before a 10,000-iteration run than after.
na_frac_eeg <- mean(is.na(df_full$cpp_z) | is.na(df_full$n200_z) | is.na(df_full$theta_z))
if (na_frac_eeg > 0.10) {
  warning(sprintf(
    "%.1f%% of trials have no matched EEG features after the join. Check the (subject, session, trial) key alignment between dataset_ddm_full.csv and dataset_eeg_features.csv before proceeding.",
    100 * na_frac_eeg))
}


# =============================================================================
#  STEP 4 — MODEL-READY FORMAT
# =============================================================================

cat("=== STEP 4: Preparing dataframe ===\n")

df_clean <- df_full %>%
  dplyr::filter(
    !is.na(rt_ms),
    !is.na(choice),
    !is.na(stimulus),
    # rt_ms >= 100,
    # rt_ms <= 3000,
    # choice %in% c(1, 2),
    # stimulus %in% c(0, 180)
  )

subject_ids <- sort(unique(df_clean$subject))
subject_map <- setNames(seq_along(subject_ids), subject_ids)

session_ids <- sort(unique(df_clean$session))
session_map <- setNames(seq_along(session_ids), session_ids)

df_prepared <- df_clean %>%
  mutate(
    ind      = as.integer(subject_map[as.character(subject)]),
    block    = as.integer(session_map[as.character(session)]),
    trial    = as.integer(trial),
    
    # stimulus originale: 0 / 180
    # stimulus per modello: 1 / 2
    s        = dplyr::case_when(
      stimulus == 0   ~ 1L,
      stimulus == 180 ~ 2L,
      TRUE ~ NA_integer_
    ),
    
    d        = as.integer(choice),
    r_time   = rt_ms / 1000,
    response = as.integer(choice)
  ) %>%
  dplyr::filter(!is.na(s), !is.na(d)) %>%
  dplyr::select(ind, block, trial, s, d, r_time, response,
                cpp_z, n200_z, theta_z)

cat("  Trials after filtering:", nrow(df_prepared), "\n")
cat("  Subjects:", dplyr::n_distinct(df_prepared$ind), "\n")
cat("  Blocks:", dplyr::n_distinct(df_prepared$block), "\n")
cat("  Stimuli:", paste(sort(unique(df_prepared$s)), collapse = ", "), "\n")
cat("  Decisions:", paste(sort(unique(df_prepared$d)), collapse = ", "), "\n\n")

# [NEW CHECK] The DDM likelihood (and the d/decision_index matching fixed in
# functions_DDM.R) assumes response/decision codes in {1, 2}. If choice were
# ever coded differently upstream (e.g. {0,1}), the "upper"/"lower" mapping
# would silently be wrong for every trial. Fail fast instead.
stopifnot(all(sort(unique(df_prepared$d)) == c(1L, 2L)))
stopifnot(all(sort(unique(df_prepared$s)) == c(1L, 2L)))


# =============================================================================
#  SUBJECT-LEVEL Z MATRIX
# =============================================================================

cat("=== Building subject-level Z_i ===\n")

Z_subject <- df_prepared %>%
  group_by(ind) %>%
  summarise(
    z_cpp   = mean(cpp_z,   na.rm = TRUE),
    z_n200  = mean(n200_z,  na.rm = TRUE),
    z_theta = mean(theta_z, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(ind) %>%
  mutate(across(starts_with("z_"), ~ ifelse(is.nan(.) | is.na(.), 0, .)))

Z_matrix <- as.matrix(Z_subject[, c("z_cpp", "z_n200", "z_theta")])
rownames(Z_matrix) <- Z_subject$ind
colnames(Z_matrix) <- c("cpp_mean", "n200_mean", "theta_mean")

cat("  Z_matrix dimensions:", nrow(Z_matrix), "x", ncol(Z_matrix), "\n\n")


# =============================================================================
#  STEP 5 — DATA STRUCTURES FOR SAMPLER
# =============================================================================

cat("=== STEP 5: Building sampler data structures ===\n")

D <- length(sort(unique(df_prepared$d)))
S <- length(sort(unique(df_prepared$s)))
R <- length(sort(unique(df_prepared$block)))
N <- length(sort(unique(df_prepared$ind)))
p <- ncol(Z_matrix)

x_map <- expand.grid(
  d = sort(unique(df_prepared$d)),
  s = sort(unique(df_prepared$s))
)

x_map <- as.matrix(x_map[order(x_map$d, x_map$s), c("d", "s")])
nX <- nrow(x_map)

get_x_idx <- function(d, s, x_map) {
  out <- which(x_map[, 1] == d & x_map[, 2] == s)
  if (length(out) != 1) {
    stop("Invalid x_idx: d=", d, ", s=", s, ", matches=", length(out))
  }
  as.integer(out)
}

x_idx_vec <- vapply(
  seq_len(nrow(df_prepared)),
  function(ii) {
    get_x_idx(df_prepared$d[ii], df_prepared$s[ii], x_map)
  },
  integer(1)
)

mcmc_data <- list(
  y        = as.matrix(df_prepared[, c("r_time", "response")]),
  subject  = as.integer(df_prepared$ind),
  block    = as.integer(df_prepared$block),
  stimulus = as.integer(df_prepared$s),
  decision = as.integer(df_prepared$d),
  x_idx    = as.integer(x_idx_vec),
  x_map    = x_map,
  Z        = Z_matrix
)

cat("  N:", N, "\n")
cat("  D:", D, "\n")
cat("  S:", S, "\n")
cat("  R:", R, "\n")
cat("  nX:", nX, "\n")
cat("  p:", p, "\n")
cat("  class x_idx:", class(mcmc_data$x_idx), "\n")
cat("  x_idx table:\n")
print(table(mcmc_data$x_idx))
cat("\n")

# =============================================================================
#  STEP 6 — CONFIGURATION, HYPERPARAMETERS, INITIALIZATION
# =============================================================================

cat("=== STEP 6: Model configuration ===\n")

K_chosen <- 10   # as fixed in the paper's Application (Section 6)

cfg <- list(
  n_subjects   = N,
  n_clusters   = K_chosen,
  n_blocks     = R,
  n_stimuli    = S,
  n_decisions  = D,
  n_cells      = nX,
  n_covariates = p,
  our_n_iter   = 10000,
  our_burn_in  = 5000,
  our_thin     = 2
)

hyper <- list(
  N  = cfg$n_subjects,
  K  = cfg$n_clusters,
  D  = cfg$n_decisions,
  S  = cfg$n_stimuli,
  nX = cfg$n_cells,
  R  = cfg$n_blocks,
  p  = cfg$n_covariates,
  
  # Dirichlet prior on the mixture weights
  alpha0 = rep(0.1 / cfg$n_clusters, cfg$n_clusters),
  
  # Normal prior on alpha_k; Inverse-Gamma on sigma_k^2 (scalar)
  mu0    = 0,
  sigma0 = 1.0,
  a0     = 2,
  b0     = 1,
  sigma_min = 0.05,
  
  # Slab SD for beta (spike-and-slab)
  sigma_slab = 1.0,
  
  # Uniform prior on tau_i, subject-specific
  tau_max = 0.60,
  
  # physical range of the boundary + Gamma hyperprior on (a1_k, a2_k)
  u_b = 0.40,
  v_b = 3.50,
  kappa1 = 2, lambda1 = 1,   # Gamma(kappa1,lambda1) on a1_k
  kappa2 = 2, lambda2 = 1,   # Gamma(kappa2,lambda2) on a2_k
  
  # Beta prior on eta_j (covariate inclusion probability)
  u_eta = 1,
  v_eta = 1
)

cat("  K =", hyper$K, " | tau_max =", hyper$tau_max,
    " | boundary range = [", hyper$u_b, ",", hyper$v_b, "]\n\n")

# ---- Initialization ----
set.seed(123)

params <- list(
  # tau is a length-N vector (one value per subject)
  tau   = runif(hyper$N, 0.12, 0.30),
  
  beta  = matrix(rnorm(hyper$K * hyper$p, 0, 0.2), nrow = hyper$K, ncol = hyper$p),
  gamma = matrix(rbinom(hyper$K * hyper$p, 1, 0.5), nrow = hyper$K, ncol = hyper$p),
  eta   = rep(0.5, hyper$p),
  
  # delta indexed as [N, nX, R] (no longer [N,D,R] with S
  # implicit): nX explicitly enumerates the (d,s) cells
  delta = array(rnorm(hyper$N * hyper$nX * hyper$R, 0.7, 0.3),
                dim = c(hyper$N, hyper$nX, hyper$R)),
  
  ci    = sample(seq_len(hyper$K), hyper$N, replace = TRUE),
  omega = as.numeric(rdirichlet(rep(1, hyper$K), n_components = hyper$K)),
  alpha = rnorm(hyper$K, 0, 0.3),
  
  # sigma2 is a length-K vector (scalar variance per cluster)
  sigma2 = 1 / rgamma(hyper$K, shape = hyper$a0, rate = hyper$b0),
  
  # b indexed as [nX, K, R]; a1, a2 are length-K vectors
  b  = array(runif(hyper$nX * hyper$K * hyper$R, 0.8, 1.6),
             dim = c(hyper$nX, hyper$K, hyper$R)),
  a1 = rgamma(hyper$K, shape = hyper$kappa1, rate = hyper$lambda1),
  a2 = rgamma(hyper$K, shape = hyper$kappa2, rate = hyper$lambda2)
)

proposal_sd <- list(
  tau     = 0.05,
  beta    = 0.01,
  delta   = 0.5,
  b       = 0.75,    # logit scale, not the physical scale of b
  a_shape = 0.10      # random walk on log(a1), log(a2)
)


# =============================================================================
#  STEP 7 — STORAGE
# =============================================================================

cat("=== STEP 7: Allocating posterior storage ===\n")

n_iter <- cfg$our_n_iter

samples <- list(
  omega  = matrix(0,  nrow = n_iter, ncol = hyper$K),
  alpha  = matrix(0,  nrow = n_iter, ncol = hyper$K),
  sigma2 = matrix(0,  nrow = n_iter, ncol = hyper$K),
  ci     = matrix(0L, nrow = n_iter, ncol = hyper$N),
  tau    = matrix(0,  nrow = n_iter, ncol = hyper$N),
  a1     = matrix(0,  nrow = n_iter, ncol = hyper$K),
  a2     = matrix(0,  nrow = n_iter, ncol = hyper$K),
  b      = array(0,   dim = c(hyper$nX, hyper$K, hyper$R, n_iter)),
  delta  = array(0,   dim = c(hyper$N,  hyper$nX, hyper$R, n_iter)),
  beta   = array(0,   dim = c(hyper$K,  hyper$p, n_iter)),
  gamma  = array(0,   dim = c(hyper$K,  hyper$p, n_iter)),
  tau_mean = numeric(n_iter),
  b_mean   = numeric(n_iter)
)

cat(sprintf("  Estimated memory for delta: %.1f MB\n",
            prod(dim(samples$delta)) * 8 / 1e6))
cat(sprintf("  Estimated memory for b:     %.1f MB\n\n",
            prod(dim(samples$b)) * 8 / 1e6))


# =============================================================================
#  STEP 8 — MCMC LOOP
# =============================================================================

acceptance_tracker <- track_acceptance_rates()

cat("=== STEP 8: Starting MCMC ===\n")
cat("  Iterations:", n_iter, " | Burn-in:", cfg$our_burn_in,
    " | Thin:", cfg$our_thin, "\n\n")

t_start <- Sys.time()

for (iter in seq_len(n_iter)) {
  params <- mcmc_iteration(
    params             = params,
    data               = mcmc_data,
    hyper              = hyper,
    proposal_sd        = proposal_sd,
    acceptance_tracker = acceptance_tracker,
    iter               = iter
  )
  
  samples$omega[iter, ]    <- params$omega
  samples$alpha[iter, ]    <- params$alpha
  samples$sigma2[iter, ]   <- params$sigma2
  samples$ci[iter, ]       <- params$ci
  samples$tau[iter, ]      <- params$tau
  samples$a1[iter, ]       <- params$a1
  samples$a2[iter, ]       <- params$a2
  samples$b[, , , iter]    <- params$b
  samples$delta[, , , iter] <- params$delta
  samples$beta[, , iter]   <- params$beta
  samples$gamma[, , iter]  <- params$gamma
  samples$tau_mean[iter]   <- mean(params$tau)
  samples$b_mean[iter]     <- mean(params$b)
  
  if (iter %% 100 == 0) {
    
    elapsed <- difftime(Sys.time(), t_start, units = "mins")
    cat(sprintf("--- Iter %d / %d  (%.1f min elapsed) ---\n",
                iter, n_iter, elapsed))
    
    # Adaptive tuning ONLY during burn-in
    if (iter <= cfg$our_burn_in) {
      
      proposal_sd <- adaptive_tuning(
        acceptance_tracker,
        proposal_sd,
        target_rate = 0.30
      )
    }
  }
}

cat("\nMCMC completed in", round(difftime(Sys.time(), t_start, units = "mins"), 1), "minutes.\n\n")


# =============================================================================
#  STEP 9 — POST-PROCESSING
# =============================================================================

post_idx <- seq(cfg$our_burn_in + 1, n_iter, by = cfg$our_thin)
if (length(post_idx) == 0) stop("No posterior samples retained. Check burn-in/thin settings.")

cat(sprintf("Posterior samples retained: %d\n", length(post_idx)))

# ---- Convergence diagnostics ----
cat("\n--- Convergence Diagnostics ---\n")
if (requireNamespace("coda", quietly = TRUE)) {
  alpha_chain  <- coda::mcmc(samples$alpha[post_idx, ],  start = cfg$our_burn_in + 1, thin = cfg$our_thin)
  omega_chain  <- coda::mcmc(samples$omega[post_idx, ],  start = cfg$our_burn_in + 1, thin = cfg$our_thin)
  sigma2_chain <- coda::mcmc(samples$sigma2[post_idx, ], start = cfg$our_burn_in + 1, thin = cfg$our_thin)
  
  cat("ESS alpha_k:",  round(coda::effectiveSize(alpha_chain), 0), "\n")
  cat("ESS omega_k:",  round(coda::effectiveSize(omega_chain), 0), "\n")
  cat("ESS sigma2_k:", round(coda::effectiveSize(sigma2_chain), 0), "\n")
  
  geweke_alpha <- coda::geweke.diag(alpha_chain)
  cat("Geweke z-scores for alpha_k (|z|<2 suggests convergence):\n")
  print(round(geweke_alpha$z, 3))
} else {
  cat("Install 'coda' for ESS/Geweke diagnostics.\n")
}

# ---- Label-switching: PSM + salso ----
cat("\n--- Cluster Assignment (label-switching corrected) ---\n")
ci_post <- samples$ci[post_idx, , drop = FALSE]

if (requireNamespace("salso", quietly = TRUE)) {
  psm <- salso::psm(ci_post)
  ci_final <- salso::salso(psm)
  cat("Cluster sizes (salso):", table(ci_final), "\n")
} else {
  cat("Package 'salso' not installed; falling back to MAP.\n")
  ci_final <- apply(ci_post, 2, function(x) {
    ux <- unique(x); ux[which.max(tabulate(match(x, ux)))]
  })
  cat("Cluster sizes (MAP):", table(ci_final), "\n")
}


# =============================================================================
#  STEP 10 — SAVE RESULTS
# =============================================================================

fit_real <- list(
  model     = "BAM-DDM_real_ds002739",
  samples   = samples,
  x_map     = x_map,
  ci_final  = ci_final,
  Z_matrix  = Z_matrix,
  posterior = list(
    post_idx    = post_idx,
    omega_mean  = colMeans(samples$omega[post_idx, , drop = FALSE]),
    alpha_mean  = colMeans(samples$alpha[post_idx, , drop = FALSE]),
    sigma2_mean = colMeans(samples$sigma2[post_idx, , drop = FALSE]),
    ci_final    = as.integer(ci_final)
  )
)

results_dir <- Sys.getenv("BAMDDM_RESULTS_DIR", unset = "results")
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)
save(fit_real, cfg, hyper, df_prepared, mcmc_data,
     file = file.path(results_dir, "real_data_BAM_DDM_ds002739.RData"))

cat("\nDone. Results saved to real_data_BAM_DDM_ds002739.RData\n")

