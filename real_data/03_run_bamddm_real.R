# =============================================================================
#  03_run_bamddm_real.R  —  BAM-DDM on the ds002739 data (Section 5)
#
#  Drift prior N(alpha_k + beta_k'Z_i, sigma_k^2) (eq. 5), race-of-Wald-
#  accumulators likelihood (eq. 1-2), sampler in R/functions_DDM.R.
#  One chain per run; the paper reports the chain with seed 332.
#
#  Usage, from the repository root:
#    Rscript real_data/03_run_bamddm_real.R 332
#  Output: <DATA_DIR>/real_data_BAM_DDM_<seed>.RData
#
#  FULL PIPELINE:
#   1. Load dataset_ddm_full.csv     (01_build_behavioral_dataset.R)
#   2. Load dataset_eeg_features.csv (02_extract_eeg_features.R)
#   3. JOIN: replace the NA EEG columns from file 1 with the real values
#      from file 2, matched on (subject, session, trial)
#   4. Build subject-level Z_i: per-subject mean of cpp_z, n200_z, theta_z
#      (consistent with the model in the paper: Z_i enters only the drift
#      prior, never the DDM likelihood directly)
#   5. Prepare all data structures required by mcmc_iteration() (functions_DDM.R)
#   6. Run the sampler, save results for 04_plot_real.R and 05_run_competitors_real.R
#
#  [FIX — stimulus/response coding] The previous s/d mapping
#  (stimulus==0 -> s=1, stimulus==180 -> s=2, d = choice as-is) made
#  "d == s" coincide with the WRONG response on every single trial
#  (verified against the dataset's own `correct`/`accuracy` columns:
#  100% agreement that d != s <=> correct == 1 under the old mapping).
#  Since the model's x=(d,s) cell structure implicitly treats d==s-type
#  symmetry as meaningful (the whole "correct vs incorrect accumulator"
#  narrative in the paper), this silently scrambled which accumulator was
#  which across the entire fit. Fixed by swapping the stimulus->s mapping
#  so that d==s now coincides with a correct response, and verified
#  automatically below via stopifnot() against the dataset's own `correct`
#  column, so a future re-coding of stimulus/choice can't silently repeat
#  this without the script stopping.
# =============================================================================

library(dplyr)
library(tidyr)

args     <- commandArgs(trailingOnly = TRUE)
SEED     <- if (length(args) >= 1) as.integer(args[1]) else 332L
root_dir <- Sys.getenv("BAMDDM_DATA", "data")   # folder with the two .csv files
source(file.path("R", "functions_DDM.R"))

# =============================================================================
#  STEP 1-3 — LOAD AND MERGE THE TWO DATASETS
# =============================================================================

df_behavior <- read.csv(file.path(root_dir, "dataset_ddm_full.csv"))

eeg_path <- file.path(root_dir, "dataset_eeg_features.csv")
if (!file.exists(eeg_path)) {
  stop("File '", eeg_path, "' not found. Run real_data/02_extract_eeg_features.R first.")
}
df_eeg <- read.csv(eeg_path)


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


df_clean <- df_full %>%
  dplyr::filter(
    !is.na(rt_ms),
    !is.na(choice),
    !is.na(stimulus),
    # Same exclusion as for the EEG features: with the race likelihood a
    # response faster than tau has zero density, so anticipatory responses
    # must be removed (or modelled with a contaminant component).
    rt_ms >= 100,
    rt_ms <= 3000,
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
    
    # [FIXED] stimulus originale: 0 / 180 -> s per modello: 1 / 2.
    # The dataset's own `correct`/`accuracy` columns show that, given
    # `choice` coded 1/2 as-is, the CORRECT response to stimulus==0 is
    # choice==2, and the correct response to stimulus==180 is choice==1
    # (verified: 100% agreement, zero exceptions over 7377 trials). To
    # make d==s coincide with a correct response (the "own accumulator"
    # interpretation used throughout the paper's x=(d,s) cell structure),
    # stimulus 0 must map to s=2 and stimulus 180 must map to s=1 -- the
    # OPPOSITE of the previous mapping.
    s        = dplyr::case_when(
      stimulus == 0   ~ 2L,
      stimulus == 180 ~ 1L,
      TRUE ~ NA_integer_
    ),
    
    d        = as.integer(choice),
    r_time   = rt_ms / 1000,
    response = as.integer(choice)
  ) %>%
  dplyr::filter(!is.na(s), !is.na(d)) %>%
  dplyr::select(ind, block, trial, s, d, r_time, response,
                cpp_z, n200_z, theta_z, correct)   # keep `correct` for the check below


# [NEW CHECK] The DDM likelihood (and the d/decision_index matching fixed in
# functions_DDM.R) assumes response/decision codes in {1, 2}. If choice were
# ever coded differently upstream (e.g. {0,1}), the "upper"/"lower" mapping
# would silently be wrong for every trial. Fail fast instead.
stopifnot(all(sort(unique(df_prepared$d)) == c(1L, 2L)))
stopifnot(all(sort(unique(df_prepared$s)) == c(1L, 2L)))

# [NEW CHECK] Verify, against the dataset's own `correct` column, that
# d == s now coincides with a correct response. This is the check that
# would have caught the previous inversion immediately: if it ever fails
# again (e.g. after a future change to the stimulus/choice recoding above),
# the script stops here instead of silently fitting on scrambled cells.
agreement <- mean((df_prepared$d == df_prepared$s) == (df_prepared$correct == 1))
stopifnot(agreement == 1)
cat(sprintf("Data: %d trials, %d subjects, %d blocks | accuracy %.3f | d==s vs `correct`: %.0f%%\n",
            nrow(df_prepared), dplyr::n_distinct(df_prepared$ind), dplyr::n_distinct(df_prepared$block),
            mean(df_prepared$d == df_prepared$s), 100 * agreement))

df_prepared <- df_prepared %>% dplyr::select(-correct)  # drop, not needed downstream


# =============================================================================
#  SUBJECT-LEVEL Z MATRIX
# =============================================================================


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



# =============================================================================
#  STEP 5 — DATA STRUCTURES FOR SAMPLER
# =============================================================================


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


# =============================================================================
#  STEP 6 — CONFIGURATION, HYPERPARAMETERS, INITIALIZATION
# =============================================================================


K_chosen <- 10   # as fixed in the paper's application (Section 5)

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
  mu0    = 2,      # drift scale of the race model (drifts ~ 1-5)
  sigma0 = 2.0,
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


# ---- Index cache for the likelihood (built once) ----
mcmc_data <- prepare_race_data(mcmc_data, hyper)

# ---- Initialization ----
set.seed(SEED)
min_rt <- mcmc_data$cache$min_rt

params <- list(
  # tau is a length-N vector (one value per subject); must be below each
  # subject's fastest response, otherwise the likelihood is zero
  tau   = pmin(runif(hyper$N, 0.12, 0.30), 0.5 * min_rt, 0.9 * hyper$tau_max),
  
  eta   = rep(0.5, hyper$p),
  
  # delta indexed as [N, nX, R] (no longer [N,D,R] with S
  # implicit): nX explicitly enumerates the (d,s) cells
  delta = array(rnorm(hyper$N * hyper$nX * hyper$R, 0.7, 0.3),
                dim = c(hyper$N, hyper$nX, hyper$R)),
  
  ci    = sample(seq_len(hyper$K), hyper$N, replace = TRUE),
  omega = as.numeric(rdirichlet(rep(1, hyper$K), n_components = hyper$K)),
  
  # sigma2 is a length-K vector (scalar variance per cluster)
  sigma2 = 1 / rgamma(hyper$K, shape = hyper$a0, rate = hyper$b0),
  
  # b indexed as [nX, K, R]; a1, a2 are length-K vectors
  b  = array(runif(hyper$nX * hyper$K * hyper$R, 0.8, 1.6),
             dim = c(hyper$nX, hyper$K, hyper$R)),
  a1 = rgamma(hyper$K, shape = hyper$kappa1, rate = hyper$lambda1),
  a2 = rgamma(hyper$K, shape = hyper$kappa2, rate = hyper$lambda2)
)

params$alpha <- rnorm(hyper$K, 0, 0.3)
params$beta  <- matrix(0, hyper$K, hyper$p)
params$gamma <- matrix(0L, hyper$K, hyper$p)

proposal_sd <- list(
  tau     = 0.05,
  delta   = 0.5,
  b       = 0.75,    # logit scale, not the physical scale of b
  a_shape = 0.10      # random walk on log(a1), log(a2)
)


# =============================================================================
#  STEP 7 — STORAGE
# =============================================================================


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
  beta   = array(0,   dim = c(hyper$K, hyper$p, n_iter)),
  gamma  = array(0,   dim = c(hyper$K, hyper$p, n_iter)),
  loglik_subj = matrix(NA_real_, nrow = n_iter, ncol = hyper$N),   # for WAIC / LOO
  tau_mean = numeric(n_iter),
  b_mean   = numeric(n_iter)
)



# =============================================================================
#  STEP 8 — MCMC LOOP
# =============================================================================

acceptance_tracker <- track_acceptance_rates()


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
  if (iter > cfg$our_burn_in && (iter - cfg$our_burn_in - 1) %% cfg$our_thin == 0)   # same draws as post_idx
    samples$loglik_subj[iter, ] <- subject_loglik_all(params, mcmc_data, hyper)
  samples$tau_mean[iter]   <- mean(params$tau)
  samples$b_mean[iter]     <- mean(params$b)
  
  if (iter %% 100 == 0) {
    rates <- unlist(acceptance_tracker$get_rates())
    sizes <- sort(tabulate(params$ci, nbins = hyper$K), decreasing = TRUE)
    cat(sprintf("iter %5d/%d | %5.1f min | %s | K occ %d [%s] | acc %s\n",
                iter, n_iter, as.numeric(difftime(Sys.time(), t_start, units = "mins")),
                if (iter <= cfg$our_burn_in) "burn-in" else "sampling",
                sum(sizes > 0), paste(sizes[sizes > 0], collapse = "-"),
                paste(sprintf("%s %.0f%%", names(rates), 100 * rates), collapse = ", ")))
    # adaptive tuning only during burn-in (rates above: last 100 iterations;
    # after burn-in: cumulative since the end of burn-in)
    if (iter <= cfg$our_burn_in)
      proposal_sd <- adaptive_tuning(acceptance_tracker, proposal_sd, target_rate = 0.30)
  }
}

runtime_min <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
cat(sprintf("\nMCMC done in %.1f min. Post-burn-in rates below.\n", runtime_min))
acceptance_tracker$print_rates()



# =============================================================================
#  STEP 9 — POST-PROCESSING
# =============================================================================

post_idx <- seq(cfg$our_burn_in + 1, n_iter, by = cfg$our_thin)
if (length(post_idx) == 0) stop("No posterior samples retained. Check burn-in/thin settings.")


# ---- Label-switching: PSM + salso ----
ci_post <- samples$ci[post_idx, , drop = FALSE]

if (requireNamespace("salso", quietly = TRUE)) {
  set.seed(2026)   # salso is randomised
  ci_final <- as.integer(salso::salso(ci_post, loss = "binder", maxNClusters = hyper$K))
} else {
  ci_final <- apply(ci_post, 2, function(x) {
    ux <- unique(x); ux[which.max(tabulate(match(x, ux)))]
  })
}


# =============================================================================
#  STEP 10 — SAVE RESULTS
# =============================================================================

fit_real <- list(
  model     = "BAM-DDM_real_ds002739",
  seed      = SEED,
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

save(fit_real, cfg, hyper, df_prepared, mcmc_data,
     file = file.path(root_dir, sprintf("real_data_BAM_DDM_%d.RData", SEED)))

cat(sprintf("salso partition: %d clusters, sizes [%s]\nSaved: real_data_BAM_DDM_%d.RData\n",
            length(unique(ci_final)), paste(sort(table(ci_final), decreasing = TRUE), collapse = "-"),
            SEED))

