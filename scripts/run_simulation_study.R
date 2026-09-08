# =============================================================================
#  run_simulation_study.R  —  Main driver for the BAM-DDM simulation study
# =============================================================================
#
#  Loops over the 5 scenarios defined in simulate_data.R, simulating
#  `n_replicates` independent datasets per scenario and, for each one,
#  fitting:
#    - BAM-DDM itself                         (fit_bamddm.R)
#    - the two-stage competitor                (competitors.R)
#    - the single hierarchical (HDDM-style) competitor, K=1  (competitors.R)
#
#  Each replicate's full result (truth + all three fits) is saved as its own
#  .rds file, so a long run can be interrupted and resumed (already-existing
#  files are skipped) and so analyze_results.R can be re-run any number of
#  times without re-fitting anything.
#
#  -----------------------------------------------------------------------
#  PATCH NOTE (this version)
#  -----------------------------------------------------------------------
#  Scenario set changed (see simulate_data.R for the full rationale):
#  "unstructured" was replaced by "continuous_trait", and a new
#  "skewed_clusters" scenario was added; "single_hier" was kept but its
#  true parameters were strengthened. Because "single_hier" now needs more
#  subjects/trials to pin down its (now stronger, but still single-group)
#  covariate signal precisely, this file adds a `scenario_overrides`
#  mechanism: a named list, keyed by scenario name, of N/R/L/p overrides
#  applied on top of the shared defaults for that scenario only. The
#  default override bumps single_hier to N=40, L=60 (vs. the shared
#  N=24, L=40) -- roughly 2.5x the observations of the other scenarios,
#  so budget accordingly (see runtime note below). own_separated, own_weak,
#  skewed_clusters, and continuous_trait all still run at the shared
#  N=24, L=40 default and are unaffected by this mechanism unless you add
#  entries for them too.
#
#  -----------------------------------------------------------------------
#  A NOTE ON RUNTIME, READ BEFORE CHANGING THE DEFAULTS BELOW
#  -----------------------------------------------------------------------
#  Profiling the patched sampler (Rprof, see chat) shows essentially all
#  per-iteration cost is inside ddm_likelihood()'s calls into rtdists
#  (prepare_diffusion_parameter + ddiffusion + d_fastdm: ~80% of total time)
#  -- this is the cost of evaluating the Wiener first-passage-time density
#  itself, not an indexing inefficiency in functions_DDM.R, so there is no
#  low-risk way to make individual calls cheaper without changing the
#  likelihood evaluator. What *does* change is how many times that density
#  gets evaluated per MCMC iteration, which scales like
#       (a few) x N x R x L   +   N x K x R x L
#  (the second term -- one full likelihood evaluation per subject per
#  candidate cluster, every iteration -- comes from the cluster-assignment
#  Gibbs step and is the only term that grows with K, the upper bound on
#  the number of components).
#
#  A short benchmark at N=10, R=2, L=15, K=4 measured ~170ms/iteration. Per
#  the formula above, going to the real application's full scale
#  (N=24, R=3, L=40, K=10) increases that to roughly 2-3 seconds/iteration,
#  i.e. several hours for a single chain at a few thousand iterations -- and
#  this study needs 5 scenarios x n_replicates chains for BAM-DDM *and* for
#  the single-hier competitor (the two-stage competitor is comparatively
#  cheap: per-subject optim, no MCMC). The single_hier scenario's default
#  N=40, L=60 override (see PATCH NOTE above) scales the N x R x L terms by
#  roughly 2.5x relative to the other four scenarios at their shared
#  N=24, L=40 -- i.e. that scenario alone will cost roughly 2.5x what an
#  own_separated/own_weak/skewed_clusters/continuous_trait replicate costs,
#  for BOTH the BAM-DDM (K_fit=6) and single-hier (K=1) fits it requires.
#  Reduce the override or n_replicates for single_hier specifically if that
#  is more compute than you want to spend on it.
#
#  Practical implications, reflected in the defaults below:
#    - K_fit defaults to 6, not the real application's 10. It is still
#      comfortably above every scenario's true K0 (<=3 for the K0<=3
#      scenarios; single_hier's K0=1; continuous_trait has no true K) and
#      cuts the K-dependent term by ~40% relative to K=10; raise it back
#      to 10 if you have the compute budget.
#    - n_iter/burnin default to a moderate 3000/1500 rather than something
#      larger; this is a choice about study cost, not a claim that the
#      chain has converged at every scale -- check acceptance_rates and
#      trace behavior on a few replicates before trusting a full run.
#    - n_cores lets you parallelize across the (scenario, replicate) jobs
#      with parallel::mclapply (fork-based; Unix/macOS only). On Windows,
#      or with the parallel package unavailable, this silently falls back
#      to sequential lapply.
#    - Each replicate is wrapped in tryCatch so one pathological dataset
#      cannot take down the whole run; failures are reported by message()
#      and simply leave that .rds file missing (re-running the study later
#      will retry only the missing ones).
#
#  THIS SCRIPT DOES NOT, BY ITSELF, RUN THE FULL 5 x 50 design -- that is
#  expected to take from several hours to well over a day depending on your
#  hardware and the K_fit/n_iter/scenario_overrides you choose, and is
#  meant to be launched by you (ideally via Rscript on a multi-core
#  machine, possibly split across scenarios). What was actually executed
#  and verified end-to-end in this session is a small-scale run (see
#  chat), to confirm the whole pipeline -- simulation, both competitors,
#  BAM-DDM fitting, saving, and analyze_results.R -- runs without errors
#  and produces sensible numbers. The new scenarios (skewed_clusters,
#  continuous_trait) and the modified single_hier have NOT themselves been
#  run end-to-end yet -- do a 1-2 replicate smoke test of each before
#  committing to a full run, the same way the original four were checked.
# =============================================================================

# setwd("G:/Il mio Drive/DDM")


script_dir <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
if (is.null(script_dir) || script_dir == "") script_dir <- "."
source(file.path(script_dir, "functions_DDM.R"))
source(file.path(script_dir, "simulate_data.R"))
source(file.path(script_dir, "fit_bamddm.R"))
source(file.path(script_dir, "competitors.R"))

ALL_SCENARIOS <- c("own_separated", "own_weak", "skewed_clusters",
                   "continuous_trait", "single_hier")

# Per-scenario overrides of N/R/L/p, applied on top of the shared defaults
# passed to run_simulation_study()/run_one_replicate(). Only single_hier is
# overridden by default -- see PATCH NOTE above for why.
DEFAULT_SCENARIO_OVERRIDES <- list(
  single_hier = list(N = 40, L = 60)
)

#' Run (or load, if already done) one (scenario, replicate) job.
run_one_replicate <- function(scenario, replicate, results_dir,
                              N = 24, R = 3, L = 40, p = 3, K_fit = 6,
                              n_iter = 5000, burnin = 1500, thin = 2,
                              adapt_every = 50, k_max_competitor = 6,
                              scenario_overrides = DEFAULT_SCENARIO_OVERRIDES,
                              verbose = FALSE) {
  out_file <- file.path(results_dir, sprintf("%s_rep%03d.rds", scenario, replicate))
  if (file.exists(out_file)) return(invisible(out_file))
  dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

  # Apply per-scenario N/R/L/p overrides, if any, on top of the shared
  # defaults above (see DEFAULT_SCENARIO_OVERRIDES / PATCH NOTE).
  ov <- scenario_overrides[[scenario]]
  if (!is.null(ov)) {
    if (!is.null(ov$N)) N <- ov$N
    if (!is.null(ov$R)) R <- ov$R
    if (!is.null(ov$L)) L <- ov$L
    if (!is.null(ov$p)) p <- ov$p
  }

  scenario_offset <- match(scenario, ALL_SCENARIOS) * 100000L
  seed <- scenario_offset + replicate

  sim <- simulate_scenario(scenario = scenario, N = N, R = R, L = L, p = p, seed = seed)

  hyper <- build_hyper(N = sim$dims$N, R = sim$dims$R, p = sim$dims$p, K = K_fit,
                       D = sim$dims$D, S = sim$dims$S)

  bamddm_fit <- run_bamddm_chain(sim$data, hyper, n_iter = n_iter, burnin = burnin,
                                 thin = thin, adapt_every = adapt_every,
                                 seed = seed + 1, verbose = verbose)

  two_stage_fit <- fit_two_stage(sim$data, sim$dims, k_max = k_max_competitor, seed = seed + 2)

  hier_fit <- fit_single_hier(sim$data, sim$dims, p = sim$dims$p, n_iter = n_iter, burnin = burnin,
                              thin = thin, adapt_every = adapt_every, seed = seed + 3,
                              verbose = verbose)

  res <- list(scenario = scenario, replicate = replicate, dims = sim$dims, truth = sim$truth,
              bamddm = bamddm_fit, two_stage = two_stage_fit, single_hier = hier_fit)
  saveRDS(res, out_file)
  invisible(out_file)
}

#' Run the full study: all scenarios x n_replicates, optionally in parallel.
run_simulation_study <- function(scenarios = ALL_SCENARIOS, n_replicates = 50,
                                 results_dir = "sim_results", n_cores = 7,
                                 scenario_overrides = DEFAULT_SCENARIO_OVERRIDES, ...) {
  dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
  jobs <- expand.grid(scenario = scenarios, replicate = seq_len(n_replicates),
                      stringsAsFactors = FALSE)

  run_job <- function(j) {
    tryCatch(
      run_one_replicate(jobs$scenario[j], jobs$replicate[j], results_dir,
                        scenario_overrides = scenario_overrides, ...),
      error = function(e) {
        message(sprintf("FAILED: %s rep %d -- %s", jobs$scenario[j], jobs$replicate[j],
                        conditionMessage(e)))
        NA_character_
      }
    )
  }

  if (n_cores > 1 && requireNamespace("parallel", quietly = TRUE)) {
    # PSOCK cluster: works on Windows (unlike mclapply, which is fork-only
    # and Unix/macOS-only). Each worker starts a fresh R session with an
    # empty global environment, so it must re-source the pipeline itself;
    # `script_dir` is exported so every worker can find the same files.
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, "script_dir")
    parallel::clusterEvalQ(cl, source(file.path(script_dir, "run_simulation_study.R")))
    out <- parallel::parLapply(cl, seq_len(nrow(jobs)), run_job)
  } else {
    if (n_cores > 1) message("Parallel backend unavailable here; running sequentially.")
    out <- lapply(seq_len(nrow(jobs)), run_job)
  }
  invisible(results_dir)
}

# -----------------------------------------------------------------------
#  Example usage (not executed automatically):
#
# source("run_simulation_study.R")
# run_simulation_study(n_replicates = 50, results_dir = "sim_results",
#                       n_cores = parallel::detectCores() - 2)
#
#  To override the default scenario_overrides (e.g. to also give
#  continuous_trait more subjects, or to shrink single_hier's N=40/L=60
#  back down if it's too expensive):
#
# run_simulation_study(n_replicates = 50, results_dir = "sim_results",
#                       n_cores = parallel::detectCores() - 2,
#                       scenario_overrides = list(single_hier = list(N = 30, L = 50)))
#
#  Re-running the same call later will only (re)try replicates whose .rds
#  file is missing -- so a crashed/interrupted run is safe to resume as-is.
#  NOTE: if you change scenario_overrides between runs, old .rds files from
#  a different N/R/L for that scenario will NOT be regenerated automatically
#  (the file-exists check only looks at scenario+replicate, not at which
#  N/R/L produced it) -- delete the relevant .rds files by hand if you
#  change a scenario's overrides after having already run it once.
# -----------------------------------------------------------------------
