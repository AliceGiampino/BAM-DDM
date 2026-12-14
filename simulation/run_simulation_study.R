# =============================================================================
#  run_simulation_study.R  —  BAM-DDM simulation study
#
#  For each (scenario, replicate): simulate a dataset (simulate_data.R), then
#  fit BAM-DDM (K = 10), the two-stage competitor (TS) and the
#  single-group hierarchical model (SH, K = 1). Each replicate is saved as
#  its own .rds file; existing files are skipped, so an interrupted run can
#  simply be relaunched.
#
#  Run from the repository root (code_dir = repository root): the model code
#  is in R/, the generator in simulation/simulate_data.R.
#
#  The paper's results are in sim_results_v2/ (not in the repository; a
#  lightweight copy is in results/simulation/, see its README).
#
#  generator = "realistic" (default) or "model": see simulate_data.R.
#
#  Progress: every finished replicate appends a line to
#  <results_dir>/progress.log (PSOCK workers cannot print to the console).
#
#  ---------------------------------------------------------------------------
#  HOW TO RUN (one R session, from the repository root)
#
#     source("simulation/run_simulation_study.R")
#     run_simulation_study(n_replicates = 30, results_dir = "sim_results_v2",
#                          n_cores = 8)
#
#  The paper's run was split over two machines (Hierarchical on one, the
#  other four scenarios on the other); seeds depend only on (scenario,
#  replicate), so the split does not change the results. Then run
#  simulation/analyze_results.R on results_dir.
#
#  Smoke test (a few minutes):
#     run_simulation_study(scenarios = "own_separated", n_replicates = 1,
#                          results_dir = "sim_smoke", n_cores = 1,
#                          n_iter = 300, burnin = 150)
# =============================================================================

ALL_SCENARIOS <- c("own_separated", "own_weak", "skewed_clusters",
                   "continuous_trait", "single_hier")

DEFAULT_SCENARIO_OVERRIDES <- list(single_hier = list(N = 40, L = 60))

load_pipeline <- function(code_dir) {
  source(file.path(code_dir, "R", "functions_DDM.R"))
  source(file.path(code_dir, "simulation", "simulate_data.R"))
  source(file.path(code_dir, "R", "fit_bamddm.R"))
  source(file.path(code_dir, "R", "competitors.R"))
  invisible(TRUE)
}

#' Run (or skip, if already done) one (scenario, replicate) job.
run_one_replicate <- function(scenario, replicate, results_dir,
                              N = 24, R = 3, L = 40, p = 3, K_fit = 10,
                              n_iter = 5000, burnin = 1500, thin = 2, adapt_every = 50,
                              k_max_competitor = 10, generator = "realistic",
                              scenario_overrides = DEFAULT_SCENARIO_OVERRIDES) {
  out_file <- file.path(results_dir, sprintf("%s_rep%03d.rds", scenario, replicate))
  if (file.exists(out_file)) return(invisible(out_file))

  ov <- scenario_overrides[[scenario]]
  if (!is.null(ov$N)) N <- ov$N
  if (!is.null(ov$R)) R <- ov$R
  if (!is.null(ov$L)) L <- ov$L
  if (!is.null(ov$p)) p <- ov$p

  seed <- match(scenario, ALL_SCENARIOS) * 100000L + replicate
  t0 <- Sys.time()

  sim   <- simulate_scenario(scenario = scenario, N = N, R = R, L = L, p = p,
                             generator = generator, seed = seed)
  hyper <- build_hyper(N = N, R = R, p = p, K = K_fit, D = sim$dims$D, S = sim$dims$S)
  sim$data <- prepare_race_data(sim$data, hyper)

  bamddm_fit <- run_bamddm_chain(sim$data, hyper, n_iter = n_iter, burnin = burnin, thin = thin,
                                 adapt_every = adapt_every, seed = seed + 1)
  two_stage_fit <- fit_two_stage(sim$data, sim$dims, hyper, k_max = k_max_competitor, seed = seed + 2)
  hier_fit <- fit_single_hier(sim$data, sim$dims, p = p, n_iter = n_iter, burnin = burnin,
                              thin = thin, adapt_every = adapt_every, seed = seed + 3)

  sim$data$cache <- NULL   # rebuilt on demand, no need to store it
  res <- list(scenario = scenario, replicate = replicate, dims = sim$dims, truth = sim$truth,
              data = sim$data, bamddm = bamddm_fit, two_stage = two_stage_fit,
              single_hier = hier_fit,
              meta = list(code_version = "v1-race", generator = generator, K_fit = K_fit, n_iter = n_iter,
                          burnin = burnin, thin = thin, seed = seed, date = Sys.time()))
  saveRDS(res, out_file)

  cat(sprintf("%s  %-16s rep %03d done in %5.1f min | K_occ (mode) %d | acc %.2f\n",
              format(Sys.time(), "%Y-%m-%d %H:%M"), scenario, replicate,
              as.numeric(difftime(Sys.time(), t0, units = "mins")),
              as.integer(names(which.max(table(bamddm_fit$n_occupied_samples)))),
              sim$truth$accuracy),
      file = file.path(results_dir, "progress.log"), append = TRUE)
  invisible(out_file)
}

#' Run all (scenario, replicate) jobs, in parallel over replicates.
run_simulation_study <- function(scenarios = ALL_SCENARIOS, n_replicates = 30,
                                 results_dir = "sim_results_v2", code_dir = ".",
                                 n_cores = 1, ...) {
  dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
  results_dir <- normalizePath(results_dir)
  code_dir    <- normalizePath(code_dir)
  jobs <- expand.grid(replicate = seq_len(n_replicates), scenario = scenarios,
                      stringsAsFactors = FALSE)
  extra <- list(...)

  run_job <- function(j) {
    Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
    tryCatch(
      do.call(run_one_replicate, c(list(scenario = jobs$scenario[j], replicate = jobs$replicate[j],
                                        results_dir = results_dir), extra)),
      error = function(e) {
        cat(sprintf("%s  FAILED %s rep %03d: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"),
                    jobs$scenario[j], jobs$replicate[j], conditionMessage(e)),
            file = file.path(results_dir, "progress.log"), append = TRUE)
        NA_character_
      })
  }

  cat(sprintf("%d jobs on %d core(s); progress in %s\n", nrow(jobs), n_cores,
              file.path(results_dir, "progress.log")))
  if (n_cores > 1) {
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("code_dir", "jobs", "results_dir", "extra"), envir = environment())
    parallel::clusterEvalQ(cl, {
      Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
      source(file.path(code_dir, "simulation", "run_simulation_study.R"))
      load_pipeline(code_dir)
    })
    parallel::parLapplyLB(cl, seq_len(nrow(jobs)), run_job)
  } else {
    load_pipeline(code_dir)
    lapply(seq_len(nrow(jobs)), run_job)
  }
  invisible(results_dir)
}
