# =============================================================================
#  04_compare_chains.R  —  compare multi-start BAM-DDM runs on the real data
#
#  Loads real_data_BAM_DDM_<seed>.RData (03_run_bamddm_real.R) for every seed and
#  reports, for each chain: salso partition (sizes), number of cluster
#  changes after burn-in, WAIC (lower = better predictive fit), and the
#  agreement (ARI) between the partitions of all pairs of chains.
#  The chain with the lowest WAIC is the mode to report; the spread of WAIC
#  and ARI across chains shows how much the conclusions depend on the start.
# =============================================================================

library(salso)

root_dir <- Sys.getenv("BAMDDM_DATA", "data")

seeds <- c(11, 335, 605, 234, 111, 252, 825, 972)
files <- file.path(root_dir, paste0("real_data_BAM_DDM_", seeds, ".RData"))
files <- files[file.exists(files)]
stopifnot(length(files) > 0)

ari <- function(a, b) {
  tab <- table(a, b); n <- length(a)
  s  <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  e  <- sa * sb / choose(n, 2); den <- 0.5 * (sa + sb) - e
  if (den == 0) 1 else (s - e) / den
}

chains <- lapply(files, function(f) {
  env <- new.env()
  load(f, envir = env)

  fr   <- env$fit_real
  smp  <- fr$samples
  post <- fr$posterior$post_idx

  ci_post <- smp$ci[post, , drop = FALSE]

  ci_hat <- as.integer(
    salso::salso(
      ci_post,
      loss = "binder",
      maxNClusters = env$hyper$K
    )
  )

  ll <- smp$loglik_subj[post, , drop = FALSE]

  lppd <- sum(
    apply(ll, 2, function(x)
      max(x) + log(mean(exp(x - max(x))))
    )
  )

  p_waic <- sum(apply(ll, 2, var))

  list(
    tag    = sub("^real_data_BAM_DDM_(.*)\\.RData$", "\\1", basename(f)),
    ci_hat = ci_hat,
    sizes  = paste(sort(table(ci_hat), decreasing = TRUE), collapse = "-"),
    moves  = sum(ci_post[-1, ] != ci_post[-nrow(ci_post), ]),
    waic   = -2 * (lppd - p_waic),
    p_waic = p_waic
  )
})

chain_table <- data.frame(
  chain  = vapply(chains, `[[`, "", "tag"),
  sizes  = vapply(chains, `[[`, "", "sizes"),
  moves  = vapply(chains, `[[`, 0, "moves"),
  WAIC   = round(vapply(chains, `[[`, 0, "waic"), 1),
  p_WAIC = round(vapply(chains, `[[`, 0, "p_waic"), 1)
)

chain_table$dWAIC <- round(
  chain_table$WAIC - min(chain_table$WAIC),
  1
)

chain_table <- chain_table[order(chain_table$WAIC), ]

ari_mat <- outer(seq_along(chains), seq_along(chains),
                 Vectorize(function(a, b) ari(chains[[a]]$ci_hat, chains[[b]]$ci_hat)))
dimnames(ari_mat) <- list(vapply(chains, `[[`, "", "tag"), vapply(chains, `[[`, "", "tag"))

print(chain_table, row.names = FALSE)
print(round(ari_mat, 2))
cat(sprintf("\nLowest WAIC: chain %s\n", chain_table$chain[1]))
