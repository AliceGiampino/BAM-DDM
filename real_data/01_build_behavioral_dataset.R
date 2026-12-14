# =============================================================================
#  01_build_behavioral_dataset.R  —  trial-level behavioral data from ds002739
#
#  Reads the event files of the OpenNeuro dataset ds002739 (see
#  data-raw/README.md), <RAW_DIR>/sub-XX/EEG/EEG_events_sub-XX_run-YY.mat,
#  and writes one row per trial with the original trial index, so that it
#  can be joined with the EEG features (02_extract_eeg_features.R) on
#  (subject, session, trial). The EEG columns are left empty here and are
#  filled by the join in 03_run_bamddm_real.R.
#
#  Coding: stimulus = dot direction (0 = rightward, 180 = leftward motion),
#          choice   = 1 left, 2 right; correct = accuracy (1 = correct).
#  Trials flagged in `excludedtrials` are kept here (they only lack EEG
#  features); RT filtering (100-3000 ms) is done in 03_run_bamddm_real.R.
#
#  Output: <DATA_DIR>/dataset_ddm_full.csv
#  Usage, from the repository root:
#    BAMDDM_RAW=/path/to/ds002739 Rscript real_data/01_build_behavioral_dataset.R
# =============================================================================

library(R.matlab)
library(dplyr)

RAW_DIR  <- Sys.getenv("BAMDDM_RAW",  "data-raw/ds002739")
DATA_DIR <- Sys.getenv("BAMDDM_DATA", "data")
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)

get_run  <- function(f) as.integer(gsub(".*run-(\\d+).*", "\\1", basename(f)))
num_or_na <- function(x, n) if (is.null(x)) rep(NA_real_, n) else as.numeric(x)

sub_dirs <- list.dirs(RAW_DIR, recursive = FALSE, full.names = TRUE)
sub_dirs <- sub_dirs[grepl("sub-\\d+", basename(sub_dirs))]
cat(sprintf("Subjects found: %d\n", length(sub_dirs)))

rows <- list()
for (sub_dir in sub_dirs) {
  ev_files <- list.files(file.path(sub_dir, "EEG"), pattern = "EEG_events.*\\.mat$", full.names = TRUE)
  for (f in ev_files[order(get_run(ev_files))]) {
    ev <- readMat(f)
    n  <- length(ev$tstim)
    rows[[length(rows) + 1]] <- data.frame(
      subject    = basename(sub_dir),
      session    = get_run(f),
      trial      = seq_len(n),
      stimulus   = as.numeric(ev$dotdirection),
      choice     = as.integer(ev$choice),
      accuracy   = as.integer(ev$accuracy),
      rt_ms      = as.numeric(ev$RT),
      confidence = num_or_na(ev$confidence, n),
      tstim      = as.numeric(ev$tstim),
      tresp      = as.numeric(ev$tresp),
      tconf      = num_or_na(ev$tconf, n),
      eeg_excluded = seq_len(n) %in% as.integer(ev$excludedtrials)
    )
  }
}

df <- bind_rows(rows) %>%
  filter(!is.na(rt_ms), !is.na(choice)) %>%
  mutate(
    stimulus_sign = NA_real_,
    response_ddm  = choice - 1L,                 # 0 = left, 1 = right
    correct       = accuracy,
    rt_sec        = rt_ms / 1000,
    confidence_z  = as.numeric(scale(confidence)),
    cpp_amplitude = NA_real_, n200_amplitude = NA_real_, theta_power = NA_real_,
    cpp_z = NA_real_, n200_z = NA_real_, theta_z = NA_real_
  ) %>%
  select(subject, session, trial, stimulus, stimulus_sign, choice, response_ddm,
         accuracy, correct, rt_ms, rt_sec, confidence, confidence_z, tstim, tresp, tconf,
         cpp_amplitude, n200_amplitude, theta_power, cpp_z, n200_z, theta_z, eeg_excluded)

# sanity checks on the coding used by the model (see 03_run_bamddm_real.R)
stopifnot(all(df$stimulus %in% c(0, 180)), all(df$choice %in% 1:2))
stopifnot(all((df$choice == ifelse(df$stimulus == 180, 1L, 2L)) == (df$correct == 1)))

cat(sprintf("Trials: %d | subjects: %d | sessions per subject: %s | accuracy %.3f\n",
            nrow(df), n_distinct(df$subject),
            paste(unique(table(unique(df[, c("subject", "session")])$subject)), collapse = "/"),
            mean(df$correct)))

write.csv(df, file.path(DATA_DIR, "dataset_ddm_full.csv"), row.names = FALSE)
cat("Saved:", file.path(DATA_DIR, "dataset_ddm_full.csv"), "\n")
