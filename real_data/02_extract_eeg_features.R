# =============================================================================
#  02_extract_eeg_features.R  —  trial-by-trial EEG features from ds002739
#
#  Input : the OpenNeuro dataset ds002739 (see data-raw/README.md), one folder
#          per subject, <RAW_DIR>/sub-XX/EEG/ with
#    EEG_data_sub-XX_run-YY.mat    EEGdata cell array:
#        Y            [63 channels x samples], continuous signal
#        fd           effective sampling rate (1000 Hz; fs = 5000 is the
#                     original rate, fsr = 5 the downsampling factor)
#        chnan        excluded channel (57)
#    EEG_events_sub-XX_run-YY.mat
#        tstim, tresp       stimulus / response onset (samples)
#        dotdirection       0 = rightward, 180 = leftward motion
#        choice             1 = left, 2 = right
#        RT (ms), accuracy, confidence (1-9), excludedtrials
#
#  Features (windows relative to stimulus onset, baseline -200..0 ms):
#    N200  : most negative value of the channel-averaged, baseline-corrected
#            signal in 150-275 ms (occipital channels)
#    CPP   : mean baseline-corrected amplitude in 300-600 ms (centro-parietal)
#    theta : mean 4-8 Hz power (FFT periodogram) in 0-600 ms (fronto-central)
#  After removing excluded trials and RTs outside 100-3000 ms, each feature is
#  z-scored over all trials (theta after log1p).
#
#  Output: <DATA_DIR>/dataset_eeg_features.csv (and .rds)
#  Usage, from the repository root:
#    BAMDDM_RAW=/path/to/ds002739 Rscript real_data/02_extract_eeg_features.R
# =============================================================================

library(R.matlab)
library(tidyverse)

RAW_DIR  <- Sys.getenv("BAMDDM_RAW",  "data-raw/ds002739")
DATA_DIR <- Sys.getenv("BAMDDM_DATA", "data")
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
#  Channel indices (1-based rows of EEGdata$Y) used in the paper.
#  Channel 57 is excluded for all subjects.
# -----------------------------------------------------------------------------
CPP_CH   <- c(31, 48, 29, 33, 46, 50)   # centro-parietal
N200_CH  <- c(58, 59, 60, 61, 62, 63)   # occipital
THETA_CH <- c(6, 22, 21, 23)            # frontal
EXCLUDED <- 57

FS <- 1000  # Hz, fallback if the field "fd" is missing


# =============================================================================
#  FEATURES OF ONE RUN
# =============================================================================

extract_eeg_features <- function(eeg_path, events_path, subject_id, run_id) {

  cat(sprintf("  [%s run-%02d] loading EEG...\n", subject_id, run_id))

  mat_eeg <- tryCatch(readMat(eeg_path),
                      error = function(e) { cat("  EEG ERROR:", e$message, "\n"); NULL })
  if (is.null(mat_eeg)) return(NULL)

  # EEGdata is a cell array: eeg_cell[[i]] is already the matrix / value
  eeg_cell    <- mat_eeg$EEGdata
  field_names <- attr(eeg_cell, "dimnames")[[1]]

  y_idx <- which(field_names == "Y")
  if (length(y_idx) == 0) { cat("  ERROR: field 'Y' not found in EEGdata\n"); return(NULL) }
  eeg_signal <- eeg_cell[[y_idx]]                       # [63 x samples]

  fd_idx    <- which(field_names == "fd")               # effective rate, not "fs"
  fs_actual <- if (length(fd_idx) > 0) as.numeric(eeg_cell[[fd_idx]]) else FS

  n_ch   <- nrow(eeg_signal)
  n_samp <- ncol(eeg_signal)
  cat(sprintf("  EEG: %d channels x %d samples (%.1f min) at %d Hz\n",
              n_ch, n_samp, n_samp / fs_actual / 60, fs_actual))

  valid_ch <- setdiff(seq_len(n_ch), EXCLUDED)
  clip_ch  <- function(ch_idx) intersect(ch_idx, valid_ch)
  cpp_ch   <- clip_ch(CPP_CH)
  n200_ch  <- clip_ch(N200_CH)
  theta_ch <- clip_ch(THETA_CH)

  # --- events ---------------------------------------------------------------
  mat_ev <- tryCatch(readMat(events_path),
                     error = function(e) { cat("  EVENTS ERROR:", e$message, "\n"); NULL })
  if (is.null(mat_ev)) return(NULL)

  tstim       <- as.integer(mat_ev$tstim)           # samples
  tresp       <- as.integer(mat_ev$tresp)           # samples
  RT          <- as.numeric(mat_ev$RT)              # ms
  dotdir      <- as.numeric(mat_ev$dotdirection)    # 0 = right, 180 = left
  choice      <- as.integer(mat_ev$choice)          # 1 = left, 2 = right
  accuracy    <- as.integer(mat_ev$accuracy)
  confidence  <- as.numeric(mat_ev$confidence)
  excl_trials <- as.integer(mat_ev$excludedtrials)

  n_trials <- length(tstim)
  cat(sprintf("  trials: %d | excluded: %d\n", n_trials, length(excl_trials)))

  # --- windows (ms, relative to stimulus onset) -----------------------------
  BL_START    <- -200; BL_END    <-   0
  N200_START  <-  150; N200_END  <- 275
  CPP_START   <-  300; CPP_END   <- 600
  THETA_START <-    0; THETA_END <- 600

  cpp_amplitude  <- rep(NA_real_, n_trials)
  n200_amplitude <- rep(NA_real_, n_trials)
  theta_power    <- rep(NA_real_, n_trials)
  baseline_ok    <- rep(FALSE, n_trials)

  ms2samp <- function(ms) round(ms * fs_actual / 1000)

  for (i in seq_len(n_trials)) {
    t0 <- tstim[i]
    bl_idx    <- (t0 + ms2samp(BL_START))    : (t0 + ms2samp(BL_END))
    n200_idx  <- (t0 + ms2samp(N200_START))  : (t0 + ms2samp(N200_END))
    cpp_idx   <- (t0 + ms2samp(CPP_START))   : (t0 + ms2samp(CPP_END))
    theta_idx <- (t0 + ms2samp(THETA_START)) : (t0 + ms2samp(THETA_END))

    if (any(bl_idx < 1) || any(cpp_idx > n_samp)) next   # window outside the recording
    baseline_ok[i] <- TRUE

    subtract_baseline <- function(ch_set, win_idx) {
      seg <- eeg_signal[ch_set, win_idx, drop = FALSE]
      bl  <- eeg_signal[ch_set, bl_idx,  drop = FALSE]
      seg - rowMeans(bl, na.rm = TRUE)
    }

    # CPP: spatio-temporal mean, 300-600 ms
    if (length(cpp_ch) > 0 && max(cpp_idx) <= n_samp)
      cpp_amplitude[i] <- mean(subtract_baseline(cpp_ch, cpp_idx), na.rm = TRUE)

    # N200: negative peak of the channel average, 150-275 ms
    if (length(n200_ch) > 0 && max(n200_idx) <= n_samp)
      n200_amplitude[i] <- min(colMeans(subtract_baseline(n200_ch, n200_idx), na.rm = TRUE))

    # theta: mean periodogram power in 4-8 Hz of the channel average, 0-600 ms
    if (length(theta_ch) > 0 && max(theta_idx) <= n_samp) {
      ts    <- colMeans(subtract_baseline(theta_ch, theta_idx), na.rm = TRUE)
      n     <- length(ts)
      psd   <- (Mod(fft(ts))^2) / n
      freqs <- (seq_len(n) - 1) * fs_actual / n
      band  <- which(freqs >= 4 & freqs <= 8)
      theta_power[i] <- if (length(band) > 0) mean(psd[band], na.rm = TRUE) else NA_real_
    }
  }
  cat(sprintf("  features extracted: %d/%d trials\n", sum(baseline_ok), n_trials))

  tibble(
    subject        = subject_id,
    run            = run_id,
    trial          = seq_len(n_trials),
    excluded       = seq_len(n_trials) %in% excl_trials,
    stimulus       = ifelse(dotdir == 0, 2L, 1L),   # 1 = left, 2 = right (as choice)
    dotdirection   = dotdir,
    choice         = choice,
    accuracy       = accuracy,
    rt_ms          = RT,
    confidence     = confidence,
    tstim_samp     = tstim,
    tresp_samp     = tresp,
    cpp_amplitude  = cpp_amplitude,
    n200_amplitude = n200_amplitude,
    theta_power    = theta_power,
    baseline_ok    = baseline_ok
  )
}


# =============================================================================
#  LOOP OVER SUBJECTS AND RUNS
# =============================================================================

sub_dirs <- list.dirs(RAW_DIR, recursive = FALSE, full.names = TRUE)
sub_dirs <- sub_dirs[grepl("sub-\\d+", basename(sub_dirs))]
cat(sprintf("Subjects found: %d\n\n", length(sub_dirs)))

get_run  <- function(f) as.integer(gsub(".*run-(\\d+).*", "\\1", basename(f)))
all_data <- list()

for (sub_dir in sub_dirs) {
  sub_id  <- basename(sub_dir)
  eeg_dir <- file.path(sub_dir, "EEG")
  if (!dir.exists(eeg_dir)) { cat("  no EEG folder for", sub_id, "\n"); next }

  data_files   <- list.files(eeg_dir, pattern = "EEG_data.*\\.mat$",   full.names = TRUE)
  events_files <- list.files(eeg_dir, pattern = "EEG_events.*\\.mat$", full.names = TRUE)
  runs_data    <- get_run(data_files)
  runs_events  <- get_run(events_files)
  runs_common  <- intersect(runs_data, runs_events)
  cat(sprintf("--- %s: %d runs ---\n", sub_id, length(runs_common)))

  for (run in sort(runs_common)) {
    df_run <- extract_eeg_features(data_files[runs_data == run], events_files[runs_events == run],
                                   sub_id, run)
    if (!is.null(df_run)) all_data[[length(all_data) + 1]] <- df_run
  }
}


# =============================================================================
#  ASSEMBLE, STANDARDIZE, SAVE
# =============================================================================

df_eeg <- bind_rows(all_data)
cat(sprintf("\nRows: %d | subjects: %d\n", nrow(df_eeg), n_distinct(df_eeg$subject)))
df_eeg %>%
  summarise(pct_cpp_na   = 100 * mean(is.na(cpp_amplitude)),
            pct_n200_na  = 100 * mean(is.na(n200_amplitude)),
            pct_theta_na = 100 * mean(is.na(theta_power))) %>%
  print()

df_eeg <- df_eeg %>%
  filter(!excluded, baseline_ok, !is.na(rt_ms), rt_ms >= 100, rt_ms <= 3000) %>%
  mutate(
    cpp_z     = as.numeric(scale(cpp_amplitude)),
    n200_z    = as.numeric(scale(n200_amplitude)),
    theta_log = log1p(theta_power),                       # periodogram power is right-skewed
    theta_z   = as.numeric(scale(log1p(theta_power)))
  )

write_csv(df_eeg, file.path(DATA_DIR, "dataset_eeg_features.csv"))
saveRDS(df_eeg,   file.path(DATA_DIR, "dataset_eeg_features.rds"))
cat("Saved:", file.path(DATA_DIR, "dataset_eeg_features.csv"), "\n")
