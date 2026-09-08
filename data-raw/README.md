# Raw data — not version-controlled

This folder is intentionally empty: no raw EEG/behavioral data should be
committed to the repo (see `.gitignore`).

## How to obtain the data

1. Download the **ds002739** dataset from OpenNeuro:
   https://openneuro.org/datasets/ds002739
2. Extract/place the downloaded files in this folder (`data-raw/`) — they
   are automatically ignored by Git thanks to the root `.gitignore`.
3. Run `scripts/extract_eeg_features_ds002739.R` to generate
   `dataset_eeg_features.csv` (trial-by-trial EEG features: CPP, N200,
   frontal theta) from the raw traces.
4. The behavioral file `dataset_ddm_full.csv` (choices, response times,
   empty EEG columns) needs to be prepared the same way — see the comments
   at the top of `scripts/run_ddm_real.R` for the expected format.

None of these intermediate files (`dataset_ddm_full.csv`,
`dataset_eeg_features.csv`) should be committed: they are derived from the
public raw data and can be regenerated in a few minutes.
