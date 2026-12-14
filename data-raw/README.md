# Raw data (not in the repository)

The application in Section 5 uses the public OpenNeuro dataset
**ds002739** (<https://openneuro.org/datasets/ds002739>). No raw or derived
data are distributed with this repository.

1. Download ds002739 and place it in `data-raw/ds002739/` (ignored by Git),
   or set the environment variable `BAMDDM_RAW` to its location. The scripts
   expect one folder per subject, `sub-XX/EEG/`, containing
   `EEG_data_sub-XX_run-YY.mat` and `EEG_events_sub-XX_run-YY.mat`.
2. From the repository root:

   ```sh
   Rscript real_data/01_build_behavioral_dataset.R   # -> data/dataset_ddm_full.csv
   Rscript real_data/02_extract_eeg_features.R       # -> data/dataset_eeg_features.csv
   ```

Derived files and model fits are written to `data/` (ignored by Git; set
`BAMDDM_DATA` to use another folder).
