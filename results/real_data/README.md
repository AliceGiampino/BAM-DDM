# Application results (Section 5, Appendices C and D)

Results of the chain reported in the paper (seed 332), written by
`real_data/04_plot_real.R 332` and `real_data/05_run_competitors_real.R 332`.
The posterior draws (`real_data_BAM_DDM_332.RData`) are not in the repository
because of their size.

| File | Content |
|---|---|
| `partition.csv` | salso point estimate (Binder loss): subject, cluster (Cluster 1 = largest) |
| `psm.csv` | posterior similarity matrix, N x N, subjects in original order |
| `drift_by_cluster.csv` | cluster-average drift by block and cell, with 95% bands (Figure drift_by_cluster) |
| `boundary_by_cluster.csv` | posterior mean boundaries by cluster, relabeled |
| `weights.csv`, `sizes.csv` | posterior mean ordered mixture weights; cluster sizes |
| `trace_omega.csv` | relabeled traces of the mixture weights |
| `rt_by_cluster.csv` | observed mean RT by cluster, block and cell |
| `eeg_by_cluster.csv` | subject-level EEG covariates with cluster label |
| `ppc.csv` | posterior predictive summaries (90% intervals) and observed values |
| `beta_pip.csv` | coefficients, SD, 95% interval and PIP: BAM-DDM (relabeled, by cluster) and SH |
| `fit_comparison.csv` | in-sample predictive RMSE of BAM-DDM, TS and SH |
| `waic.csv` | WAIC of BAM-DDM and SH |
| `contingency_bam_ts.csv` | BAM-DDM vs TS partitions |
| `tab_*.tex` | LaTeX tables of Appendix D |
