# Third simulation study: everything at the origin (u = 0)

Self-contained folder (no file of the other studies is used). It creates its own copy of the matrices of scenarios A, B and C with the same
seeds, so the matrices are identical to those of the first study.

**Design.** The threshold is always u = 0, where the Student-t orthant probability equals the Gaussian one and does not depend on the degrees of
freedom. For every matrix and every df (`settings.R`) each method is run at u = 0. The EP methods are run for every value of
`eps_grid = (0.01, 0.25, 0.5, 0.75, 0.99)` (`eps_frac`, the fraction of the smallest eigenvalue used as epsilon*). Methods:

| # | script | method |
| --- | --- | --- |
| 1 | `01_MET.R` | MET (benchmark) |
| 2 | `02_TLR.R` | TLR |
| 3 | `03_SOV.R` | SOV (Genz) |
| 4 | `04_EP1.R` | EP1, Gaussian-Gamma EP (`epmvt`) |
| 5 | `05_EP2.R` | EP2, structured Gaussian EP (`epmvt`) |
| 6 | `06_EPG.R` | EPG, Gaussian EP (`dualepis::ep_cdf`), called as `ep_cdf(a = -Inf, b = 0, Sigma, eps = 1 / eps_frac)` |

`dualepis` uses the reciprocal parameterisation: its `eps` is greater than 1 and equals `1 / eps_frac`. EPG does not depend on df, so it is run once per
matrix (not once per df) and is compared with MET for every df. `n_rep` replicates of MET, TLR, SOV; `n_rep_EP` of the EP methods (deterministic: only
the timing changes, 5 is enough). Each of `01_MET.R` ... `06_EPG.R` runs one method on scenarios A, B and C.

**Run, in this order, from this folder:** `00_make_matrices.R`, `01_MET.R` ... `06_EPG.R`, `10_collect.R`, `11_plots.R`.
Results in `Results/<method>/<matrix>_df<df>.RDS` and `Results/<method>_<scenario>.RDS` (columns `method, scenario, matrix, m, rho, df, eps_frac, replicate,
logP, time, converged, sweeps, note`). Finished files are skipped, so an interrupted run can be launched again. `functions3.R` holds the six methods,
`run_one` and `run_scenario3`, and sets the BLAS and OpenMP threads to 2 (`RhpcBLASctl`).

**Quantities.** Errors are method minus MET, so **negative = underestimation**: on the log probabilities `diff_abs` (error with sign, nat), `abs_err`,
`rel_err` (divided by |log P of MET|), `abs_rel_err`; on the probabilities `prob_rel_err` = (P - P_MET) / P_MET; and `time_ratio`.
Tables in `Output/tables/`:
`accuracy` (by scenario, m, method, eps_frac), `accuracy_by_setting`, `times`, `ep_convergence`, `failures`, `matrices`, and three tables specific to this study:
* `df_dependence`: range over df of the mean log probability. It must be zero in exact arithmetic; for EP it shows the numerical dependence, for MET, TLR, SOV it
  is Monte Carlo noise (compare with `median_sd_replicates`).
* `eps_dependence`: range over `eps_frac` of the EP log probability (EP1, EP2, EPG). Exact value: no dependence.
* `ep_vs_gaussian_ep`: difference between EP1 or EP2 and the Gaussian EP of `dualepis` at the same `eps_frac`: at u = 0 they solve the same problem.

**Figures** in `Output/figures/`, for each scenario (A: one per rho), boxplots over the replicates with df in the rows and m in the columns:
`<scenario>_eps_<type>` (x axis `eps_frac`, EP1, EP2, EPG) and `<scenario>_methods_<type>` (x axis the methods, EP methods at `eps_frac` = 0.5), with `<type>` equal to
`logP_error`, `logP_abs_error`, `logP_rel_error`, `logP_abs_rel_error`, `prob_rel_error`, `time`.

Needs the packages `TruncatedNormal`, `tlrmvnmvt`, `epmvt` (>= 0.3.2), `dualepis` and `RhpcBLASctl`; `ggplot2` for the figures.

## Diagnostics and metadata (epmvt >= 0.4.0)
* The EP runs save the full diagnostics, the version of `epmvt`, the settings and the R version in `Results/<method>_diag/` (and in
  `Results/<method>_<scenario>_diag.RDS`), with the same keys as the results. The warnings of every run, with their multiplicity, are in the
  column `note`; the elapsed time is kept when a run fails. The columns of the result files are unchanged.
* A result of an EP method without its diagnostics (for instance produced by an older version of the package) is recomputed when the scripts
  are launched again; nothing else is checked on restart. To redo a whole study, delete `Results/`.
* `13_diagnostics.R` writes `Output/tables/ep_diagnostics.csv` (convergence, safeguard counters, warnings), `ep_settings.csv` (versions and
  settings found in the results: one row per method) and `ep_warnings.csv`.
* The exact reference of scenario A is cached in `Output/exact_reference_A_v2.RDS` (values from the corrected quadrature; a previous
  `exact_reference_A.RDS` is not used).

## Relative-error figures in a folder of their own
The figures of the two relative errors, (p - p0)/p0 (`prob_rel_error`) and (log p - log p0)/|log p0| (`logP_rel_error`), are written in
`Output/figures_relative/vs_MET/` (benchmark MET) and `Output/figures_relative/vs_exact/` (exact value, scenario A). The other types (error and
absolute error on the log probabilities, time) stay in `Output/figures/` and `Output/figures_exact/`. Negative = underestimation.

## Figure options
* At the beginning of each plotting script (`11_plots.R`, `27_plots.R`, `12_plots_exact.R`, `28_plots_exact.R`) `fig_width` and `fig_height`
  (inches) can be changed.
* Every figure is saved twice: with all the points, and as `<name>_nooutliers` with the boxes and whiskers only; in this version the axis is
  zoomed on the boxes (the reference line is kept in view), so that a few extreme values do not squeeze them.
* The labels are written with R's plotmath (the mechanism behind `latex2exp::TeX`, no extra package): the axis labels are `(p-hat - p_0)/p_0`, `log p-hat - log p_0`, ... with `p_0` the benchmark
  (MET or the exact value), the panel titles read `m = 64` and `nu = 5`, the symbol of epsilon* replaces `eps_frac`, and there are no captions or subtitles. The titles are `Type A, rho = 0.50`, `Type B`, `Type C`
  (the method is added in the study with varying epsilon*). All of this is defined at the beginning of each plotting script (`ylabs`, `epsilon_lab`, `type_title`).
* The order of the methods in the legend and of the boxes (they are the same) is `method_order` at the beginning of the plotting scripts: EP1, EP2, EPG, MET, SOV, TLR.

## Discrepancy from the Gaussian EP
`14_gaussian_ep_discrepancy.R` (run after the EP scripts) writes `Output/tables/gaussian_ep_discrepancy.tex`, a LaTeX table with the dimension m and the degrees of freedom nu on the rows and the
type of matrix by method (Gaussian-Gamma EP, structured Gaussian EP) on the columns. Each cell is the maximum (or, with `inner <- "median"`, the median) of the absolute discrepancy between the log probability of the
Student-t EP and that of the Gaussian EP of `dualepis` at the same epsilon*, over the matrices of the type, the values of epsilon* and the replicates. Options at the beginning of the script: `inner`, `measure`
("logP" or "prob_rel") and `eps_use` (NULL for all the values of epsilon*, or a vector). It also writes `gaussian_ep_discrepancy.csv` and `gaussian_ep_discrepancy_by_matrix.csv`.
