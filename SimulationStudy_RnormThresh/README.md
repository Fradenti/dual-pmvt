# Second simulation study: random thresholds around the origin

Self-contained folder: it does not use any file of the first study (scenarios A, B, C). It creates its own copy of the matrices with the
same seeds, so the matrices are identical to those of the first study.

**Design.** Scenarios A, B and C as in the first study, same degrees of freedom. The grid has three points sigma1 = 0.01, sigma2 = 0.5, sigma3 = 1.
At each point the threshold vector is **u = sigma * z**, with `z ~ N(0, I)`: a different threshold per coordinate, centred at 0. The vectors are
the same for every method and for every matrix of the same dimension, and the three sigmas differ only by the scale. Every method is compared
with MET on the same vector.

**Runs per vector** (`settings.R`): `n_u` random vectors per sigma and `n_rep_u` runs of each method on each vector (`n_rep_u_EP` for the EP methods).
Default `n_u = 1`, `n_rep_u = 30`: 30 runs on the same random vector. With `n_u = 30`, `n_rep_u = 1` you get one run on each of 30 vectors.
If you change `n_u`, run `20_make_thresholds.R` again and delete `Results/`.

| script | what it does |
| --- | --- |
| `00_make_matrices.R` | creates all matrices once (seeded) and saves them in `Matrices/` |
| `20_make_thresholds.R` | creates the random vectors once and saves them in `Thresholds/` |
| `21_MET.R`, `22_TLR.R`, `23_SOV.R`, `24_EP1.R`, `25_EP2.R` | one method on scenarios A, B and C; results in `Results/` (columns `sigma_id`, `sigma`, `vector_id`, `replicate`) |
| `26_collect.R` | errors against MET and all the quantities; `Output/collected.RDS` and `Output/tables/*.csv` (main table: `accuracy_by_sigma`) |
| `27_plots.R` | figures in `Output/figures/`, x axis sigma1, sigma2, sigma3 |

Run in this order, from this folder. `settings.R` holds every number; `functions2.R` holds the five methods (MET, TLR, SOV, EP1 = Gaussian-Gamma,
EP2 = structured Gaussian), `run_one` and `run_scenario2`; it also sets the BLAS and OpenMP threads to 2 (`RhpcBLASctl`).
Finished files are skipped, so an interrupted run can be launched again.

**Quantities and figures.** Errors are method minus MET, so **negative = underestimation**. On the log probabilities: `diff_abs` (error with sign, nat),
`abs_err`, `rel_err` (divided by |log P of MET|), `abs_rel_err`. On the probabilities: `prob_rel_err` = (P - P_MET) / P_MET. And `time_ratio`.
Six figures per scenario (A: one per rho): `_logP_error`, `_logP_abs_error`, `_logP_rel_error`, `_logP_abs_rel_error`, `_prob_rel_error`, `_time`.
Tables: `accuracy_by_sigma`, `accuracy`, `accuracy_by_setting`, `times`, `ep_convergence`, `failures`.

If you meant one random number added to all coordinates (`u = rnorm(1, 0, sigma) * (1, ..., 1)`), change in `20_make_thresholds.R`
`matrix(rnorm(m * n_u), m, n_u)` to `matrix(rep(rnorm(n_u), each = m), m, n_u)`.

Needs the packages `TruncatedNormal`, `tlrmvnmvt`, `epmvt` (>= 0.3.2) and `RhpcBLASctl`; `ggplot2` for the figures.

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

## Computing costs figure
`29_plots_costs.R` (run after the method scripts) draws one figure with six panels, `Output/figures/computing_costs.pdf` and `.png`: the type of matrix (A, B, C) in the columns, the elapsed time in seconds and the ratio to the
time of MET in the rows, the dimension m (a factor) on the x axis and one box per method, over the thresholds (here the random vectors and the values of sigma), the degrees of freedom, the matrices of the type and the replicates.
The version without outliers is `computing_costs_nooutliers` (boxes and whiskers only, the axes adapted to them). Runs that failed (for example TLR for types B and C) are excluded; the ratio is computed run by run
against the median time of MET in the same setting. The size of the figure (`fig_width`, `fig_height`) and the order of the legend and of the boxes (`method_order`) are options at the beginning of the script.
The median and quartiles are in `Output/tables/computing_costs.csv`.

## Compact figures of the relative error, one for each degree of freedom
`30_plots_compact.R` (run after `26_collect.R` and `28_plots_exact.R`) draws compact figures of the relative error made of boxplots over the runs, in `Output/figures_relative/compact/`. The two values of nu are **not** pooled:
the rows are type x nu (two nested strips), the columns the dimension m, the x axis sigma_1, sigma_2, sigma_3. There are two figures, each on the log scale, (log p-hat - log p_0) / |log p_0| (files `dlog_*`), and on the probability scale,
(p-hat - p_0) / p_0 (files `dp_*`), each also without outliers (`_nooutliers`):
`<measure>_A_rho0.50_BC` (main: type A with rho = 0.50 against the exact value, types B and C against MET) and `<measure>_A_rho0.25_0.75` (supplement: type A with rho = 0.25 and 0.75).
The boxes pool the matrices of the type (one per dimension) and the 30 runs on the random vector. Options at the beginning of the script: `measures`, `rho_main`, `rho_supp`, the sizes of the figures and `free_y`
(TRUE: each row of panels has its own vertical scale; FALSE: one scale for all). Keep in mind that the denominator of the log-scale error changes by a factor of about 100 over the thresholds
(|log p_0| is large in the left tail and small near the probability one), so that its errors are squeezed on the left and inflated on the right; the probability scale is comparable across thresholds,
but the Monte Carlo methods have long right tails on it, so that the version without outliers is the readable one. Negative values: underestimation.
