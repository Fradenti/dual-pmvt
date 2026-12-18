# Competitors and EP on the original scenarios


| script | what it does |
| --- | --- |
| `00_make_matrices.R` | creates all matrices of scenarios A, B, C once (seeded) and saves them in `Matrices/` |
| `A1.R` ... `A5.R` | scenario A with method 1 ... 5 |
| `B1.R` ... `B5.R` | scenario B with method 1 ... 5 |
| `C1.R` ... `C5.R` | scenario C with method 1 ... 5 |

Methods: **1** MET, **2** TLR, **3** SOV (Genz), **4** EP1 (Gaussian-Gamma), **5** EP2 (structured Gaussian).
Scenarios: **A** constant correlation (0.25, 0.50, 0.75), **B** correlation of Gaussian data, **C** Wishart.

`settings.R` holds every number (dimensions, degrees of freedom, thresholds, seeds, replicates, Monte Carlo sizes).
`functions.R` holds the five methods (`run_MET`, `run_TLR`, `run_SOV`, `run_EP1`, `run_EP2`) and `run_scenario`.

**Results** are saved in `Results/<method>/<matrix>_df<df>.RDS`, one file per matrix and degrees of freedom, and the whole
scenario in `Results/<method>_<scenario>.RDS`. Columns: `method, scenario, matrix, m, rho, df, u, replicate, logP, time`
(seconds, everything inside the call included), `converged, sweeps` (EP only), `note` (a warning or error message, otherwise NA).
If a run is interrupted, launch the same script again: finished files are skipped.

Needs the packages `TruncatedNormal`, `tlrmvnmvt` and `epmvt` (>= 0.3.2).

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
`15_plots_costs.R` (run after the method scripts) draws one figure with six panels, `Output/figures/computing_costs.pdf` and `.png`: the type of matrix (A, B, C) in the columns, the elapsed time in seconds and the ratio to the
time of MET in the rows, the dimension m (a factor) on the x axis and one box per method, over the thresholds, the degrees of freedom, the matrices of the type and the replicates.
The version without outliers is `computing_costs_nooutliers` (boxes and whiskers only, the axes adapted to them). Runs that failed (for example TLR for types B and C) are excluded; the ratio is computed run by run
against the median time of MET in the same setting. The size of the figure (`fig_width`, `fig_height`) and the order of the legend and of the boxes (`method_order`) are options at the beginning of the script.
The median and quartiles are in `Output/tables/computing_costs.csv`.

## Compact figures of the relative error, one for each degree of freedom
`16_plots_compact.R` (run after `10_collect.R` and `12_plots_exact.R`) draws compact figures of the relative error made of boxplots over the runs, in `Output/figures_relative/compact/`. The two values of nu are **not** pooled:
the rows are type x nu (two nested strips), the columns the dimension m, the x axis the threshold c. There are two figures, each on the log scale, (log p-hat - log p_0) / |log p_0| (files `dlog_*`), and on the probability scale,
(p-hat - p_0) / p_0 (files `dp_*`), each also without outliers (`_nooutliers`):
`<measure>_A_rho0.50_BC` (main: type A with rho = 0.50 against the exact value, types B and C against MET) and `<measure>_A_rho0.25_0.75` (supplement: type A with rho = 0.25 and 0.75).
The boxes pool the matrices of the type (one per dimension) and the replicates. Options at the beginning of the script: `measures`, `rho_main`, `rho_supp`, the sizes of the figures and `free_y`
(TRUE: each row of panels has its own vertical scale; FALSE: one scale for all). Keep in mind that the denominator of the log-scale error changes by a factor of about 100 over the thresholds
(|log p_0| is large in the left tail and small near the probability one), so that its errors are squeezed on the left and inflated on the right; the probability scale is comparable across thresholds,
but the Monte Carlo methods have long right tails on it, so that the version without outliers is the readable one. Negative values: underestimation.
