# Fourth simulation study: the two EP methods for the Student-t, varying thresholds and eps_frac

Self-contained folder (no file of the other studies is used). It creates its own copy of the matrices of scenarios A, B and C with the same
seeds, so the matrices are identical to those of the first study.

**Design.** As in the first study, thresholds u = c * (1, ..., 1) with 11 values of c in [-2, 2], the same degrees of freedom and the same matrices; in addition every
run is repeated for each value of `eps_grid = (0.01, 0.25, 0.5, 0.75, 0.99)` (`eps_frac`, the fraction of the smallest eigenvalue used as epsilon*). Only the two EP methods
are run: MET, TLR and SOV do not depend on `eps_frac`, and their results at the same matrices, degrees of freedom and thresholds are those of the first study.

| script | what it does |
| --- | --- |
| `00_make_matrices.R` | creates all matrices once (seeded) and saves them in `Matrices/` |
| `01_EP1.R` | EP1, Gaussian-Gamma EP, on scenarios A, B and C |
| `02_EP2.R` | EP2, structured Gaussian EP, on scenarios A, B and C |
| `10_collect.R` | errors against MET of the first study and all the quantities; `Output/collected.RDS` and `Output/tables/*.csv` |
| `11_plots.R` | figures in `Output/figures/`, against MET |
| `12_plots_exact.R` | scenario A against the exact value (two-dimensional integral): tables `accuracy_vs_exact*.csv` and figures in `Output/figures_exact/` |

Run in this order, from this folder. `settings.R` holds every number: `n_rep_EP = 30` replicates of the EP methods, as in the other studies (they are deterministic, so replicates only give the timing;
5 would be enough, and the cost is proportional to this number). `functions4.R` holds the two methods, `run_one` and `run_scenario4`, and sets the BLAS and OpenMP threads to 2 (`RhpcBLASctl`).

**Results** in `Results/<method>/<matrix>_df<df>.RDS` (one file per matrix and df) and `Results/<method>_<scenario>.RDS`. Columns: `method, scenario, matrix, m, rho, df, u, eps_frac,
replicate, logP, time` (seconds), `converged, sweeps`, `note` (a warning or error message, otherwise NA). Finished files are skipped, so an interrupted run can be launched again.

**Benchmark.** MET is not run here: `10_collect.R` and `11_plots.R` read the MET results of the first study from `abc_dir` in `settings.R`
(default `../SimulationStudy_ABC`, i.e. the folder of the first study placed next to this one; change it if needed). They are paired by matrix, degrees of freedom and threshold,
so the thresholds and degrees of freedom of the two studies must coincide. The EP replicates are averaged and compared with every MET replicate. `12_plots_exact.R` does not need the first study.

**Quantities and figures.** Errors are method minus MET (or minus the exact value), so **negative = underestimation**: on the log probabilities `diff_abs` (error with sign, nat),
`abs_err`, `rel_err` (divided by |log P of the benchmark|), `abs_rel_err`; on the probabilities `prob_rel_err`; and `time_ratio` (EP time over MET time of the first study).
Tables in `Output/tables/`: `accuracy` (by scenario, m, method, eps_frac), `accuracy_by_setting`, `accuracy_by_threshold`, `times`, `ep_convergence`, `matrices`, and
`eps_dependence` / `eps_dependence_by_threshold` (range over eps_frac of the EP log probability: the exact value does not depend on it). Figures, for each scenario (A: one per rho) and each
EP method: `<scenario>_<method>_logP_error`, `_logP_abs_error`, `_logP_rel_error`, `_logP_abs_rel_error`, `_prob_rel_error`, `_time`, boxplots with df in the rows, m in the columns,
the threshold c on the x axis and one colour per eps_frac.

Needs the packages `epmvt` (>= 0.3.2) and `RhpcBLASctl`; `ggplot2` for the figures.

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

## Discrepancy over epsilon*
`14_eps_discrepancy.R` (run after the EP scripts) writes `Output/tables/eps_discrepancy.tex`, a LaTeX table with the values of epsilon* on the rows and type of matrix by method on the columns.
Each cell is the largest absolute discrepancy between the EP log probabilities at that epsilon* and at epsilon* = 0.5, over all the thresholds: at each threshold the maximum
(or, with `inner <- "median"`, the median) over the matrices of the type, the degrees of freedom and the replicates is taken, and then the maximum over the thresholds. Options at the beginning of the script:
`inner` ("max" or "median"), `measure` ("logP", difference of the log probabilities, or "prob_rel", relative difference of the probabilities) and `ref_eps`. It also writes `eps_discrepancy.csv` and `eps_discrepancy_by_threshold.csv`.
