# Validation study in small dimension (m = 2 and m = 4)

Purpose: check both EP implementations (Gaussian-Gamma EP, `EP1`, and structured Gaussian EP, `EP2`) against a reference value of the Student-t probability
that is accurate to about 1e-14 (relative), independently of MET or of any Monte Carlo method. The structure is the one of the other studies: settings,
matrices created once, one file per matrix and degrees of freedom, a collection step and figures/tables. Constant and random thresholds are in the same study.

## Design (`settings.R`)
* Dimensions m in {2, 4}; degrees of freedom nu in {5, 20}.
* Matrices (`00_make_matrices.R`): type A, constant correlation rho in {0.25, 0.50, 0.75}; type B, `cov2cor(A'A)` with A of size 2m x m (5 matrices per dimension);
  type C, Wishart with m + 3 degrees of freedom rescaled to a correlation matrix (5 matrices per dimension). Types B and C have correlations of both signs.
* Thresholds (`00_make_thresholds.R`): constant, u = c * (1, ..., 1), c on 11 equally spaced points of [-2, 2]; random, u = sigma * z with z ~ N(0, I_m),
  sigma in {0.01, 0.5, 1} and `n_u = 10` random vectors per dimension (the same for every method and every matrix of the same dimension).
* EP methods are deterministic: one run per setting, default settings of the package (eps_frac = 0.5).

## Reference value (`exact.R`)
With w = sqrt(lambda), lambda ~ Ga(nu/2, nu/2), P(T <= u) = int p_w(w) Phi_m(w u; Sigma) dw. The integrand is analytic in w and has a Gaussian decay; the Gaussian probability is
written, after the Cholesky factorization, as a nested integral. Everything is integrated with tensor-product Gauss-Legendre rules (40 nodes per Gaussian variable,
64 for the scale), a deterministic computation of about 0.3 seconds per probability in dimension 4. `04_check_reference.R` certifies it with five independent checks: a finer rule,
closed forms at the origin, an independent two-dimensional formula for type A, `mvtnorm::pmvt` and 25-digit arithmetic (`05_check_mpmath.py`).

## Order of the scripts
1. `00_make_matrices.R`, `00_make_thresholds.R`
2. `01_reference.R` reference values (a few minutes), `02_EP1.R`, `03_EP2.R` (a few seconds each)
3. `10_collect.R` errors against the reference: `delta = log p_hat - log p_0` (negative = underestimation), absolute error `|delta|`, relative error on the log scale
   `delta / |log p_0|` and on the probability scale `exp(delta) - 1`; tables in `Output/tables/`
4. `11_plots.R` figures (`Output/figures/`), `12_table_validation.R` LaTeX tables of the largest error, `15_table_mean_sd.R` compact table with the mean and the standard deviation of the error by scenario, `16_plot_compact.R` two compact figures (constant and random thresholds) with all the scenarios in one image, `17_convergence_table.R` convergence summary (percentage of converged runs, median and maximum number of sweeps; the same script can be copied in the folder of any other study)
5. `04_check_reference.R` (writes `Reference/check_cases.csv`), `python3 05_check_mpmath.py` (a few minutes; needs the Python module mpmath: `python3 -m pip install mpmath`; call it from a terminal or with `system()`, since `reticulate` may use a Python without mpmath), then `04_check_reference.R` again: `Output/tables/reference_certification.tex`
6. `13_diagnostics.R` convergence, warnings and versions of the EP runs

Scripts use relative paths: run them from this folder. The scripts of the EP methods skip files already computed; delete `Results/` (and `Reference/` if you change the quadrature settings) to start again.

**If you change `settings.R`** (dimensions, matrices, thresholds, quadrature), delete `Reference/` and `Results/` and run again from `00_make_matrices.R`. The scripts store the design in `Reference/design.RDS` and `Results/design.RDS` and stop with a message if `settings.R` no longer matches it (otherwise old reference values and new thresholds would be mixed).
