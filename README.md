# dual-pmvt: Expectation Propagation for multivariate Student-t probabilities

![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)
![R >= 4.0](https://img.shields.io/badge/R-%3E%3D%204.0-276DC3.svg)
![version](https://img.shields.io/badge/epmvt-0.4.3-informational.svg)
![language](https://img.shields.io/badge/C%2B%2B-Rcpp-orange.svg)

Code to reproduce the numerical experiments of the paper

> **Expectation Propagation for Multivariate Student-$t$ Probabilities via Dual Hierarchical Probit Representation**,  
[Denti, F.](https://fradenti.github.io/), [Fasano, A.](https://sites.google.com/view/augustofasano/home), and [Pozza, F.](https://francesco16p.github.io/)   
[ArXiv link](...).

and the R package **`epmvt`**, which implements the two Expectation Propagation (EP) approximations of the paper for the lower-orthant probability of a multivariate Student-$t$ distribution,

$$
p = \Pr(T \le u), \qquad T \sim t_m(0, \Sigma, \nu).
$$

Both approximations are based on the dual hierarchical probit representation of the Student-$t$ and are implemented in C++ (via `Rcpp` / `RcppArmadillo`):

- **EP1**, Gaussian-Gamma EP: `pmvt_ep(Sigma, u, df, method = "gg")`.
- **EP2**, structured Gaussian EP: `pmvt_ep(Sigma, u, df, method = "structured")`.

The studies compare them with MET (minimax exponential tilting, `TruncatedNormal::pmvt`), SOV (separation of variables, `tlrmvnmvt::GenzBretz`), TLR (tile-low-rank, `tlrmvnmvt::TLRQMC`) and, at the origin, with the Gaussian EP of the package `dualepis`.

## Contents of the repository

| Folder / file | Content |
|---|---|
| `epmvt/` | Source of the R package `epmvt` (version 0.4.3). |
| `epmvt_0.4.3.tar.gz`, `epmvt_0.4.3_source.zip` | The package as built, and its source, for the version used for the results of the paper. |
| `SimulationStudy_ABC/` | Constant thresholds $u = c\,\mathbf 1_m$, $c \in [-2, 2]$, matrices of types A, B, C. |
| `SimulationStudy_RnormThresh/` | Random thresholds $u = \sigma z$, $z \sim N_m(0, I_m)$, $\sigma \in \{0.01, 0.5, 1\}$. |
| `SimulationStudy_Eps_in_zero/` | Evaluation at the origin $u = 0$, with $\varepsilon_{\rm frac} \in \{0.01, 0.25, 0.5, 0.75, 0.99\}$, compared with the Gaussian EP. |
| `SimulationStudy_Eps_onlyEP/` | EP1 and EP2 only, constant thresholds, for the same grid of $\varepsilon_{\rm frac}$: dependence on the tuning parameter. |
| `SimulationStudy_Validation_small_m/` | Validation in dimension $m = 2, 4$ against a deterministic high-precision reference, independent of MET. |

Each study folder has its own `README` with the order of the scripts, and writes its results in `Results/` and its tables and figures in `Output/`.

## Design of the experiments (common to the studies)

- **Dimensions** $m \in \{64, 256, 512\}$ (and $m \in \{2, 4\}$ in the validation study), **degrees of freedom** $\nu \in \{5, 20\}$.
- **Matrices**: type A, constant correlation $\rho \in \{0.25, 0.50, 0.75\}$; type B, correlation matrix of $A^\top A$ with $A \in \mathbb R^{2m \times m}$ Gaussian; type C, correlation matrix of a Wishart draw with $m + 3$ degrees of freedom (ill-conditioned). The matrices are generated once, with fixed seeds, so that all methods use the same ones.
- **Replications**: 30 runs per configuration. The EP algorithms are deterministic, so their replicates only serve to measure the computing time; MET, SOV and TLR are Monte Carlo methods, with $10^4$ samples in total (SOV and TLR: 20 batches of 500).
- **Reference value**: for type A the probability is computed by numerical integration (exact up to $10^{-10}$ relative tolerance, for any threshold vector); for types B and C, MET is the reference. In the validation study, the reference is a tensor Gauss–Legendre quadrature in high-precision arithmetic.
- **Error measures**: relative error on the probability scale, $(\hat p - p_0)/p_0$, and on the log scale, $(\log \hat p - \log p_0)/|\log p_0|$. Negative values mean underestimation.
- **EP settings** (identical for EP1 and EP2 in all studies): $\varepsilon^\ast = \varepsilon_{\rm frac}\,\lambda_{\min}(\Sigma)$ with $\varepsilon_{\rm frac} = 0.5$ unless stated otherwise, no damping, at most 100 sweeps, relative tolerance $10^{-3}$ on the site parameters and $10^{-6}$ on $\log \hat p$ (the defaults of `epmvt` 0.4.3). Each run saves its diagnostics, the package version and its settings; `13_diagnostics.R` in each study checks that all the results come from one version and one set of settings.

## Requirements

- R $\ge$ 4.0.0 (the results were obtained with R 4.6.2 on Linux), and a C++ compiler for `epmvt`.
- R packages: `Rcpp`, `RcppArmadillo` (for `epmvt`), `TruncatedNormal` (MET, version [to fill]), `tlrmvnmvt` (SOV and TLR, version [to fill]), `ggplot2` (figures), `dualepis` (Gaussian EP, for `SimulationStudy_Eps_in_zero`).
- Validation study only: Python with `mpmath` through `reticulate`.

Install the package from the repository:

```r
# from GitHub
remotes::install_github("fradenti/dual-pmvt", subdir = "epmvt")

# or from the tarball in this repository
install.packages("epmvt_0.4.3.tar.gz", repos = NULL, type = "source")
```

A minimal example:

```r
library(epmvt)
m <- 10; Sigma <- 0.5 * diag(m) + 0.5   # constant correlation 0.5
u <- rep(-1, m)
fit1 <- pmvt_ep(Sigma, u, df = 5, method = "gg")
fit2 <- pmvt_ep(Sigma, u, df = 5, method = "structured")
exp(c(fit1$log_prob, fit2$log_prob))
```

(`fit$log_prob` is the log-probability, see `?pmvt_ep` for the other elements of the output, including the convergence diagnostics.)

## How to reproduce the results

1. Install the requirements above.
2. In each study folder, run the scripts in the order given in its `README`: matrices and thresholds are generated first, then the methods (MET, SOV and TLR where relevant, then EP1 and EP2), then the collection of the results, the tables and the figures. The results are saved in `Results/` one file per method and type of matrix, so the runs can be interrupted and resumed.
3. Run the `XX_diagnostics.R` script to obtain the convergence diagnostics and the settings of the EP runs.


## Notes

- The computing times include factorisations, initialisation and all the iterations of each method, and are elapsed times.
- TLR could not be run for the random correlation matrices (types B and C), because the Cholesky factorization of the compressed matrix fails; these cases are therefore reported without TLR.
- The Gaussian-Gamma EP evaluates the noncentral-$t$ distribution function with R's `pnt`, which may issue a precision warning in the upper tail; these warnings are recorded in the `note` column of the results.

## Citation

If you use this code, please cite:
```bibtex
@article{dual-epmvt,
  author = {Denti, Francesco and Fasano, Augusto and Pozza, Francesco},
  title  = {Expectation Propagation for Multivariate {Student}-$t$ Probabilities
            via Dual Hierarchical Probit Representation},
  journal= {ArXiv Preprint},
  year   = {2026},
  url    = {https://github.com/fradenti/dual-pmvt}
}
```

Please report any comment or bug by opening an issue in this repo.