#ifndef EPMVT_UTILS_H
#define EPMVT_UTILS_H

#define ARMA_DONT_PRINT_ERRORS
#include <RcppArmadillo.h>
#include <cmath>
#include <limits>
#include "wsite.h"

namespace epmvt {

// Dual construction (Cholesky-based): Sigma - eps*I = P P', Omega = I/eps,
// kappa_i = u_i / sqrt(eps).
struct Dual {
  double eps_star;
  arma::mat P;        // lower triangular
  double Omega_diag;  // scalar, Omega = Omega_diag * I
  arma::vec kappa;
};

inline Dual build_dual_chol(const arma::mat& Sigma, const arma::vec& u,
                            double eps_frac, bool use_eigen) {
  const arma::uword m = u.n_elem;
  Dual d;
  if (use_eigen) {
    arma::vec ev;
    if (!arma::eig_sym(ev, Sigma)) Rcpp::stop("eigen decomposition of Sigma failed.");
    d.eps_star = eps_frac * ev.min();
    if (d.eps_star <= 0) Rcpp::stop("Sigma must be positive definite.");
    arma::mat M = Sigma - d.eps_star * arma::eye(m, m);
    if (!arma::chol(d.P, M, "lower"))
      Rcpp::stop("Cholesky factorization of Sigma - eps*I failed.");
  } else {
    d.eps_star = eps_frac * Sigma.diag().min();
    const double nF = arma::norm(Sigma, "fro");
    bool ok = false;
    while (!ok) {
      if (d.eps_star <= std::numeric_limits<double>::epsilon() * nF)
        Rcpp::stop("Could not find a valid eps_star: Sigma may not be positive definite.");
      arma::mat M = Sigma - d.eps_star * arma::eye(m, m);
      ok = arma::chol(d.P, M, "lower");
      if (!ok) d.eps_star /= 2.0;
    }
  }
  d.Omega_diag = 1.0 / d.eps_star;
  d.kappa = u / std::sqrt(d.eps_star);
  return d;
}

}  // namespace epmvt
#endif
