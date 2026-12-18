#' epmvt: Expectation Propagation for Multivariate Student-t Probabilities
#'
#' Deterministic approximation of lower-orthant probabilities
#' \eqn{P(T \le u)}, \eqn{T \sim t_\nu(0, \Sigma)}, based on a dual hierarchical
#' probit representation and expectation propagation (EP).
#'
#' @useDynLib epmvt, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
