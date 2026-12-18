#' EP approximation of a multivariate Student-t lower-orthant probability
#'
#' Approximates \eqn{P(T \le u)} for \eqn{T \sim t_\nu(0, \Sigma)} through the dual
#' hierarchical probit representation of the probability and expectation
#' propagation. Two approximations are available.
#'
#' \describe{
#'   \item{\code{"structured"}}{Structured Gaussian EP: full Gaussian
#'   approximation over \eqn{(\beta, w)}, \eqn{w = \sqrt{\lambda}}, with an
#'   additional EP site for the square-root-Gamma prior of \eqn{w}. Likelihood
#'   sites are closed form; the \eqn{w}-site uses one-dimensional quadrature.}
#'   \item{\code{"gg"}}{Gaussian-Gamma EP: keeps the Gaussian-Gamma scale-mixture
#'   structure (\eqn{\beta} and \eqn{\lambda} independent). Hybrid normalisers are
#'   noncentral-t distribution functions; z-moments use finite differences.}
#' }
#'
#' Both methods share the same defaults (\code{eps_frac = 0.5}, \code{damping = 1},
#' \code{max_sweeps = 100}, \code{tol = 1e-3}, \code{tol_logP = 1e-6}). The relative site tolerance \code{1e-3} is the same for the two methods
#' (versions up to 0.4.2 used \code{1e-4} for \code{"structured"}); with \code{tol_logP} in force it changes the log probability of the structured EP by at most about \code{3e-7} in the cases checked.
#' The default convergence criterion (\code{tol_type = "relative"}) is scale free:
#' the change of each site's natural parameters is expressed relative to the
#' marginal scale of its linear predictor (\eqn{\Delta\tau\, s^2},
#' \eqn{\Delta\eta\, s}) and, for the Gamma site, to the global shape and rate.
#' The legacy absolute criterion of v0.1 (\code{tol_type = "absolute"}) depends on
#' the scale of the problem, and can be misleading when \code{Sigma} is
#' ill-conditioned (small \eqn{\varepsilon^*} makes the site parameters tiny).
#' The Gaussian-Gamma method differentiates noncentral-t distribution functions by finite differences: for it, a much smaller \code{tol}
#' may be limited by the noise of the differences on ill-conditioned problems.
#' The site tolerance is \emph{not} a bound on the error of the log probability, so convergence also requires the log
#' probability to be stable (\code{tol_logP}): without it, in deep tails with large \code{m}, the Gaussian-Gamma EP stopped before
#' the evidence had settled and its value depended on \code{eps_frac} by up to 0.08 nat (the fixed point does not depend on it).
#' \code{converged = TRUE} means that the stopping rules were met; it is not a certificate of accuracy with respect to the exact probability.
#' A warning is issued if the algorithm does not converge, or if site updates were
#' skipped or floored for numerical reasons.
#'
#' @param Sigma Symmetric positive-definite scale matrix (m x m).
#' @param u Numeric vector of upper limits, length m. Only lower-orthant
#'   probabilities \eqn{P(T \le u)} are supported.
#' @param df Degrees of freedom \eqn{\nu > 0}.
#' @param method \code{"structured"} (default) or \code{"gg"}.
#' @param eps_frac Fraction of the smallest eigenvalue of \code{Sigma} used as
#'   \eqn{\varepsilon^*}, in (0, 1).
#' @param max_sweeps Maximum number of EP sweeps.
#' @param damping Damping factor in (0, 1].
#' @param tol Tolerance on the maximum change of site parameters in a sweep (default \code{1e-3}, the same for both methods;
#'   \code{NULL} selects the default).
#' @param tol_logP Tolerance on the change of the log probability between two successive sweeps: a run is declared converged only if,
#'   besides the site tolerance, the log probability changed by less than this (default 1e-6; \code{Inf} disables the check). The site
#'   tolerance alone is not a bound on the error of the evidence.
#' @param rank_one Structured EP only: how the rank-one update of the posterior covariance (V minus a multiple of the product of a vector and its transpose) is computed: \code{"loop"}
#'   (default; a loop over the columns) or \code{"gemm"} (a matrix-matrix product, as in versions up to 0.4.1). The results are the same up to rounding;
#'   the speed depends on the BLAS in use, so both can be timed on a given machine.
#' @param tol_type \code{"relative"} (default, scale free) or \code{"absolute"} (v0.1 behaviour).
#' @param trace If \code{TRUE}, record the path of the algorithm sweep by sweep (see \code{trace} in the value).
#' @param warn Issue warnings for non-convergence and numerical safeguards (default \code{TRUE}).
#' @param use_eigen If \code{TRUE} (default) the smallest eigenvalue is computed
#'   exactly; otherwise \code{min(diag(Sigma))} is used with adaptive halving.
#' @param w_site_method For \code{method = "structured"}: quadrature used for the
#'   \eqn{w}-prior site. \code{"auto"} (default) uses the completed-square direct
#'   quadrature with a log-w fallback, \code{"direct"} only the former,
#'   \code{"logw"} only the latter.
#' @param update_w_site_first Update the \eqn{w}-site before the likelihood
#'   sites in each sweep (structured only).
#' @param min_cavity_precision,min_denom Numerical safeguards (structured only).
#' @param fd_eps Relative finite-difference step (gg only).
#'
#' @return An object of class \code{"epmvt"}: a list with
#'   \item{log_prob}{EP approximation of \eqn{\log P(T \le u)}.}
#'   \item{prob}{\code{exp(log_prob)}.}
#'   \item{converged}{\code{TRUE} only if the tolerance was reached \emph{and} no site update was skipped in the last sweep
#'   (a skipped site contributes nothing to the change used by the criterion). \code{converged_delta} is the tolerance criterion alone;
#'   \code{n_skipped_last_sweep} counts the skipped updates in the last sweep.}
#'   \item{sweeps, last_delta}{The number of EP
#'   sweeps (iterations) performed and the largest change of the site parameters in the last
#'   sweep, measured with the criterion selected by \code{tol_type}.}
#'   \item{time}{Internal run time in seconds, measured in C++: \code{total}, \code{setup}
#'   (eigenvalue, Cholesky and initialisation) and \code{iterations} (the EP sweeps).}
#'   \item{trace}{Only if \code{trace = TRUE}: a data frame with one row per sweep and columns
#'   \code{sweep}, \code{delta}, \code{log_prob} (the EP approximation if the algorithm
#'   stopped at that sweep) and \code{elapsed} (seconds since the start of the sweeps).}
#'   \item{eps_star}{The value of \eqn{\varepsilon^*} used.}
#'   \item{n_skipped}{Number of site updates skipped for numerical reasons
#'   (additional counters for each method in \code{diagnostics}).}
#'   \item{version, settings}{Version of the package and the settings of the run, to be stored with the results.}
#'   \item{method, diagnostics, fit}{Method used, counters and the raw fit.}
#'
#' @examples
#' m <- 20
#' Sigma <- matrix(0.5, m, m); diag(Sigma) <- 1
#' pmvt_ep(Sigma, u = rep(0.5, m), df = 5)
#' pmvt_ep(Sigma, u = rep(0.5, m), df = 5, method = "gg")
#' @export
pmvt_ep <- function(Sigma, u, df,
                    method = c("structured", "gg"),
                    eps_frac = 0.5,
                    max_sweeps = 100L,
                    damping = 1,
                    tol = 1e-3,
                    tol_type = c("relative", "absolute"),
                    tol_logP = 1e-6,
                    rank_one = c("loop", "gemm"),
                    trace = FALSE,
                    warn = TRUE,
                    use_eigen = TRUE,
                    w_site_method = c("auto", "direct", "logw"),
                    update_w_site_first = FALSE,
                    min_cavity_precision = 1e-12,
                    min_denom = 1e-10,
                    fd_eps = 1e-4) {
  method <- match.arg(method)
  w_site_method <- match.arg(w_site_method)
  tol_type <- match.arg(tol_type)
  rank_one <- match.arg(rank_one)
  relative <- tol_type == "relative"
  if (is.null(tol)) tol <- 1e-3
  if (!is.finite(tol) || tol <= 0) stop("tol must be positive.")
  validate_inputs(Sigma, u, df, eps_frac, damping)
  validate_scalar(max_sweeps, "max_sweeps", integer_valued = TRUE)
  if (!is.numeric(tol_logP) || length(tol_logP) != 1L || is.na(tol_logP) || tol_logP <= 0) stop("tol_logP must be a single positive number (Inf disables the check).")
  validate_scalar(fd_eps, "fd_eps"); validate_scalar(min_cavity_precision, "min_cavity_precision"); validate_scalar(min_denom, "min_denom")
  for (nm in c("use_eigen", "update_w_site_first", "trace", "warn"))
    if (!is.logical(get(nm)) || length(get(nm)) != 1L || is.na(get(nm))) stop(nm, " must be TRUE or FALSE.")
  storage.mode(Sigma) <- "double"
  u <- as.numeric(u)

  if (method == "structured") {
    fit <- ep_sg_cpp(Sigma, u, as.numeric(df),
                     w_method = match(w_site_method, c("auto", "direct", "logw")) - 1L,
                     eps_frac = eps_frac, use_eigen = use_eigen,
                     max_sweeps = as.integer(max_sweeps), damping = damping, tol = tol,
                     min_cavity_precision = min_cavity_precision, min_denom = min_denom,
                     update_w_site_first = update_w_site_first, relative = relative, trace = trace, tol_logP = tol_logP, rank_one_loop = (rank_one == "loop"))
    diag_names <- c("n_skipped_cavity", "n_skipped_moments", "n_skipped_update", "n_skipped_w", "n_skipped_w_cavity",
                    "n_skipped_w_quad", "n_skipped_w_update", "n_w_inactive", "n_quad_disagree", "n_quad_fallback",
                    "n_backtrack", "min_damping_used", "n_w_var_floor", "n_probit_var_floor")
  } else {
    fit <- ep_gg_cpp(Sigma, u, as.numeric(df), eps_frac = eps_frac, use_eigen = use_eigen,
                     max_sweeps = as.integer(max_sweeps), damping = damping, tol = tol,
                     fd_eps = fd_eps, relative = relative, trace = trace, tol_logP = tol_logP)
    diag_names <- c("n_cavity_floor", "n_gamma_floor", "n_denom_fix", "n_nonfinite", "n_vz_floor", "n_vlam_floor", "n_gamma_clip")
  }

  # Safeguard events that deserve a warning. For structured EP the w-site is legitimately inactive when every u_i = 0
  # (kappa = 0: no likelihood information on w, flat cavity); those are counted separately in n_w_inactive and not here.
  n_floor <- if (method == "gg") fit$n_cavity_floor + fit$n_gamma_floor + fit$n_denom_fix + fit$n_nonfinite + fit$n_vz_floor + fit$n_vlam_floor + fit$n_gamma_clip
             else fit$n_skipped_w + fit$n_quad_disagree + fit$n_quad_fallback + fit$n_w_var_floor + fit$n_probit_var_floor
  if (warn) {
    if (!isTRUE(fit$converged)) {
      why <- if (isTRUE(fit$converged_delta) && fit$n_skipped_last_sweep > 0)
        sprintf("the tolerance was met but %d update(s) were skipped in the last sweep, so those sites were not updated", fit$n_skipped_last_sweep)
      else if (isTRUE(fit$converged_delta) && !isTRUE(fit$converged_logP))
        sprintf("the site tolerance was met but the log probability still changed by %.2e in the last sweep (tol_logP %.1e)", fit$last_dlogP, tol_logP)
      else sprintf("last max change %.2e, tol %.1e, %s", fit$last_delta, tol, tol_type)
      warning(sprintf("EP did not converge in %d sweeps (%s); interpret with care.", fit$sweeps, why), call. = FALSE)
    }
    if (!is.finite(fit$log_Z_EP))
      warning("the EP approximation of the log probability is not finite; the result is not reliable.", call. = FALSE)
    if (fit$n_skipped > 0 || n_floor > 0)
      warning(sprintf("numerical safeguards were triggered (%d likelihood-site updates skipped, %d prior/floor/quadrature events); see $diagnostics.",
                      fit$n_skipped, n_floor), call. = FALSE)
  }

  time <- c(total = fit$time_total, setup = fit$time_setup, iterations = fit$time_loop)
  tr <- if (trace) data.frame(sweep = seq_along(fit$trace_delta), delta = fit$trace_delta,
                              log_prob = fit$trace_log_prob, elapsed = fit$trace_time) else NULL

  structure(
    list(log_prob = fit$log_Z_EP, prob = exp(fit$log_Z_EP),
         converged = fit$converged, converged_delta = fit$converged_delta, converged_logP = fit$converged_logP, sweeps = fit$sweeps,
         last_delta = fit$last_delta, last_dlogP = fit$last_dlogP,
         n_skipped_last_sweep = fit$n_skipped_last_sweep,
         eps_star = fit$eps_star, n_skipped = fit$n_skipped, time = time, trace = tr,
         method = method, tol_type = tol_type, diagnostics = fit[diag_names],
         version = as.character(utils::packageVersion("epmvt")),
         settings = list(method = method, eps_frac = eps_frac, damping = damping, max_sweeps = as.integer(max_sweeps), tol = tol,
                         tol_type = tol_type, tol_logP = tol_logP, rank_one = rank_one, fd_eps = fd_eps, use_eigen = use_eigen, w_site_method = w_site_method,
                         update_w_site_first = update_w_site_first, min_cavity_precision = min_cavity_precision, min_denom = min_denom),
         fit = fit),
    class = "epmvt")
}

#' @export
print.epmvt <- function(x, digits = 6, ...) {
  cat("EP approximation of a multivariate Student-t probability\n")
  cat("  method   :", x$method, "\n")
  cat("  log prob :", format(x$log_prob, digits = digits), "\n")
  cat("  prob     :", format(x$prob, digits = digits), "\n")
  cat("  converged:", x$converged, "(", x$sweeps, "sweeps, last max change",
      format(x$last_delta, digits = 3), ",", x$tol_type, ")\n")
  cat("  time (s) :", format(x$time[["total"]], digits = 3), "total,",
      format(x$time[["iterations"]], digits = 3), "in the EP sweeps\n")
  if (x$n_skipped > 0)
    cat("  note     :", x$n_skipped, "likelihood site update(s) were skipped\n")
  invisible(x)
}

# a single finite positive number (an integer if integer_valued)
validate_scalar <- function(x, name, integer_valued = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) stop(name, " must be a single finite positive number.")
  if (integer_valued && x != round(x)) stop(name, " must be a positive integer.")
  invisible(TRUE)
}

validate_inputs <- function(Sigma, u, df, eps_frac, damping) {
  if (!is.matrix(Sigma) || !is.numeric(Sigma)) stop("Sigma must be a numeric matrix.")
  if (!is.numeric(u)) stop("u must be numeric.")
  for (a in list(list(df, "df"), list(eps_frac, "eps_frac"), list(damping, "damping")))
    if (!is.numeric(a[[1]]) || length(a[[1]]) != 1L) stop(a[[2]], " must be a single number.")
  if (nrow(Sigma) != ncol(Sigma)) stop("Sigma must be square.")
  if (length(u) != nrow(Sigma)) stop("length(u) must equal nrow(Sigma).")
  if (!all(is.finite(Sigma)) || !all(is.finite(u))) stop("Sigma and u must be finite.")
  if (max(abs(Sigma - t(Sigma))) > 1e-8 * max(1, max(abs(Sigma)))) stop("Sigma must be symmetric.")
  if (!is.finite(df) || df <= 0) stop("df must be positive.")
  if (!is.finite(eps_frac) || eps_frac <= 0 || eps_frac >= 1) stop("eps_frac must be in (0,1).")
  if (!is.finite(damping) || damping <= 0 || damping > 1) stop("damping must be in (0,1].")
  invisible(TRUE)
}

#' One-row summary of the run statistics
#'
#' Collects the statistics of one or more \code{pmvt_ep()} runs in a data frame,
#' convenient to stack over a simulation study.
#'
#' @param x An object of class \code{"epmvt"}, or a list of them.
#' @return A data frame with columns \code{method}, \code{log_prob}, \code{converged},
#'   \code{sweeps}, \code{last_delta}, \code{tol_type}, \code{time_total},
#'   \code{time_setup}, \code{time_iterations}, \code{n_skipped} and \code{eps_star}.
#' @examples
#' S <- matrix(0.5, 10, 10); diag(S) <- 1
#' epmvt_stats(pmvt_ep(S, rep(0, 10), 5))
#' @export
epmvt_stats <- function(x) {
  if (!inherits(x, "epmvt")) return(do.call(rbind, lapply(x, epmvt_stats)))
  data.frame(method = x$method, log_prob = x$log_prob, converged = x$converged, converged_delta = x$converged_delta,
             n_skipped_last_sweep = x$n_skipped_last_sweep,
             sweeps = x$sweeps, last_delta = x$last_delta, tol_type = x$tol_type,
             time_total = x$time[["total"]], time_setup = x$time[["setup"]],
             time_iterations = x$time[["iterations"]], n_skipped = x$n_skipped,
             eps_star = x$eps_star, row.names = NULL)
}
