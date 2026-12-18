# ============================================================
# Structured joint EP for multivariate Student-t rectangular CDFs
# via the dual probit representation, with an exact EP site for
# w = sqrt(lambda).
#
# Target:
#   Pr(T <= u), T ~ t_df(0, Sigma), componentwise.
#
# Dual representation:
#   Z = int int N(beta;0,Omega) p_w(w)
#           prod_i Phi(x_i^T beta + kappa_i w) dw d beta,
#   w = sqrt(lambda), lambda ~ Gamma(df/2, df/2), w > 0.
#
# Approximation:
#   q(theta) = N(theta; mean, V), theta = (beta, w), full covariance.
#   The probit likelihood sites are rank-one Gaussian sites.
#   The exact non-Gaussian prior p_w(w) is represented by a separate
#   one-dimensional EP site, updated by deterministic quadrature.
#
# No Monte Carlo sampling is used.
# ============================================================

# ----------------------------
# Input checks
# ----------------------------
validate_inputs <- function(Sigma, u, df, eps_frac, damping) {
  if (!is.matrix(Sigma)) stop("Sigma must be a matrix.")
  if (nrow(Sigma) != ncol(Sigma)) stop("Sigma must be square.")
  if (length(u) != nrow(Sigma)) stop("length(u) must equal nrow(Sigma).")
  if (!all(is.finite(Sigma)) || !all(is.finite(u))) stop("Sigma and u must be finite.")
  if (max(abs(Sigma - t(Sigma))) > 1e-8 * max(1, max(abs(Sigma)))) {
    stop("Sigma must be symmetric.")
  }
  if (!is.finite(df) || df <= 0) stop("df must be positive.")
  if (!is.finite(eps_frac) || eps_frac <= 0 || eps_frac >= 1) {
    stop("eps_frac must be in (0,1).")
  }
  if (!is.finite(damping) || damping <= 0 || damping > 1) {
    stop("damping must be in (0,1].")
  }
  invisible(TRUE)
}

# ----------------------------
# Dual Cholesky construction
# ----------------------------
build_dual_chol <- function(Sigma, u, eps_frac = 0.5, use_eigen = TRUE) {
  m <- length(u)
  if (use_eigen) {
    ev <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
    lam_min <- min(ev)
    if (!is.finite(lam_min) || lam_min <= 0) stop("Sigma must be positive definite.")
    eps_star <- eps_frac * lam_min
    P <- t(chol(Sigma - eps_star * diag(m)))
  } else {
    # This is only a starting value, not a lower bound on lambda_min(Sigma).
    eps_star <- eps_frac * min(diag(Sigma))
    P <- NULL
    while (is.null(P)) {
      if (eps_star <= .Machine$double.eps * max(1, norm(Sigma, "F"))) {
        stop("Could not find valid eps_star; Sigma may not be positive definite.")
      }
      P <- tryCatch(
        t(chol(Sigma - eps_star * diag(m))),
        error = function(e) {
          eps_star <<- eps_star / 2
          NULL
        }
      )
    }
  }
  list(
    eps_star = eps_star,
    P = P,
    Omega_diag = 1 / eps_star,
    kappa = as.numeric(u / sqrt(eps_star))
  )
}

# ----------------------------
# Stable scalar helpers
# ----------------------------
log_Psi <- function(eta, tau) {
  # Integral over z in R of exp(eta*z - 0.5*tau*z^2) dz.
  if (!is.finite(tau) || tau <= 0 || !is.finite(eta)) return(-Inf)
  0.5 * (log(2 * pi) - log(tau)) + 0.5 * eta^2 / tau
}

normal_ratio <- function(x) {
  # phi(x) / Phi(x), computed on the log scale.
  lr <- stats::dnorm(x, log = TRUE) - stats::pnorm(x, log.p = TRUE)
  if (!is.finite(lr)) {
    if (x < 0) return(abs(x) + 1 / max(abs(x), 1))
    return(0)
  }
  exp(lr)
}

sqrt_gamma_moments <- function(a, b) {
  # lambda ~ Gamma(a,b), w=sqrt(lambda).
  Ew <- exp(lgamma(a + 0.5) - lgamma(a) - 0.5 * log(b))
  Ew2 <- a / b
  Vw <- Ew2 - Ew^2
  if (!is.finite(Vw) || Vw <= 0) Vw <- max(Ew2 * 1e-10, 1e-12)
  list(mean = Ew, var = Vw)
}

# ----------------------------
# Probit tilted moments
# ----------------------------
probit_tilt_moments <- function(mc, vc) {
  # z ~ N(mc, vc), tilted by Phi(z).
  if (!is.finite(mc) || !is.finite(vc) || vc <= 0) {
    stop("Invalid probit cavity moments.")
  }
  cval <- sqrt(1 + vc)
  alpha <- mc / cval
  logZ <- stats::pnorm(alpha, log.p = TRUE)
  R <- normal_ratio(alpha)
  d1 <- R / cval
  d2 <- -R * (alpha + R) / (cval^2)
  mean_z <- mc + vc * d1
  var_z <- vc + vc^2 * d2
  if (!is.finite(var_z) || var_z <= 1e-14) var_z <- 1e-14
  list(logZ = logZ, mean = mean_z, var = var_z)
}

# ----------------------------
# Exact p_w(w), w=sqrt(lambda), lambda~Gamma(df/2,df/2)
# ----------------------------
log_pw <- function(w, df) {
  # p_w(w) = 2 b^a / Gamma(a) w^(2a-1) exp(-b w^2), w>0.
  a <- df / 2
  b <- df / 2
  out <- rep(-Inf, length(w))
  ok <- is.finite(w) & (w > 0)
  out[ok] <- log(2) + a * log(b) - lgamma(a) +
    (2 * a - 1) * log(w[ok]) - b * w[ok]^2
  out
}

w_tilt_moments_logw <- function(mc, vc, df,
                                rel.tol = 1e-10,
                                subdivisions = 200L) {
  # Fallback method: cavity w ~ N(mc,vc), tilted by exact p_w(w).
  # Computes I_k = int_0^Inf w^k N(w;mc,vc) p_w(w) dw for k=0,1,2.
  # Uses r=log(w), so dw=exp(r)dr.
  if (!is.finite(mc) || !is.finite(vc) || vc <= 0) {
    stop("Invalid w-prior cavity moments.")
  }
  sdv <- sqrt(vc)
  a0 <- df / 2
  b0 <- df / 2
  scale_w <- max(1, abs(mc), sdv, sqrt(a0 / b0), 1 / sqrt(b0))
  lower <- -40
  upper <- max(40, log(scale_w + 30 * sdv + 30 / sqrt(b0) + 10))
  upper <- min(60, upper)

  log_base_r <- function(r) {
    w <- exp(r)
    stats::dnorm(w, mean = mc, sd = sdv, log = TRUE) + log_pw(w, df) + r
  }

  opt <- tryCatch(
    stats::optimize(function(rr) -log_base_r(rr), interval = c(lower, upper)),
    error = function(e) NULL
  )
  shift <- if (is.null(opt)) log_base_r(log(max(1e-8, abs(mc)))) else -opt$objective
  if (!is.finite(shift)) shift <- 0

  log_integral_k <- function(k) {
    f <- function(r) {
      val <- exp(k * r + log_base_r(r) - shift)
      val[!is.finite(val)] <- 0
      val
    }
    integ <- tryCatch(
      stats::integrate(
        f, lower = lower, upper = upper,
        rel.tol = rel.tol, subdivisions = subdivisions, stop.on.error = FALSE
      ),
      error = function(e) NULL
    )
    if (is.null(integ) || !is.finite(integ$value) || integ$value <= 0) {
      return(-Inf)
    }
    log(integ$value) + shift
  }

  logI0 <- log_integral_k(0)
  logI1 <- log_integral_k(1)
  logI2 <- log_integral_k(2)
  if (!is.finite(logI0) || !is.finite(logI1) || !is.finite(logI2)) {
    stop("w-prior log-w quadrature failed.")
  }

  mean_w <- exp(logI1 - logI0)
  second_w <- exp(logI2 - logI0)
  var_w <- second_w - mean_w^2
  if (!is.finite(var_w) || var_w <= 1e-14) var_w <- 1e-14
  list(logZ = logI0, mean = mean_w, var = var_w,
       method = "logw", lower = lower, upper = upper)
}

w_tilt_moments_stable <- function(mc, vc, df,
                                  rel.tol = 1e-10,
                                  abs.tol = 1e-12,
                                  subdivisions = 200L) {
  # Stable direct-w computation after completing the square.
  # Original target:
  #   J_k = int_0^Inf w^k N(w;mc,vc) p_w(w) dw, k=0,1,2.
  # We write
  #   N(w;mc,vc) p_w(w) = C w^(df-1)
  #      exp{-(w-mu_star)^2/(2 sig2_star)},  w>0,
  # and integrate the bounded, shifted kernel on the original w-scale.
  if (!is.finite(mc) || !is.finite(vc) || vc <= 0 ||
      !is.finite(df) || df <= 0) {
    stop("Invalid w-prior cavity moments.")
  }

  nu <- df
  sig2_star <- vc / (1 + nu * vc)
  sig_star <- sqrt(sig2_star)
  mu_star <- mc / (1 + nu * vc)

  logI <- function(k) {
    power <- k + nu - 1

    ell <- function(w) {
      out <- rep(-Inf, length(w))
      ok <- is.finite(w) & (w > 0)
      out[ok] <- power * log(w[ok]) -
        0.5 * ((w[ok] - mu_star) / sig_star)^2
      out
    }

    # Mode of power*log(w) - (w-mu_star)^2/(2 sig2_star) on w>0.
    # If power <= 0, the mode is at the boundary for power < 0, so use a
    # small positive point for scaling; this can occur only when df < 1 and k=0.
    if (power > 0) {
      mode <- 0.5 * (mu_star + sqrt(mu_star^2 + 4 * power * sig2_star))
    } else {
      mode <- max(mu_star, sig_star * 1e-8, .Machine$double.xmin)
    }
    M <- ell(mode)
    if (!is.finite(M)) M <- 0

    f <- function(w) {
      val <- exp(ell(w) - M)
      val[!is.finite(val)] <- 0
      val
    }

    integ <- tryCatch(
      stats::integrate(
        f, lower = 0, upper = Inf,
        rel.tol = rel.tol, abs.tol = abs.tol,
        subdivisions = subdivisions, stop.on.error = FALSE
      ),
      error = function(e) NULL
    )
    if (is.null(integ) || !is.finite(integ$value) || integ$value <= 0) {
      stop("stable direct-w quadrature failed")
    }
    M + log(integ$value)
  }

  logI0 <- logI(0)
  logI1 <- logI(1)
  logI2 <- logI(2)
  if (!is.finite(logI0) || !is.finite(logI1) || !is.finite(logI2)) {
    stop("stable direct-w quadrature failed.")
  }

  mean_w <- exp(logI1 - logI0)
  second_w <- exp(logI2 - logI0)
  var_w <- second_w - mean_w^2
  if (!is.finite(mean_w) || !is.finite(second_w) || !is.finite(var_w) ||
      mean_w <= 0 || var_w <= 0) {
    stop("Invalid stable w-site moments.")
  }
  if (var_w <= 1e-14) var_w <- 1e-14

  # Constant in J_0 = C * I_0.
  logC <- log(2) +
    (nu / 2) * log(nu / 2) -
    lgamma(nu / 2) -
    0.5 * log(2 * pi * vc) -
    nu * mc^2 / (2 * (1 + nu * vc))

  list(logZ = logC + logI0, mean = mean_w, var = var_w,
       method = "stable_direct_w", mu_star = mu_star, sig2_star = sig2_star)
}

w_tilt_moments <- function(mc, vc, df,
                           rel.tol = 1e-10,
                           abs.tol = 1e-12,
                           subdivisions = 200L,
                           method = c("stable_direct_w", "logw", "auto")) {
  method <- match.arg(method)

  if (method == "stable_direct_w") {
    return(w_tilt_moments_stable(mc, vc, df, rel.tol, abs.tol, subdivisions))
  }
  if (method == "logw") {
    return(w_tilt_moments_logw(mc, vc, df, rel.tol, subdivisions))
  }

  # auto: use completed-square direct-w as primary and log-w as fallback.
  out <- tryCatch(
    w_tilt_moments_stable(mc, vc, df, rel.tol, abs.tol, subdivisions),
    error = function(e) NULL
  )
  if (!is.null(out)) return(out)
  w_tilt_moments_logw(mc, vc, df, rel.tol, subdivisions)
}

# ----------------------------
# Main algorithm
# ----------------------------
ep_tmvt_dual_structured_wsite_stable <- function(Sigma, u, df,
                                          w_site_method = c("auto", "stable_direct_w", "logw"),
                                          eps_frac = 0.5,
                                          use_eigen = TRUE,
                                          max_sweeps = 80,
                                          damping = 0.5,
                                          tol = 1e-6,
                                          min_cavity_precision = 1e-12,
                                          min_denom = 1e-10,
                                          update_w_site_first = FALSE,
                                          verbose = FALSE) {
  w_site_method <- match.arg(w_site_method)
  validate_inputs(Sigma, u, df, eps_frac, damping)
  m <- length(u)
  p <- m + 1
  dual <- build_dual_chol(Sigma, u, eps_frac = eps_frac, use_eigen = use_eigen)

  P <- dual$P
  kappa <- dual$kappa
  Omega_diag <- dual$Omega_diag
  eps_star <- dual$eps_star

  # Base measure: normalized beta prior times flat Lebesgue measure for w.
  # beta prior covariance is Omega = Omega_diag * I_m.
  # All w-prior information is represented by a dedicated EP site.
  Q0_diag <- c(rep(1 / Omega_diag, m), 0) # beta precision = eps_star, w flat.
  logdet_Omega <- m * log(Omega_diag)

  # Initialize the w-prior site by matching moments of the exact p_w(w).
  wm <- sqrt_gamma_moments(df / 2, df / 2)
  tau_w <- 1 / wm$var
  eta_w <- wm$mean / wm$var
  log_Zw <- log_Psi(eta_w, tau_w) # flat cavity, exact p_w normalizer is 1.

  # Likelihood site parameters.
  tau <- rep(0, m)
  eta <- rep(0, m)
  log_Zi <- rep(0, m)

  # Global Gaussian natural parameters.
  Q_diag_init <- Q0_diag
  Q_diag_init[p] <- tau_w
  r <- rep(0, p)
  r[p] <- eta_w

  Q <- diag(Q_diag_init, p)
  V <- diag(1 / Q_diag_init, p)
  mean <- as.numeric(V %*% r)
  log_det_V <- sum(log(diag(V)))

  get_ai <- function(i) c(P[i, ], kappa[i])
  e_w <- c(rep(0, m), 1)

  # Rank-one damped site update. Mutates local variables in parent via return list.
  apply_rank_one_update <- function(direction, old_tau, old_eta, old_logZ,
                                    raw_tau, raw_eta, raw_logZ,
                                    V, mean, r, log_det_V,
                                    damping, min_denom) {
    v_dir <- as.numeric(V %*% direction)
    var_dir <- sum(direction * v_dir)
    mean_dir <- sum(direction * mean)
    if (!is.finite(var_dir) || var_dir <= 0) return(NULL)

    local_damp <- damping
    accepted <- FALSE
    prop <- NULL
    while (local_damp > 1e-8 && !accepted) {
      new_tau <- (1 - local_damp) * old_tau + local_damp * raw_tau
      new_eta <- (1 - local_damp) * old_eta + local_damp * raw_eta
      new_logZ <- (1 - local_damp) * old_logZ + local_damp * raw_logZ
      Delta_tau <- new_tau - old_tau
      Delta_eta <- new_eta - old_eta
      denom <- 1 + Delta_tau * var_dir
      if (is.finite(denom) && denom > min_denom && is.finite(new_logZ)) {
        accepted <- TRUE
        V_new <- V - (Delta_tau / denom) * tcrossprod(v_dir)
        mean_new <- mean + v_dir *
          (Delta_eta - (Delta_tau / denom) * (mean_dir + Delta_eta * var_dir))
        r_new <- r + Delta_eta * direction
        log_det_V_new <- log_det_V - log(denom)
        prop <- list(
          tau = new_tau, eta = new_eta, logZ = new_logZ,
          V = V_new, mean = as.numeric(mean_new), r = r_new,
          log_det_V = log_det_V_new,
          max_delta = max(abs(Delta_tau), abs(Delta_eta)),
          damping_used = local_damp
        )
      } else {
        local_damp <- local_damp / 2
      }
    }
    prop
  }

  update_w_site_once <- function(V, mean, r, log_det_V, tau_w, eta_w, log_Zw) {
    # Current marginal for w.
    var_w_q <- V[p, p]
    mean_w_q <- mean[p]
    if (!is.finite(var_w_q) || var_w_q <= 0) return(NULL)

    tau_cav <- 1 / var_w_q - tau_w
    eta_cav <- mean_w_q / var_w_q - eta_w
    if (!is.finite(tau_cav) || tau_cav <= min_cavity_precision) {
      return(NULL)
    }
    vc <- 1 / tau_cav
    mc <- eta_cav / tau_cav

    tm <- tryCatch(
      w_tilt_moments(mc, vc, df, method = w_site_method),
      error = function(e) NULL
    )
    if (is.null(tm)) return(NULL)

    raw_tau <- 1 / tm$var - tau_cav
    raw_eta <- tm$mean / tm$var - eta_cav
    if (!is.finite(raw_tau) || !is.finite(raw_eta)) return(NULL)

    log_barZ_raw <- log_Psi(eta_cav + raw_eta, tau_cav + raw_tau) -
      log_Psi(eta_cav, tau_cav)
    raw_logZ <- log_barZ_raw - tm$logZ
    if (!is.finite(raw_logZ)) return(NULL)

    apply_rank_one_update(
      direction = e_w,
      old_tau = tau_w, old_eta = eta_w, old_logZ = log_Zw,
      raw_tau = raw_tau, raw_eta = raw_eta, raw_logZ = raw_logZ,
      V = V, mean = mean, r = r, log_det_V = log_det_V,
      damping = damping, min_denom = min_denom
    )
  }

  converged <- FALSE
  sweeps_done <- 0
  min_damping_used <- 1

  for (sweep in seq_len(max_sweeps)) {
    max_delta <- 0

    if (update_w_site_first) {
      upd_w <- update_w_site_once(V, mean, r, log_det_V, tau_w, eta_w, log_Zw)
      if (!is.null(upd_w)) {
        tau_w <- upd_w$tau; eta_w <- upd_w$eta; log_Zw <- upd_w$logZ
        V <- upd_w$V; mean <- upd_w$mean; r <- upd_w$r; log_det_V <- upd_w$log_det_V
        max_delta <- max(max_delta, upd_w$max_delta)
        min_damping_used <- min(min_damping_used, upd_w$damping_used)
      }
    }

    for (i in seq_len(m)) {
      a_i <- get_ai(i)
      v_i <- as.numeric(V %*% a_i)
      vz <- sum(a_i * v_i)
      mz <- sum(a_i * mean)
      if (!is.finite(vz) || vz <= 0) next

      tau_cav <- 1 / vz - tau[i]
      eta_cav <- mz / vz - eta[i]
      if (!is.finite(tau_cav) || tau_cav <= min_cavity_precision) next
      vc <- 1 / tau_cav
      mc <- eta_cav / tau_cav

      tm <- tryCatch(probit_tilt_moments(mc, vc), error = function(e) NULL)
      if (is.null(tm)) next

      raw_tau <- 1 / tm$var - tau_cav
      raw_eta <- tm$mean / tm$var - eta_cav
      if (!is.finite(raw_tau) || !is.finite(raw_eta)) next

      log_barZ_raw <- log_Psi(eta_cav + raw_eta, tau_cav + raw_tau) -
        log_Psi(eta_cav, tau_cav)
      raw_logZ <- log_barZ_raw - tm$logZ
      if (!is.finite(raw_logZ)) next

      upd <- apply_rank_one_update(
        direction = a_i,
        old_tau = tau[i], old_eta = eta[i], old_logZ = log_Zi[i],
        raw_tau = raw_tau, raw_eta = raw_eta, raw_logZ = raw_logZ,
        V = V, mean = mean, r = r, log_det_V = log_det_V,
        damping = damping, min_denom = min_denom
      )
      if (is.null(upd)) next

      tau[i] <- upd$tau
      eta[i] <- upd$eta
      log_Zi[i] <- upd$logZ
      V <- upd$V
      mean <- upd$mean
      r <- upd$r
      log_det_V <- upd$log_det_V
      max_delta <- max(max_delta, upd$max_delta)
      min_damping_used <- min(min_damping_used, upd$damping_used)
    }

    if (!update_w_site_first) {
      upd_w <- update_w_site_once(V, mean, r, log_det_V, tau_w, eta_w, log_Zw)
      if (!is.null(upd_w)) {
        tau_w <- upd_w$tau; eta_w <- upd_w$eta; log_Zw <- upd_w$logZ
        V <- upd_w$V; mean <- upd_w$mean; r <- upd_w$r; log_det_V <- upd_w$log_det_V
        max_delta <- max(max_delta, upd_w$max_delta)
        min_damping_used <- min(min_damping_used, upd_w$damping_used)
      }
    }

    # Control roundoff drift.
    V <- 0.5 * (V + t(V))
    sweeps_done <- sweep
    if (verbose) {
      cat(sprintf(
        "sweep %d: max|Delta_site| = %.3e, w_mean = %.6g, w_var = %.6g\n",
        sweep, max_delta, mean[p], V[p, p]
      ))
    }
    if (max_delta < tol) {
      converged <- TRUE
      break
    }
  }

  # Global unnormalized Gaussian integral:
  # Z_q = int N(beta;0,Omega) exp(sum sites) d beta dw.
  # Since w has flat base measure, dimension p=m+1 gives one extra 0.5*log(2*pi).
  log_Zq <- 0.5 * log(2 * pi) - 0.5 * logdet_Omega +
    0.5 * log_det_V + 0.5 * sum(r * mean)

  log_Z_EP <- log_Zq - sum(log_Zi) - log_Zw

  # Bound only for probability scale; log_Z_EP itself is the primary output.
  Z_EP <- exp(log_Z_EP)

  list(
    log_Z_EP = log_Z_EP,
    Z_EP = Z_EP,
    mean = mean,
    V = V,
    beta_mean = mean[seq_len(m)],
    w_mean = mean[p],
    w_var = V[p, p],
    tau = tau,
    eta = eta,
    tau_w = tau_w,
    eta_w = eta_w,
    log_Zi = log_Zi,
    log_Zw = log_Zw,
    log_Zq = log_Zq,
    eps_star = eps_star,
    sweeps = sweeps_done,
    converged = converged,
    min_damping_used = min_damping_used,
    method = "structured_joint_gaussian_EP_with_exact_sqrt_gamma_w_site",
    note = paste(
      "Full Gaussian approximation over theta=(beta,w),",
      "closed-form probit site updates, exact square-root-Gamma prior site",
      "updated by one-dimensional deterministic quadrature."
    )
  )
}

# ----------------------------
# Optional local smoke test.
# ----------------------------
if (sys.nframe() == 0) {
  set.seed(1)
  m <- 8
  rho <- 0.4
  Sigma <- outer(seq_len(m), seq_len(m), function(i, j) rho^abs(i - j))
  u <- rep(0.5, m)
  df <- 5

  fit <- ep_tmvt_dual_structured_wsite(
    Sigma = Sigma, u = u, df = df,
    max_sweeps = 60, damping = 0.5, tol = 1e-7,
    verbose = TRUE
  )
  print(fit$log_Z_EP)
  print(fit$converged)

  if (requireNamespace("mvtnorm", quietly = TRUE)) {
    ref <- mvtnorm::pmvt(
      lower = rep(-Inf, m), upper = u, df = df, sigma = Sigma,
      algorithm = mvtnorm::GenzBretz(maxpts = 1e5, abseps = 1e-8)
    )
    print(log(as.numeric(ref)))
  }
}
