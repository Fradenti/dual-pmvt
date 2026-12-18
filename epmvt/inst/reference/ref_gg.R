# ============================================================
# Sequential EP for multivariate t CDF via the dual probit model.
#
# Target:  Pr(T <= u),  T ~ t_nu(0, Sigma),  inequality componentwise.
#
# Key ingredients (see manuscript for details):
#  (1) Gaussian duality: Phi_m(u; Sigma) is the marginal likelihood of a
#      Bayesian probit model (Fasano and Denti, 2025; Proposition 1).
#  (2) Scale-mixture representation: T | lambda ~ N(0, Sigma/lambda),
#      lambda ~ Ga(nu/2, nu/2).
#  (3) Tilted normalizer G_i(m, alpha) equals a noncentral-t CDF
#      (Proposition 2), avoiding any inner numerical quadrature.
#  (4) lambda-moments follow from shape-shift ratios of G_i (Proposition 3,
#      eqs. 33-34), avoiding the need to compute E[log lambda].
#  (5) z_i-moments follow from central finite differences of log G_i
#      w.r.t. the cavity mean (eqs. 26, 29-31).
#  (6) Sequential EP with rank-1 Sherman-Morrison updates (Section 6.1).
#
# Notation follows the manuscript throughout:
#  u             upper integration limits (m-vector)
#  eps_star      epsilon^* in (0, lambda_min(Sigma)), controls dual decomposition
#  P             lower-triangular Cholesky factor of Sigma_tilde = Sigma - eps_star*I
#  x_i           i-th row of P  (design vector for site i, Proposition 1)
#  Omega         (1/eps_star)*I  (prior covariance for beta)
#  kappa_i       u_i / sqrt(eps_star)  (Proposition 1)
#  tau_i, eta_i  Gaussian site natural parameters (precision, precision*mean)
#  rho_i, zeta_i Gamma site natural parameters (shape-1, rate); Section 4.1
#  Gamma         global posterior covariance of beta,  Gamma = Q^{-1}
#  mu            global posterior mean of beta,  mu = Gamma * r
#  r             natural mean parameter  r = sum_i eta_i * x_i
#  a, b          global Gamma shape and rate; a = nu/2 + sum rho_i, b = nu/2 + sum zeta_i
#  G_i(m,alpha)  two-argument tilted normalizer (eq. 24)
#  log_det_Gam   log|Gamma|, maintained incrementally via matrix determinant lemma
#  log_Zhi_i     log G_i(m_i^c, a_{-i}) = log tilted normalizer at cavity values
#  log_Zi        log Z_i, site-normalizer contribution to log Z_EP  (eq. 17)
# ============================================================


# ----------------------------
# Dual construction (Cholesky-based, Proposition 1)
# ----------------------------
# Returns eps_star, P (lower-triangular Cholesky of Sigma - eps_star*I),
# Omega_diag (scalar 1/eps_star), and kappa (m-vector).
#
# eps_star = eps_frac * lambda_min(Sigma).  When use_eigen = TRUE (default),
# lambda_min is computed exactly via eigen(), which costs O(m^3) -- the same
# order as the Cholesky below, so it does not change the asymptotic cost of
# the preprocessing phase.  When use_eigen = FALSE, lambda_min is replaced by
# the O(m) lower bound min(diag(Sigma)), with adaptive halving of eps_frac if
# the resulting Sigma_tilde fails to be positive definite; this avoids the
# eigen() call at the price of a potentially smaller eps_star.
#
# kappa_i = x_i^T xi_0 = u_i / sqrt(eps_star)  (Proposition 1): since
# x_i = P[i,] and xi_0 = P^{-1} u / sqrt(eps_star), we have
# x_i^T xi_0 = e_i^T P P^{-1} u / sqrt(eps_star) = u_i / sqrt(eps_star).
# No triangular solve is therefore needed to compute kappa.
build_dual_chol <- function(Sigma, u, eps_frac = 0.5, use_eigen = TRUE) {
  m <- length(u)
  
  if (use_eigen) {
    lam_min  <- min(eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values)
    eps_star <- eps_frac * lam_min
    if (eps_star <= 0)
      stop("Sigma must be positive definite.")
    P <- t(chol(Sigma - eps_star * diag(m)))   # lower-triangular: Sigma_tilde = P P^T
  } else {
    eps_star <- eps_frac * min(diag(Sigma)) 
    P <- NULL
    while (is.null(P)) {
      if (eps_star <= .Machine$double.eps * norm(Sigma, "F"))
        stop("Could not find a valid eps_star: Sigma may not be positive definite.")
      P <- tryCatch(
        t(chol(Sigma - eps_star * diag(m))),
        error = function(e) { eps_star <<- eps_star / 2; NULL }
      )
    }
  }
  
  list(
    eps_star   = eps_star,
    P          = P,
    Omega_diag = 1 / eps_star,       # scalar diagonal of Omega = (1/eps_star)*I
    kappa      = u / sqrt(eps_star)  # kappa_i = u_i / sqrt(eps_star),  O(m)
  )
}

# ----------------------------
# log G_i(m, alpha)  (eq. 24)
# ----------------------------
# G_i(m, alpha) = F_nct(t0; 2*alpha, ncp),  where (Proposition 2)
#   t0  = (kappa_i / sqrt(1 + s2_mi)) * sqrt(alpha / b_mi)
#   ncp = -m / sqrt(1 + s2_mi)
# s2_mi and b_mi are the remaining cavity parameters held fixed.
log_Gi <- function(m, alpha, b_mi, s2_mi, kappa_i) {
  c_i <- sqrt(1 + s2_mi)
  stats::pt(
    (kappa_i / c_i) * sqrt(alpha / b_mi),
    df         = 2 * alpha,
    ncp        = -m / c_i,
    lower.tail = TRUE,
    log.p      = TRUE
  )
}

# ----------------------------
# Tilted moments of lambda  (Proposition 3, eqs. 33-34)
# ----------------------------
# E_{h_i}[lambda^r] = Gamma(a_{-i}+r)/Gamma(a_{-i}) * b_{-i}^{-r}
#                     * G_i(m_i^c, a_{-i}+r) / G_i(m_i^c, a_{-i})
# Returns mu_tilde_lam, v_tilde_lam, and log G_i(m_mi, a_mi) for reuse
# in the evidence step (avoiding a redundant log_Gi call).
tilde_lambda_moments <- function(a_mi, b_mi, m_mi, s2_mi, kappa_i) {
  log_Gi0 <- log_Gi(m_mi, a_mi,     b_mi, s2_mi, kappa_i)
  log_Gi1 <- log_Gi(m_mi, a_mi + 1, b_mi, s2_mi, kappa_i)
  log_Gi2 <- log_Gi(m_mi, a_mi + 2, b_mi, s2_mi, kappa_i)
  
  E_lam  <- (a_mi / b_mi)                * exp(log_Gi1 - log_Gi0)  # eq. 33
  E_lam2 <- (a_mi * (a_mi + 1) / b_mi^2) * exp(log_Gi2 - log_Gi0)  # eq. 34
  
  list(
    mu_tilde_lam = E_lam,
    v_tilde_lam  = max(E_lam2 - E_lam^2, 1e-14),
    log_Gi0      = log_Gi0
  )
}

# ----------------------------
# Tilted moments of z_i  (eqs. 26, 29; finite differences eqs. 30-31)
# ----------------------------
# psi_i(m) = log G_i(m, a_{-i}),  viewed as a function of the cavity mean m.
# E_{h_i}[z_i]   = m_i^c + s_i^{2,c} * psi_i'(m_i^c)           (eq. 26)
# Var_{h_i}(z_i) = s_i^{2,c} + (s_i^{2,c})^2 * psi_i''(m_i^c)  (eq. 29)
# Both derivatives approximated by central finite differences (eqs. 30-31).
tilde_z_moments_fd <- function(a_mi, b_mi, m_mi, s2_mi, kappa_i, fd_eps = 1e-4) {
  h <- fd_eps * max(1, abs(m_mi), sqrt(s2_mi))    # adaptive step size (eq. 31)
  
  log_Gi0 <- log_Gi(m_mi,     a_mi, b_mi, s2_mi, kappa_i)
  log_Gip <- log_Gi(m_mi + h, a_mi, b_mi, s2_mi, kappa_i)
  log_Gim <- log_Gi(m_mi - h, a_mi, b_mi, s2_mi, kappa_i)
  
  psi_prime  <- (log_Gip - log_Gim) / (2 * h)            # eq. 30
  psi_prime2 <- (log_Gip - 2 * log_Gi0 + log_Gim) / h^2  # eq. 31
  
  v_tilde_z <- s2_mi + s2_mi^2 * psi_prime2
  if (!is.finite(v_tilde_z) || v_tilde_z < 1e-14) v_tilde_z <- 1e-14
  
  list(
    mu_tilde_z = m_mi + s2_mi * psi_prime,  # eq. 26
    v_tilde_z  = v_tilde_z,                 # eq. 29
    log_Gi0    = log_Gi0
  )
}

# ----------------------------
# log Psi(eta, tau)  (eq. 16, Gaussian part of log barZ_i)
# ----------------------------
# log integral exp(eta*z - (tau/2)*z^2) dz
#   = (1/2)(log(2*pi) - log(tau)) + eta^2 / (2*tau)
log_Psi <- function(eta, tau) {
  0.5 * (log(2 * pi) - log(tau)) + 0.5 * eta^2 / tau
}

# ----------------------------
# log-unnormalised Gamma kernel  (eq. 16, Gamma part of log barZ_i)
# ----------------------------
# log integral lambda^{a-1} exp(-b*lambda) dlambda = lgamma(a) - a*log(b)
log_gamma_kernel <- function(a, b) {
  lgamma(a) - a * log(b)
}

# ----------------------------
# Sequential EP with Sherman-Morrison rank-1 updates  (Section 6)
# ----------------------------
# Per-site cost breakdown:
#   v_i = Gamma * x_i            O(m^2)  mat-vec  (unavoidable)
#   Gamma <- Gamma - c * v_i v_i^T  O(m^2)  rank-1 update  (unavoidable)
#   mu, r updates                O(m)
#   log_Gi calls (5 per site)    O(1)    (noncentral-t CDF)
#   log|Gamma| update            O(1)    (matrix determinant lemma)
# => O(m^2) per site, O(m^3) per sweep, O(S*m^3) total.
#
# The O(m^3) per-sweep cost is irreducible for dense Sigma when maintaining
# Gamma explicitly.  A numerically more stable alternative of the same
# asymptotic cost is to maintain the Cholesky factor of Q = Gamma^{-1} and
# apply rank-1 cholupdate/choldowndate (LAPACK dchud/dchdd) at each site;
# this is not natively available in base R.  For structured (e.g. sparse or
# banded) Sigma, exploiting sparsity in the Cholesky of Q could reduce the
# per-sweep cost below O(m^3), but requires problem-specific implementation.
ep_tmvt_dual <- function(Sigma, u, df,
                         eps_frac   = 0.5,
                         use_eigen  = TRUE,
                         max_sweeps = 30,
                         damping    = 0.7,
                         tol        = 1e-6,
                         fd_eps     = 1e-4,
                         verbose    = FALSE) {
  m    <- length(u)
  dual <- build_dual_chol(Sigma, u, eps_frac = eps_frac, use_eigen = use_eigen)
  
  P          <- dual$P
  kappa      <- dual$kappa
  Omega_diag <- dual$Omega_diag   # scalar: Omega = Omega_diag * I
  
  # Hyperparameters of the Gamma prior on lambda  (eq. 7)
  a0 <- df / 2
  b0 <- df / 2
  
  # ------- Site parameters, initialised to zero (pseudocode Step 2) -------
  tau  <- rep(0, m)   # Gaussian site precision            tau_i
  eta  <- rep(0, m)   # Gaussian site precision * mean     eta_i
  rho  <- rep(0, m)   # Gamma site shape - 1               rho_i
  zeta <- rep(0, m)   # Gamma site rate                    zeta_i
  
  log_Zi <- numeric(m) # site normalizer
  
  sum_rho  <- 0       # sum_i rho_i,  so global a = a0 + sum_rho
  sum_zeta <- 0       # sum_i zeta_i, so global b = b0 + sum_zeta
  
  # ------- Global Gaussian approximation q(beta) = N(mu, Gamma)  (eq. 8) -------
  # Initialised to the prior: Gamma = Omega = Omega_diag * I,  mu = r = 0.
  Gamma <- diag(Omega_diag, m)
  r_vec <- rep(0, m)
  mu    <- rep(0, m)
  
  # log|Gamma| maintained via the matrix determinant lemma at each S-M step
  # (Section 6.1):  log|Gamma_new| = log|Gamma| - log(1 + Delta_tau_i * s2_i).
  # The scalar denom = 1 + Delta_tau_i * s2_i is already available from the
  # S-M update, so this costs O(1) per site.
  # Initialised to log|Omega| = m * log(Omega_diag).
  log_det_Gam <- m * log(Omega_diag)
  
  eps_tau_cav <- 1e-12   # numerical floor for cavity precision tau_{-i}
  eps_gamma   <- 1e-10   # numerical floor for cavity Gamma parameters a_{-i}, b_{-i}
  
  # ===================== EP sweeps (pseudocode Step 3) =====================
  for (sweep in seq_len(max_sweeps)) {
    max_delta <- 0
    
    for (i in seq_len(m)) {
      x_i <- P[i, ]   # design vector x_i = i-th row of P  (Proposition 1)
      
      # ---- Current marginal of z_i = x_i^T beta under q(beta)  (Step 3a-i) ----
      v_i  <- as.numeric(Gamma %*% x_i)  # v_i = Gamma x_i,  O(m^2)
      s2_i <- sum(x_i * v_i)             # s2_i = x_i^T Gamma x_i = Var_q[z_i]
      m_i  <- sum(x_i * mu)              # m_i  = x_i^T mu         = E_q[z_i]
      if (!is.finite(s2_i) || s2_i <= 0) next
      
      # ---- Gaussian cavity  (Step 3a-ii) ----
      # Natural parameters of the marginal q(z_i) = N(m_i, s2_i) are
      # precision tau_i = 1/s2_i and precision*mean eta_i = m_i/s2_i.
      # Cavity = q(z_i) / tilde_f_i^(z)(z_i), so
      #   tau_{-i} = 1/s2_i - tau_i,   eta_{-i} = m_i/s2_i - eta_i.
      tau_mi <- 1/s2_i - tau[i]
      eta_mi <- m_i/s2_i - eta[i]
      if (!is.finite(tau_mi) || tau_mi <= eps_tau_cav) tau_mi <- eps_tau_cav
      m_mi  <- eta_mi / tau_mi   # cavity mean    m_i^c
      s2_mi <- 1 / tau_mi        # cavity variance s_i^{2,c}
      
      # ---- Gamma cavity  (Step 3a-iii) ----
      a    <- a0 + sum_rho
      b    <- b0 + sum_zeta
      a_mi <- a - rho[i]         # a_{-i}
      b_mi <- b - zeta[i]        # b_{-i}
      if (!is.finite(a_mi) || a_mi <= eps_gamma) a_mi <- eps_gamma
      if (!is.finite(b_mi) || b_mi <= eps_gamma) b_mi <- eps_gamma
      
      # ---- Tilted moments  (Steps 3a-iv to 3a-vi) ----
      tl <- tilde_lambda_moments(a_mi, b_mi, m_mi, s2_mi, kappa[i])
      tz <- tilde_z_moments_fd(a_mi, b_mi, m_mi, s2_mi, kappa[i], fd_eps = fd_eps)
      
      # ---- Undamped site updates  (Step 3a-vii, eqs. 11-12) ----
      tau_i_new  <- 1 / tz$v_tilde_z - tau_mi
      eta_i_new  <- tz$mu_tilde_z / tz$v_tilde_z - eta_mi
      rho_i_new  <- tl$mu_tilde_lam^2 / tl$v_tilde_lam - a_mi
      zeta_i_new <- tl$mu_tilde_lam   / tl$v_tilde_lam  - b_mi
      
      # ---- Damping  (Step 3a-viii) ----
      tau_i_new  <- (1 - damping) * tau[i]  + damping * tau_i_new
      eta_i_new  <- (1 - damping) * eta[i]  + damping * eta_i_new
      rho_i_new  <- (1 - damping) * rho[i]  + damping * rho_i_new
      zeta_i_new <- (1 - damping) * zeta[i] + damping * zeta_i_new
      
      Delta_tau  <- tau_i_new  - tau[i]
      Delta_eta  <- eta_i_new  - eta[i]
      Delta_rho  <- rho_i_new  - rho[i]
      Delta_zeta <- zeta_i_new - zeta[i]
      
      # ---- Safeguard: keep global Gamma shape a and rate b positive ----
      sum_rho_new  <- sum_rho  + Delta_rho
      sum_zeta_new <- sum_zeta + Delta_zeta
      if (a0 + sum_rho_new <= eps_gamma) {
        Delta_rho   <- (eps_gamma - a0) - sum_rho
        rho_i_new   <- rho[i] + Delta_rho
        sum_rho_new <- sum_rho + Delta_rho
      }
      if (b0 + sum_zeta_new <= eps_gamma) {
        Delta_zeta   <- (eps_gamma - b0) - sum_zeta
        zeta_i_new   <- zeta[i] + Delta_zeta
        sum_zeta_new <- sum_zeta + Delta_zeta
      }
      
      # ---- Sherman-Morrison update of Gamma and mu  (Step 3a-x, Section 6.1) ----
      # Q_new = Q + Delta_tau_i * x_i x_i^T  =>
      # Gamma_new = Gamma - (Delta_tau_i / denom) * v_i v_i^T,  denom = 1 + Delta_tau_i * s2_i
      # mu_new    = mu + v_i * [Delta_eta_i - (Delta_tau_i/denom) * (m_i + Delta_eta_i * s2_i)]
      denom <- 1 + Delta_tau * s2_i
      if (!is.finite(denom) || denom <= 1e-10) {
        Delta_tau <- (1e-10 - 1) / s2_i
        tau_i_new <- tau[i] + Delta_tau
        denom     <- 1 + Delta_tau * s2_i
      }
      Gamma <- Gamma - (Delta_tau / denom) * tcrossprod(v_i)
      r_vec <- r_vec + Delta_eta * x_i
      mu    <- mu + v_i * (Delta_eta - (Delta_tau / denom) * (m_i + Delta_eta * s2_i))
      
      # Incremental log|Gamma| via the matrix determinant lemma:
      #   |Gamma_new| = |Gamma| / denom  =>  log|Gamma_new| = log|Gamma| - log(denom).
      # denom is already available from above, so this costs O(1).
      log_det_Gam <- log_det_Gam - log(denom)
      
      # ---- Site normalizer update (Step 3a-ix, eq. 20) ----
      log_Psi_cav <- log_Psi(eta_mi, tau_mi)
      log_Psi_new <- log_Psi(eta_mi + eta_i_new, tau_mi + tau_i_new)
      
      log_barZi_z <- log_Psi_new - log_Psi_cav
      log_barZi_lam <- log_gamma_kernel(
        a_mi + rho_i_new,
        b_mi + zeta_i_new
      ) - log_gamma_kernel(a_mi, b_mi)
      
      log_Zi[i] <- log_barZi_z + log_barZi_lam - tl$log_Gi0
      
      # ---- Commit global Gamma parameters and site parameters  (Step 3a-xi) ----
      sum_rho  <- sum_rho_new
      sum_zeta <- sum_zeta_new
      tau[i]   <- tau_i_new
      eta[i]   <- eta_i_new
      rho[i]   <- rho_i_new
      zeta[i]  <- zeta_i_new
      
      max_delta <- max(max_delta,
                       abs(Delta_tau), abs(Delta_eta),
                       abs(Delta_rho), abs(Delta_zeta))
    }
    
    if (verbose) cat(sprintf("sweep %d: max|Delta_site| = %.3e\n", sweep, max_delta))
    if (max_delta < tol) break
  }
  
  # ===================== Evidence  (pseudocode Step 4) =====================
  # log Z_EP = log Z_q^(beta) + log Z_q^(lambda) - sum_i log Z_i      (eq. 9)
  # log Z_i  = log barZ_{i,z} + log barZ_{i,lambda} - log Ztilde_{h_i} (eq. 17)
  #
  # log|Gamma| is available from the incremental update; no Cholesky needed.
  # log_Zi[i] maintained incrementally during sweeps; no extra passes needed.
  
  a <- a0 + sum_rho
  b <- b0 + sum_zeta
  
  # log Z_q^(beta) = -1/2 log|Omega| + 1/2 log|Gamma| + 1/2 r^T mu
  # log|Omega| = m * log(Omega_diag)  (Omega = Omega_diag * I, diagonal)
  log_Zq_beta <- -0.5 * m * log(Omega_diag) +
    0.5 * log_det_Gam +
    0.5 * sum(r_vec * mu)
  
  # log Z_q^(lambda) = (nu/2)*log(nu/2) - lgamma(nu/2) + lgamma(a) - a*log(b)
  log_Zq_lambda <- a0 * log(b0) - lgamma(a0) + lgamma(a) - a * log(b)
  
  log_Z_EP <- log_Zq_beta + log_Zq_lambda - sum(log_Zi)
  
  list(
    log_Z_EP = log_Z_EP,
    Z_EP     = exp(log_Z_EP),
    a        = a,
    b        = b,
    eps_star = dual$eps_star
  )
}
# 
# # ----------------------------
# # Example: compare with TruncatedNormal::pmvt
# # ----------------------------
# # ----------------------------
# # Example: compare with TruncatedNormal::pmvt
# # ----------------------------
# if (sys.nframe() == 0) {
#   set.seed(1)
#   
#   m   <- 1024
#   rho <- 0.5
#   
#   # Case 1: AR(1) correlation matrix
#   # Sigma <- outer(1:m, 1:m, function(i, j) rho^abs(i - j))
#   
#   # Case 2
#   # d2 <- 5*m
#   # A <- matrix(rnorm(m*d2), d2, m)
#   # Sigma <- cov2cor(t(A)%*%A)
#   
#   # # Case 3
#   Sigma <- matrix(rho,m,m)
#   diag(Sigma) <- 1
#   
#   
#   u  <- rep(-4, m)
#   df <- 5
#   
#   # Reference (QMC)
#   
#   startTime <- Sys.time()
#   ref <- TruncatedNormal::pmvt(
#     mu    = rep(0, m), sigma = Sigma, df = df,
#     lb    = rep(-Inf, m), ub = u,
#     type  = "qmc", B = 20000
#   )
#   time_Botev <- difftime(Sys.time(), startTime, units=("secs"))[[1]]
#   
#   # EP
#   startTime <- Sys.time()
#   fit <- ep_tmvt_dual(
#     Sigma      = Sigma,
#     u          = u,
#     df         = df,
#     eps_frac   = 0.5,
#     max_sweeps = 50,
#     damping    = 1,
#     tol        = 1e-3,
#     fd_eps     = 1e-4,
#     verbose    = TRUE
#   )
#   time_EP <- difftime(Sys.time(), startTime, units=("secs"))[[1]]
#   
#   cat("\nTruncatedNormal::pmvt (qmc) log-prob:\n")
#   print(log(as.numeric(ref)))
#   
#   cat("\nEP log-prob:\n")
#   print(fit$log_Z_EP)
#   
#   cat("\nAbs diff (probability scale):\n")
#   print(abs(fit$Z_EP - as.numeric(ref)))
#   
#   cat("\nTruncatedNormal::pmvt (qmc) time:\n")
#   print(time_Botev)
#   
#   cat("\nEP time:\n")
#   print(time_EP)
#   
# }