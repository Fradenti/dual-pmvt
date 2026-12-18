# Reference value of the Student-t lower-orthant probability in small dimension (m = 1, 2, 3, 4, ...).
#
# Representation: T = W / sqrt(lambda)-type scale mixture. With w = sqrt(lambda), lambda ~ Ga(nu/2, nu/2), the density of w is
#   p_w(w) = 2 (nu/2)^(nu/2) / Gamma(nu/2) * w^(nu - 1) * exp(-nu w^2 / 2),   w > 0,
# and P(T <= u) = int_0^inf p_w(w) * Phi_m(w u; Sigma) dw. The integrand is analytic in w and decays like a Gaussian, so a Gauss-Legendre
# rule on [0, w_hi] converges geometrically. For each w the Gaussian probability Phi_m is written, after the Cholesky factorization
# Sigma = L L', as the nested integral over z_1, ..., z_{m-1} of phi(z_1) ... phi(z_{m-1}) Phi((w u_m - sum_j L_mj z_j) / L_mm), where the upper
# limit of z_k is (w u_k - sum_{j<k} L_kj z_j) / L_kk; every variable is integrated on [-trunc, min(limit, trunc)] with Gauss-Legendre nodes.
# The total number of evaluations is gl_nw * gl_n^(m-1). For the matrices of this study the result agrees with closed forms and with
# 25-digit arithmetic to about 1e-14 (relative): see 04_check_reference.R.
source("settings.R")

gl_rule <- function(n) {                     # Gauss-Legendre nodes and weights on [-1, 1] (Golub-Welsch)
  i <- seq_len(n - 1); b <- i / sqrt(4 * i^2 - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE); o <- order(e$values); list(x = e$values[o], w = 2 * e$vectors[1, o]^2)
}

t_cdf_gl <- function(u, Sigma, nu, n = gl_n, n_w = gl_nw, trunc = gl_trunc, block = 8) {
  m <- length(u); L <- t(chol(Sigma)); rule <- gl_rule(n); rw <- gl_rule(n_w)
  w_hi <- sqrt(qgamma(1e-22, nu / 2, rate = nu / 2, lower.tail = FALSE))               # P(w > w_hi) < 1e-22
  w  <- w_hi * (rw$x + 1) / 2
  W0 <- rw$w * w_hi / 2 * exp(log(2) + (nu / 2) * log(nu / 2) - lgamma(nu / 2) + (nu - 1) * log(w) - nu * w^2 / 2)
  if (m == 1) return(sum(W0 * pnorm(w * u)))
  total <- 0
  for (s in seq(1, n_w, by = block)) {                                                  # blocks of w nodes keep the memory small
    id <- s:min(s + block - 1, n_w); Wt <- W0[id]; aw <- w[id]; Z <- matrix(0, length(id), 0)
    for (k in 1:(m - 1)) {
      mu <- if (k == 1) 0 else drop(Z %*% L[k, 1:(k - 1)])
      b <- (aw * u[k] - mu) / L[k, k]; len <- pmax(pmin(b, trunc) + trunc, 0)
      keep <- len > 0 & Wt != 0; Wt <- Wt[keep]; aw <- aw[keep]; Z <- Z[keep, , drop = FALSE]; len <- len[keep]; N <- length(Wt)
      idx <- rep(seq_len(N), each = n); zn <- -trunc + len[idx] * (rep(rule$x, times = N) + 1) / 2
      Wt <- Wt[idx] * rep(rule$w, times = N) * len[idx] / 2 * dnorm(zn); Z <- cbind(Z[idx, , drop = FALSE], zn); aw <- aw[idx]
    }
    b <- (aw * u[m] - drop(Z %*% L[m, 1:(m - 1)])) / L[m, m]; total <- total + sum(Wt * pnorm(b))
  }
  total
}

# The thresholds of dimension m, as a list: constant thresholds and random thresholds (Thresholds/thresholds.RDS, made by 00_make_thresholds.R).
# thr_key identifies a threshold vector uniquely within a dimension (the same for the reference and for every method).
thresholds_for <- function(m) {
  if (!file.exists("Thresholds/thresholds.RDS")) stop("Thresholds/thresholds.RDS not found: run 00_make_thresholds.R first", call. = FALSE)
  z <- readRDS("Thresholds/thresholds.RDS")[[as.character(m)]]; out <- list()
  for (i in seq_along(c_grid))
    out[[length(out) + 1]] <- list(thr_type = "constant", thr_id = i, thr_value = c_grid[i], vector_id = NA_integer_,
                                   thr_key = sprintf("constant_%02d_00", i), u = rep(c_grid[i], m))
  for (s in seq_along(sigma_grid)) for (v in seq_len(n_u))
    out[[length(out) + 1]] <- list(thr_type = "random", thr_id = s, thr_value = sigma_grid[s], vector_id = v,
                                   thr_key = sprintf("random_%02d_%02d", s, v), u = sigma_grid[s] * z[, v])
  out
}

# ---- Safeguard against stale files. The files in Reference/ and Results/ depend on the design in settings.R (dimensions, matrices, thresholds, quadrature).
# The first script that writes into one of these folders stores the design in <folder>/design.RDS; every script that reads or extends the folder checks that
# the design has not changed since. If it has, stop with a clear message instead of mixing old and new files.
design_fingerprint <- function() list(m_grid = m_grid, df_grid = df_grid, rho_A = rho_A, n_B = n_B, n_C = n_C, seeds_B = seeds_B, seeds_C = seeds_C,
                                      c_grid = c_grid, sigma_grid = sigma_grid, n_u = n_u, seed_thr = seed_thr, gl_n = gl_n, gl_nw = gl_nw, gl_trunc = gl_trunc, ep_tol = ep_tol)
check_design <- function(dir, ignore = character(0)) {         # ignore: elements of the design that the folder does not depend on
  now <- design_fingerprint(); now[ignore] <- NULL; f <- file.path(dir, "design.RDS")
  if (!file.exists(f)) {
    if (dir.exists(dir) && length(list.files(dir, recursive = TRUE)) > 0)
      stop("The folder ", dir, "/ has files but no design.RDS: it was made with an unknown design. Delete Reference/ and Results/ (if they exist) and run the scripts again.", call. = FALSE)
    dir.create(dir, recursive = TRUE, showWarnings = FALSE); saveRDS(now, f); return(invisible(TRUE))
  }
  old <- readRDS(f); same <- vapply(names(now), function(k) isTRUE(all.equal(old[[k]], now[[k]])), NA)
  if (!all(same)) {
    what <- paste0("settings.R has changed since the files in ", dir, "/ were created (changed: ", paste(names(now)[!same], collapse = ", "), "). ")
    if (all(names(now)[!same] == "ep_tol")) stop(what, "Delete Results/ and run 02_EP1.R and 03_EP2.R again.", call. = FALSE)
    stop(what, "Delete Reference/ and Results/ (and run 00_make_matrices.R and 00_make_thresholds.R again), then run the scripts again.", call. = FALSE)
  }
  invisible(TRUE)
}
