# Shared mathematical, Cholesky, vectorized density, and score-indexing helpers

.sym <- function(A) {
  if (!is.matrix(A)) A <- as.matrix(A)
  0.5 * (A + t(A))
}

.chol_psd <- function(A) {
  A <- .sym(A)
  p <- ncol(A)
  if (p == 1L) {
    v <- A[1L, 1L]
    if (!is.finite(v) || v <= 0) v <- 1e-10
    return(matrix(sqrt(v), 1L, 1L))
  }
  R <- tryCatch(chol(A), error = function(e) NULL)
  if (!is.null(R)) return(R)
  scale_a <- max(1, max(abs(diag(A))))
  for (eps in c(1e-10, 1e-8, 1e-6, 1e-4)) {
    R <- tryCatch(chol(A + (eps * scale_a) * diag(p)), error = function(e) NULL)
    if (!is.null(R)) return(R)
  }
  ev <- eigen(A, symmetric = TRUE)
  vals <- pmax(ev$values, 1e-10 * scale_a)
  chol(.sym(ev$vectors %*% (vals * t(ev$vectors))))
}

.inv_spd <- function(A) {
  R <- .chol_psd(A)
  .sym(chol2inv(R))
}

.sqrtm <- function(A) {
  if (!is.matrix(A)) A <- as.matrix(A)
  if (length(A) == 1L) {
    v <- A[1L, 1L]
    if (!is.finite(v) || v < 0) stop("Matrix square root is not defined.", call. = FALSE)
    return(matrix(sqrt(v), 1L, 1L))
  }
  A <- .sym(A)
  ev <- eigen(A, symmetric = TRUE)
  vals <- ev$values
  if (min(vals) < -1e-10 * max(1, max(abs(vals)))) {
    stop("Matrix square root is not defined.", call. = FALSE)
  }
  vals <- pmax(vals, 0)
  .sym(ev$vectors %*% (sqrt(vals) * t(ev$vectors)))
}

# Tail-safe vectorized inverse Mills ratio phi(z) / Phi(z) / sd
.invmills <- function(x, mu = 0, sd = 1) {
  z <- (x - mu) / sd
  out <- numeric(length(z))
  deep <- is.finite(z) & (z < -37)
  if (any(deep)) {
    out[deep] <- -z[deep] / sd
  }
  reg <- !deep
  if (any(reg)) {
    out[reg] <- exp(stats::dnorm(z[reg], log = TRUE) - stats::pnorm(z[reg], log.p = TRUE)) / sd
  }
  out
}

# Vectorized multivariate Normal density via Cholesky
.dmvnorm_mat <- function(X, mu, Sigma, log = FALSE) {
  if (!is.matrix(X)) X <- matrix(X, nrow = 1L)
  p <- ncol(X)
  R <- .chol_psd(Sigma)
  log_det <- 2 * sum(log(diag(R)))
  Xc <- sweep(X, 2L, mu, "-")
  Z <- backsolve(R, t(Xc), transpose = TRUE)
  quad <- colSums(Z * Z)
  logd <- -0.5 * (p * log(2 * pi) + log_det + quad)
  if (log) logd else exp(logd)
}

# Vectorized multivariate Student-t density via Cholesky + lgamma (no gamma overflow)
.dmvt_mat <- function(X, mu, Sigma, nu, log = FALSE) {
  if (!is.matrix(X)) X <- matrix(X, nrow = 1L)
  p <- ncol(X)
  R <- .chol_psd(Sigma)
  log_det <- 2 * sum(log(diag(R)))
  Xc <- sweep(X, 2L, mu, "-")
  Z <- backsolve(R, t(Xc), transpose = TRUE)
  quad <- colSums(Z * Z)
  logd <- lgamma(0.5 * (nu + p)) - lgamma(0.5 * nu) -
    0.5 * (p * log(nu * pi) + log_det) -
    0.5 * (nu + p) * log1p(quad / nu)
  if (log) logd else exp(logd)
}

# Vectorized multivariate Skew-Normal density: 2 * phi_p(x; mu, Sigma) * Phi(varphi'(x - mu))
.dmvsn_mat <- function(X, mu, Sigma, lambda, log = FALSE) {
  if (!is.matrix(X)) X <- matrix(X, nrow = 1L)
  if (all(lambda == 0)) return(.dmvnorm_mat(X, mu, Sigma, log = log))
  log_phi <- .dmvnorm_mat(X, mu, Sigma, log = TRUE)
  iSS <- .inv_spd(.sqrtm(Sigma))
  varphi <- as.numeric(iSS %*% lambda)
  Xc <- sweep(X, 2L, mu, "-")
  lin <- as.numeric(Xc %*% varphi)
  logd <- log(2) + log_phi + stats::pnorm(lin, log.p = TRUE)
  if (log) logd else exp(logd)
}

# Vectorized Mahalanobis squared distance via precomputed Cholesky factor
.maha_chol <- function(X, mu, R) {
  Xc <- sweep(X, 2L, mu, "-")
  Z <- backsolve(R, t(Xc), transpose = TRUE)
  colSums(Z * Z)
}

.skewness <- function(x, na.rm = FALSE) {
  if (is.matrix(x)) {
    return(apply(x, 2L, .skewness, na.rm = na.rm))
  }
  if (is.data.frame(x)) {
    return(vapply(x, .skewness, numeric(1L), na.rm = na.rm))
  }
  x <- as.numeric(x)
  if (na.rm) x <- x[!is.na(x)]
  n <- length(x)
  if (n < 2L) return(0)
  xc <- x - mean(x)
  s2 <- sum(xc * xc) / n
  if (s2 <= 0) return(0)
  (sum(xc^3) / n) / (s2^1.5)
}

# Precomputed symmetric basis matrices matching lower.tri(M, diag = TRUE) order
.deriv_sigma_list <- function(p) {
  kmax <- p * (p + 1L) / 2L
  out <- vector("list", kmax)
  idx <- which(lower.tri(matrix(0, p, p), diag = TRUE), arr.ind = TRUE)
  for (k in seq_len(kmax)) {
    m <- matrix(0, p, p)
    r <- idx[k, 1L]
    c <- idx[k, 2L]
    m[r, c] <- 1
    m[c, r] <- 1
    out[[k]] <- m
  }
  out
}

# Derivative matrices for symmetric matrix square root parameterization (SN IM)
.der_F_list <- function(p) {
  kmax <- p * (p + 1L) / 2L
  out <- vector("list", kmax)
  k <- 0L
  for (i1 in seq_len(p)) {
    for (i2 in seq_len(p + 1L - i1)) {
      k <- k + 1L
      m <- matrix(0, p, p)
      j <- i1 + i2 - 1L
      m[i1, j] <- 1
      m[j, i1] <- 1
      out[[k]] <- m
    }
  }
  out
}

.der_R_list <- function(R) {
  r1 <- length(R)
  out <- vector("list", r1)
  for (k in seq_len(r1)) {
    m <- matrix(0, r1, r1)
    di <- R
    di[k] <- 2 * R[k]
    m[k, ] <- di
    m[, k] <- di
    out[[k]] <- m
  }
  out
}

# Canonical parameter names for information matrix (works for ANY g >= 1)
.im_names <- function(g, p, family = "SN", uni.Gama = FALSE) {
  pair_labels <- function(prefix, grp = NULL) {
    labs <- character(p * (p + 1L) / 2L)
    k <- 0L
    for (l in seq_len(p)) {
      for (m in l:p) {
        k <- k + 1L
        if (is.null(grp)) {
          labs[k] <- paste0(prefix, "_", l, m)
        } else {
          labs[k] <- paste0(prefix, grp, "_", l, m)
        }
      }
    }
    labs
  }

  if (family == "SN") {
    # Matches score vector order c(si.mu, si.sigma, si.lambda) per group, then pii_1..(g-1)
    nm <- character(0)
    for (i in seq_len(g)) {
      nm <- c(
        nm,
        paste0("mu", i, "_", seq_len(p)),
        pair_labels("alpha", i),
        paste0("shape", i, "_", seq_len(p))
      )
    }
    if (g > 1L) nm <- c(nm, paste0("pii_", seq_len(g - 1L)))
    return(nm)
  }

  if (!uni.Gama) {
    nm <- character(0)
    for (i in seq_len(g)) {
      nm <- c(nm, paste0("mu", i, "_", seq_len(p)), pair_labels("Sigma", i))
    }
    if (g > 1L) nm <- c(nm, paste0("pii_", seq_len(g - 1L)))
    return(nm)
  } else {
    nm <- character(0)
    for (i in seq_len(g)) {
      nm <- c(nm, paste0("mu", i, "_", seq_len(p)))
    }
    if (g > 1L) nm <- c(nm, paste0("pii_", seq_len(g - 1L)))
    nm <- c(nm, pair_labels("Sigma", NULL))
    return(nm)
  }
}

.seq_r <- function(n, a, r) {
  x <- numeric(n)
  x[1L] <- a
  if (n >= 2L) {
    for (i in 2:n) {
      x[i] <- x[i - 1L] + (r - (i - 2L))
    }
  }
  x
}
