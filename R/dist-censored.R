# Vectorized censored densities and contour-plot densities (using MomTrunc)

dmvNCens <- function(cc, LI, LS, y, mu, Sigma) {
  m <- nrow(y)
  p <- ncol(y)
  mu <- as.numeric(mu)
  Sigma <- .sym(Sigma)
  ver <- numeric(m)
  cs <- rowSums(cc)

  idx0 <- which(cs == 0)
  if (length(idx0) > 0L) {
    ver[idx0] <- .dmvnorm_mat(y[idx0, , drop = FALSE], mu, Sigma)
  }

  idx_full <- which(cs == p)
  if (length(idx_full) > 0L) {
    for (j in idx_full) {
      ver[j] <- MomTrunc::pmvnormt(lower = LI[j, ], upper = LS[j, ], mean = mu, sigma = Sigma)
    }
  }

  idx_part <- which(cs > 0 & cs < p)
  if (length(idx_part) > 0L) {
    for (j in idx_part) {
      cc1 <- cc[j, ]
      i1 <- which(cc1 == 1)
      i0 <- which(cc1 == 0)
      y0 <- y[j, i0]
      mu0 <- mu[i0]
      S00 <- Sigma[i0, i0, drop = FALSE]
      S10 <- Sigma[i1, i0, drop = FALSE]
      S11 <- Sigma[i1, i1, drop = FALSE]
      invS00 <- .inv_spd(S00)
      S10_inv <- S10 %*% invS00
      muc <- mu[i1] + as.numeric(S10_inv %*% (y0 - mu0))
      Sc <- .sym(S11 - S10_inv %*% t(S10))
      d0 <- .dmvnorm_mat(matrix(y0, nrow = 1L), mu0, S00)
      pr <- MomTrunc::pmvnormt(lower = LI[j, i1], upper = LS[j, i1], mean = muc, sigma = Sc)
      ver[j] <- d0 * pr
    }
  }
  matrix(ver, nrow = m, ncol = 1L)
}

d.mixedNCens <- function(cc, LI, LS, y, pi1, mu, Sigma) {
  g <- length(pi1)
  dens <- numeric(nrow(y))
  for (j in seq_len(g)) {
    dens <- dens + pi1[j] * as.numeric(dmvNCens(cc, LI, LS, y, mu[[j]], Sigma[[j]]))
  }
  matrix(dens, nrow = nrow(y), ncol = 1L)
}

VerCensSN <- function(cc, LI, LS, y, mu, Sigma, lambda) {
  m <- nrow(y)
  p <- ncol(y)
  mu <- as.numeric(mu)
  Sigma <- .sym(Sigma)
  lambda <- as.numeric(lambda)
  ver <- numeric(m)
  cs <- rowSums(cc)

  idx0 <- which(cs == 0)
  if (length(idx0) > 0L) {
    ver[idx0] <- .dmvsn_mat(y[idx0, , drop = FALSE], mu, Sigma, lambda)
  }

  idx_full <- which(cs == p)
  if (length(idx_full) > 0L) {
    for (j in idx_full) {
      ver[j] <- MomTrunc::pmvESN(lower = LI[j, ], upper = LS[j, ], mu = mu,
                                 Sigma = Sigma, lambda = lambda, tau = 0)
    }
  }

  idx_part <- which(cs > 0 & cs < p)
  if (length(idx_part) > 0L) {
    iSS <- .inv_spd(.sqrtm(Sigma))
    varphi <- as.numeric(iSS %*% lambda)
    for (j in idx_part) {
      cc1 <- cc[j, ]
      i1 <- which(cc1 == 1)
      i0 <- which(cc1 == 0)
      y0 <- y[j, i0]
      mu0 <- mu[i0]
      S00 <- Sigma[i0, i0, drop = FALSE]
      S10 <- Sigma[i1, i0, drop = FALSE]
      S11 <- Sigma[i1, i1, drop = FALSE]
      invS00 <- .inv_spd(S00)
      S10_inv <- S10 %*% invS00
      muc <- mu[i1] + as.numeric(S10_inv %*% (y0 - mu0))
      Sc <- .sym(S11 - S10_inv %*% t(S10))
      phi1 <- varphi[i1]
      tilvarphi_o <- varphi[i0] + as.numeric(t(S10_inv) %*% phi1)
      c_oc <- 1 / sqrt(1 + as.numeric(crossprod(phi1, Sc %*% phi1)))
      tau_co <- as.numeric(crossprod(tilvarphi_o, y0 - mu0))
      lam0 <- as.numeric(c_oc * (.sqrtm(S00) %*% tilvarphi_o))
      lam1 <- as.numeric(.sqrtm(Sc) %*% phi1)
      d0 <- .dmvsn_mat(matrix(y0, nrow = 1L), mu0, S00, lam0)
      pr <- MomTrunc::pmvESN(lower = LI[j, i1], upper = LS[j, i1], mu = muc,
                             Sigma = Sc, lambda = lam1, tau = tau_co)
      ver[j] <- d0 * pr
    }
  }
  matrix(ver, nrow = m, ncol = 1L)
}

d.mixedSNCens <- function(cc, LI, LS, y, pi1, mu, Sigma, shape) {
  g <- length(pi1)
  dens <- numeric(nrow(y))
  for (j in seq_len(g)) {
    dens <- dens + pi1[j] * as.numeric(VerCensSN(cc, LI, LS, y, mu[[j]], Sigma[[j]], shape[[j]]))
  }
  matrix(dens, nrow = nrow(y), ncol = 1L)
}

dmvTCens <- function(cc, LI, LS, y, mu, Sigma, nu) {
  m <- nrow(y)
  p <- ncol(y)
  mu <- as.numeric(mu)
  Sigma <- .sym(Sigma)
  ver <- numeric(m)
  cs <- rowSums(cc)

  idx0 <- which(cs == 0)
  if (length(idx0) > 0L) {
    ver[idx0] <- .dmvt_mat(y[idx0, , drop = FALSE], mu, Sigma, nu)
  }

  idx_full <- which(cs == p)
  if (length(idx_full) > 0L) {
    for (j in idx_full) {
      ver[j] <- MomTrunc::pmvnormt(lower = LI[j, ], upper = LS[j, ], mean = mu,
                                   sigma = Sigma, nu = nu)
    }
  }

  idx_part <- which(cs > 0 & cs < p)
  if (length(idx_part) > 0L) {
    for (j in idx_part) {
      cc1 <- cc[j, ]
      i1 <- which(cc1 == 1)
      i0 <- which(cc1 == 0)
      n0 <- length(i0)
      y0 <- y[j, i0]
      mu0 <- mu[i0]
      diff0 <- y0 - mu0
      S00 <- Sigma[i0, i0, drop = FALSE]
      S10 <- Sigma[i1, i0, drop = FALSE]
      S11 <- Sigma[i1, i1, drop = FALSE]
      invS00 <- .inv_spd(S00)
      S10_inv <- S10 %*% invS00
      muc <- mu[i1] + as.numeric(S10_inv %*% diff0)
      Sc <- .sym(S11 - S10_inv %*% t(S10))
      Qy1 <- as.numeric(crossprod(diff0, invS00 %*% diff0))
      auxcte <- (nu + Qy1) / (nu + n0)
      SigmaUi <- .sym(auxcte * Sc)
      d0 <- .dmvt_mat(matrix(y0, nrow = 1L), mu0, S00, nu)
      pr <- MomTrunc::pmvnormt(lower = LI[j, i1], upper = LS[j, i1], mean = muc,
                               sigma = SigmaUi, nu = nu + n0)
      ver[j] <- d0 * pr
    }
  }
  matrix(ver, nrow = m, ncol = 1L)
}

d.mixedTCens <- function(cc, LI, LS, y, pi1, mu, Sigma, nu) {
  g <- length(pi1)
  dens <- numeric(nrow(y))
  for (j in seq_len(g)) {
    dens <- dens + pi1[j] * as.numeric(dmvTCens(cc, LI, LS, y, mu[[j]], Sigma[[j]], nu[j]))
  }
  matrix(dens, nrow = nrow(y), ncol = 1L)
}

# Single-pass n x g weighted density matrix used by fit.EM.MSNC
.eval_weighted_dens <- function(cc, LI, LS, y, pii, mu, Sigma, shape = NULL, nu = NULL, family = "SN") {
  n <- nrow(y)
  g <- length(pii)
  dens <- matrix(0, nrow = n, ncol = g)
  for (j in seq_len(g)) {
    dj <- switch(family,
      SN     = as.numeric(VerCensSN(cc, LI, LS, y, mu[[j]], Sigma[[j]], shape[[j]])),
      Normal = as.numeric(dmvNCens(cc, LI, LS, y, mu[[j]], Sigma[[j]])),
      t      = as.numeric(dmvTCens(cc, LI, LS, y, mu[[j]], Sigma[[j]], nu[j]))
    )
    dj[dj <= 0 | !is.finite(dj)] <- .Machine$double.xmin
    dens[, j] <- dj * pii[j]
  }
  dens
}

# Vectorized mixture densities for rMMSN.contour
denMSN <- function(y, mu, Sigma, shape) {
  matrix(.dmvsn_mat(as.matrix(y), as.numeric(mu), .sym(Sigma), as.numeric(shape)), ncol = 1L)
}

denMN <- function(y, mu, Sigma) {
  matrix(.dmvnorm_mat(as.matrix(y), as.numeric(mu), .sym(Sigma)), ncol = 1L)
}

denMT <- function(y, mu, Sigma, nu) {
  matrix(.dmvt_mat(as.matrix(y), as.numeric(mu), .sym(Sigma), nu), ncol = 1L)
}

mixedMSN <- function(y, pii, mu, Sigma, shape) {
  g <- length(pii)
  y <- as.matrix(y)
  dens <- numeric(nrow(y))
  for (j in seq_len(g)) {
    dens <- dens + pii[j] * .dmvsn_mat(y, as.numeric(mu[[j]]), .sym(Sigma[[j]]), as.numeric(shape[[j]]))
  }
  matrix(dens, ncol = 1L)
}

mixedMN <- function(y, pii, mu, Sigma) {
  g <- length(pii)
  y <- as.matrix(y)
  dens <- numeric(nrow(y))
  for (j in seq_len(g)) {
    dens <- dens + pii[j] * .dmvnorm_mat(y, as.numeric(mu[[j]]), .sym(Sigma[[j]]))
  }
  matrix(dens, ncol = 1L)
}

mixedMT <- function(y, pii, mu, Sigma, nu) {
  g <- length(pii)
  y <- as.matrix(y)
  dens <- numeric(nrow(y))
  for (j in seq_len(g)) {
    dens <- dens + pii[j] * .dmvt_mat(y, as.numeric(mu[[j]]), .sym(Sigma[[j]]), nu[j])
  }
  matrix(dens, ncol = 1L)
}
