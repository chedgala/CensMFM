# Optimized EM engine for CensMFM (Normal, Skew-Normal, and Student-t)

fit.EM.MSNC <- function(cc, LI, LS, y, mu = NULL, Sigma = NULL, shape = NULL,
                        nu = NULL, pii = NULL, g = 3, get.init = TRUE,
                        criteria = TRUE, group = FALSE, family = "SN",
                        error = 0.00001, iter.max = 350, uni.Gama = FALSE,
                        obs.prob = FALSE, kmeans.param = NULL, cal.im = FALSE) {

  inp <- .validate_fit_inputs(cc, LI, LS, y, mu, Sigma, shape, nu, pii, g,
                              get.init, family, error, iter.max, kmeans.param)
  cc <- inp$cc; LI <- inp$LI; LS <- inp$LS; y <- inp$y
  n <- inp$n; p <- inp$p; g <- inp$g; family <- inp$family
  error <- inp$error; iter.max <- inp$iter.max; nu <- inp$nu

  if (isTRUE(get.init)) {
    ini <- .init_params_kmeans(y, g, family, kmeans.param)
    mu <- ini$mu; Sigma <- ini$Sigma; shape <- ini$shape; pii <- ini$pii
  } else {
    mu <- inp$mu; Sigma <- inp$Sigma; shape <- inp$shape; pii <- inp$pii
  }

  # Sort components ONCE before the EM loop (never mid-M-step!)
  srt <- .sort_components(pii, mu, Sigma, shape, nu, family)
  pii <- srt$pii; mu <- srt$mu; Sigma <- srt$Sigma; shape <- srt$shape; nu <- srt$nu

  cs <- rowSums(cc)
  idx0 <- which(cs == 0)
  idx_cens <- which(cs > 0)
  has_uncens <- length(idx0) > 0L
  Y0 <- if (has_uncens) y[idx0, , drop = FALSE] else NULL

  # ==========================================================================
  # Skew-Normal (SN) family
  # ==========================================================================
  if (family == "SN") {
    start.time <- Sys.time()
    delta <- Delta <- Gamma <- vector("list", g)
    for (k in seq_len(g)) {
      Sigma[[k]] <- .sym(Sigma[[k]])
      delta[[k]] <- shape[[k]] / sqrt(1 + sum(shape[[k]]^2))
      Delta[[k]] <- as.numeric(.sqrtm(Sigma[[k]]) %*% delta[[k]])
      Gamma[[k]] <- .sym(Sigma[[k]] - tcrossprod(Delta[[k]]))
    }

    if (isTRUE(uni.Gama)) {
      Gamma.uni <- .sym(Reduce("+", Gamma) / g)
      for (k in seq_len(g)) {
        Gamma[[k]] <- Gamma.uni
        Sigma[[k]] <- .sym(Gamma[[k]] + tcrossprod(Delta[[k]]))
        invSk <- .inv_spd(Sigma[[k]])
        denom <- 1 - as.numeric(crossprod(Delta[[k]], invSk %*% Delta[[k]]))
        denom <- max(denom, 1e-12)
        shape[[k]] <- as.numeric((.inv_spd(.sqrtm(Sigma[[k]])) %*% Delta[[k]]) / sqrt(denom))
      }
    }

    criterio <- Inf
    count <- 0L
    lkante <- -Inf
    Zij <- matrix(0, n, g)
    yest <- matrix(0, n, p)

    # Single-pass density before loop
    dens <- .eval_weighted_dens(cc, LI, LS, y, pii, mu, Sigma, shape, family = "SN")
    d2 <- pmax(rowSums(dens), .Machine$double.xmin)
    lk <- sum(log(d2))

    while ((criterio > error) && (count < iter.max)) {
      count <- count + 1L
      Zij <- dens / d2
      nj_vec <- colSums(Zij)
      pii_new <- nj_vec / n
      pii_new <- pmax(pii_new, 1e-10)
      pii_new <- pii_new / sum(pii_new)

      yest_acc <- matrix(0, n, p)

      for (j in seq_len(g)) {
        nj <- max(nj_vec[j], .Machine$double.xmin)
        muj <- mu[[j]]
        Sigj <- .sym(Sigma[[j]])
        shj <- shape[[j]]
        Deltaj <- Delta[[j]]
        Gammaj <- .sym(Gamma[[j]])

        SSj <- .sqrtm(Sigj)
        iSSj <- .inv_spd(SSj)
        invG <- .inv_spd(Gammaj)
        M2 <- 1 / (1 + sum(shj^2))
        sqrtM2 <- sqrt(M2)
        varphi <- as.numeric(iSSj %*% shj)
        invG_D <- as.numeric(invG %*% Deltaj)
        eta <- sqrt(2 / pi) * sqrtM2

        soma1 <- numeric(p)
        soma2 <- numeric(p)
        soma3 <- 0
        soma4 <- matrix(0, p, p)

        # Vectorized M-step contribution for ALL uncensored rows
        if (has_uncens) {
          zj0 <- Zij[idx0, j]
          Xc0 <- sweep(Y0, 2L, muj, "-")
          aux1 <- as.numeric(Xc0 %*% varphi)
          aux2 <- as.numeric(M2 * (Xc0 %*% invG_D))
          im0 <- .invmills(aux1)
          t1_0 <- aux2 + sqrtM2 * im0
          t2_0 <- aux2^2 + sqrtM2 * aux2 * im0 + M2
          ty_0 <- Y0 * t1_0

          soma1 <- soma1 + as.numeric(crossprod(zj0, Y0)) - sum(zj0 * t1_0) * Deltaj
          soma2 <- soma2 + as.numeric(crossprod(zj0, ty_0)) - sum(zj0 * t1_0) * muj
          soma3 <- soma3 + sum(zj0 * t2_0)

          # Exact E[(y - mu - t1 * Delta)(y - mu - t1 * Delta)'] weighted by zj0
          r_0 <- sweep(Y0, 2L, muj, "-") - tcrossprod(t1_0, Deltaj)
          soma4 <- soma4 + crossprod(r_0, r_0 * zj0) + sum(zj0 * (t2_0 - t1_0^2)) * tcrossprod(Deltaj)
          yest_acc[idx0, ] <- yest_acc[idx0, ] + Y0 * zj0
        }

        # Censored rows (skip negligible weights Zij[i, j] < 1e-14)
        if (length(idx_cens) > 0L) {
          for (i in idx_cens) {
            zij <- Zij[i, j]
            if (zij < 1e-14) next
            cc1 <- cc[i, ]
            LI1 <- LI[i, ]
            LS1 <- LS[i, ]
            y1 <- y[i, ]

            if (sum(cc1) == p) {
              aux3 <- MomTrunc::meanvarTMD(lower = LI1, upper = LS1, mu = muj,
                                           Sigma = Sigj, lambda = shj, dist = "SN")
              y.hat <- as.numeric(aux3$mean)
              yy.hat <- .sym(aux3$EYY)
              w0.hat <- as.numeric(MomTrunc::onlymeanTMD(lower = LI1, upper = LS1,
                                                         mu = muj, Sigma = Gammaj, dist = "normal"))

              Ltemp <- MomTrunc::pmvnormt(lower = LI1, upper = LS1, mean = muj,
                                          sigma = Gammaj, uselog2 = TRUE)
              LLtemp <- MomTrunc::pmvSN(lower = LI1, upper = LS1, mu = muj,
                                        Sigma = Sigj, lambda = shj, log2 = TRUE)
              gam <- eta * 2^(Ltemp - LLtemp)
              val <- as.numeric(crossprod(varphi, y.hat - muj))
              gam.ap <- .invmills(val)
              if (is.na(gam) || gam <= 0 || !is.finite(gam) || abs(gam) > 100 * abs(gam.ap)) {
                gam <- gam.ap
              }

              dm <- y.hat - muj
              t1.hat <- M2 * as.numeric(crossprod(invG_D, dm)) + sqrtM2 * gam
              S_c <- yy.hat - tcrossprod(y.hat, muj) - tcrossprod(muj, y.hat) + tcrossprod(muj)
              t2.hat <- M2^2 * as.numeric(crossprod(invG_D, S_c %*% invG_D)) + M2 +
                gam * M2^1.5 * as.numeric(crossprod(invG_D, w0.hat - muj))
              ty.hat <- as.numeric(M2 * ((yy.hat - tcrossprod(y.hat, muj)) %*% invG_D)) +
                gam * sqrtM2 * w0.hat
            } else {
              i1 <- which(cc1 == 1)
              i0 <- which(cc1 == 0)
              y0 <- y1[i0]
              mu0 <- muj[i0]
              diff0 <- y0 - mu0
              S00 <- Sigj[i0, i0, drop = FALSE]
              S10 <- Sigj[i1, i0, drop = FALSE]
              S11 <- Sigj[i1, i1, drop = FALSE]
              invS00 <- .inv_spd(S00)
              S10_inv <- S10 %*% invS00
              muc <- muj[i1] + as.numeric(S10_inv %*% diff0)
              Sc <- .sym(S11 - S10_inv %*% t(S10))
              phi1 <- varphi[i1]
              tilvarphi_o <- varphi[i0] + as.numeric(t(S10_inv) %*% phi1)
              tau_co <- as.numeric(crossprod(tilvarphi_o, diff0))
              SS_cc <- .sqrtm(Sc)
              iSS_cc <- .inv_spd(SS_cc)
              lambda_co <- as.numeric(SS_cc %*% phi1)
              denom_cc <- sqrt(1 + sum(lambda_co^2))
              tautil_cc <- tau_co / denom_cc
              Delta_cc <- as.numeric(SS_cc %*% lambda_co / denom_cc)
              Gamma_cc <- .sym(Sc - tcrossprod(Delta_cc))
              mub_cc <- tautil_cc * Delta_cc
              eta_cc <- .invmills(tau_co, 0, denom_cc)

              aux3 <- MomTrunc::meanvarTMD(lower = LI1[i1], upper = LS1[i1], mu = muc,
                                           Sigma = Sc, lambda = lambda_co, tau = tau_co, dist = "ESN")
              w1.hat <- as.numeric(aux3$mean)
              w2.hat <- .sym(aux3$EYY)

              Ltemp <- MomTrunc::pmvnormt(lower = LI1[i1], upper = LS1[i1],
                                          mean = muc - mub_cc, sigma = Gamma_cc, uselog2 = TRUE)
              LLtemp <- MomTrunc::pmvESN(lower = LI1[i1], upper = LS1[i1], mu = muc,
                                         Sigma = Sc, lambda = lambda_co, tau = tau_co, log2 = TRUE)
              gam_cc <- eta_cc * 2^(Ltemp - LLtemp)
              val <- tau_co + as.numeric(crossprod(lambda_co, iSS_cc %*% (w1.hat - muc)))
              gam_cc_ap <- .invmills(val)
              if (is.na(gam_cc) || gam_cc <= 0 || !is.finite(gam_cc) || abs(gam_cc) > 100 * abs(gam_cc_ap)) {
                gam_cc <- gam_cc_ap
              }

              w0.hat <- as.numeric(MomTrunc::onlymeanTMD(lower = LI1[i1], upper = LS1[i1],
                                                         mu = muc - mub_cc, Sigma = Gamma_cc, dist = "normal"))
              y0.hat <- y1
              y0.hat[i1] <- w0.hat
              y.hat <- y1
              y.hat[i1] <- w1.hat
              yy.hat <- matrix(0, p, p)
              yy.hat[i0, i0] <- tcrossprod(y0)
              yy.hat[i0, i1] <- tcrossprod(y0, w1.hat)
              yy.hat[i1, i0] <- t(yy.hat[i0, i1])
              yy.hat[i1, i1] <- w2.hat

              dm <- y.hat - muj
              S_c <- yy.hat - tcrossprod(y.hat, muj) - tcrossprod(muj, y.hat) + tcrossprod(muj)
              t1.hat <- M2 * as.numeric(crossprod(invG_D, dm)) + sqrtM2 * gam_cc
              t2.hat <- M2^2 * as.numeric(crossprod(invG_D, S_c %*% invG_D)) + M2 +
                gam_cc * M2^1.5 * as.numeric(crossprod(invG_D, y0.hat - muj))
              ty.hat <- as.numeric(M2 * ((yy.hat - tcrossprod(y.hat, muj)) %*% invG_D)) +
                gam_cc * sqrtM2 * y0.hat
            }

            soma1 <- soma1 + zij * (y.hat - t1.hat * Deltaj)
            soma2 <- soma2 + zij * (ty.hat - t1.hat * muj)
            soma3 <- soma3 + zij * t2.hat
            soma4 <- soma4 + zij * (
              yy.hat + tcrossprod(muj) + t2.hat * tcrossprod(Deltaj) -
                (tcrossprod(muj, y.hat) + tcrossprod(ty.hat, Deltaj) - t1.hat * tcrossprod(Deltaj, muj) +
                 tcrossprod(y.hat, muj) + tcrossprod(Deltaj, ty.hat) - t1.hat * tcrossprod(muj, Deltaj))
            )
            yest_acc[i, ] <- yest_acc[i, ] + zij * y.hat
          }
        }

        mu[[j]] <- soma1 / nj
        Delta[[j]] <- soma2 / max(soma3, .Machine$double.xmin)
        Gamma[[j]] <- .sym(soma4 / nj)
      } # end for j

      if (isTRUE(uni.Gama)) {
        Gamma.uni <- .sym(Reduce("+", Map("*", as.list(nj_vec / n), Gamma)))
        for (j in seq_len(g)) Gamma[[j]] <- Gamma.uni
      }

      for (j in seq_len(g)) {
        Sigma[[j]] <- .sym(Gamma[[j]] + tcrossprod(Delta[[j]]))
        invSj <- .inv_spd(Sigma[[j]])
        denom <- 1 - as.numeric(crossprod(Delta[[j]], invSj %*% Delta[[j]]))
        denom <- max(denom, 1e-12)
        shape[[j]] <- as.numeric((.inv_spd(.sqrtm(Sigma[[j]])) %*% Delta[[j]]) / sqrt(denom))
      }

      pii <- pii_new
      yest <- yest_acc

      # Single-pass density evaluation for next iteration & log-likelihood
      dens <- .eval_weighted_dens(cc, LI, LS, y, pii, mu, Sigma, shape, family = "SN")
      d2 <- pmax(rowSums(dens), .Machine$double.xmin)
      lk <- sum(log(d2))
      criterio <- if (is.finite(lkante) && abs(lkante) > 0) abs(lk / lkante - 1) else Inf
      lkante <- lk
    } # end while

    # Final component sort after convergence
    Zij <- dens / d2
    ord <- order(pii, decreasing = TRUE)
    if (!identical(ord, seq_len(g))) {
      pii <- pii[ord]; mu <- mu[ord]; Sigma <- Sigma[ord]
      Gamma <- Gamma[ord]; shape <- shape[ord]; Zij <- Zij[, ord, drop = FALSE]
    }
    mu <- lapply(mu, function(v) matrix(v, ncol = 1L))
    shape <- lapply(shape, function(v) matrix(v, ncol = 1L))

    time.taken <- Sys.time() - start.time
    n_sig <- p * (p + 1L) / 2L
    d <- if (isTRUE(uni.Gama)) g * 2L * p + n_sig + (g - 1L) else g * (2L * p + n_sig) + (g - 1L)

    out <- list(
      mu = mu, Sigma = Sigma, shape = shape, Gamma = Gamma, pii = pii,
      Zij = Zij, yest = yest, iter = count, n = n,
      group = apply(Zij, 1L, which.max), time = time.taken, family = family
    )
    if (isTRUE(criteria)) {
      out$logLik <- lk
      out$aic <- -2 * lk + 2 * d
      out$bic <- -2 * lk + log(n) * d
      out$edc <- -2 * lk + 0.2 * sqrt(n) * d
    }

    # Contract: store sqrtm(Sigma) in out$Sigma for SN (matches CensMFM 3.1 API)
    for (k in seq_len(g)) out$Sigma[[k]] <- .sqrtm(out$Sigma[[k]])
    if (isTRUE(cal.im)) {
      out$MI <- imm.msnc.new(y, out, cc, LI, LS, family, uni.Gama)
    }
    return(out)
  }

  # ==========================================================================
  # Normal family
  # ==========================================================================
  if (family == "Normal") {
    start.time <- Sys.time()
    if (isTRUE(uni.Gama)) {
      Sigma.uni <- .sym(Reduce("+", Sigma) / g)
      for (k in seq_len(g)) Sigma[[k]] <- Sigma.uni
    }

    criterio <- Inf
    count <- 0L
    lkante <- -Inf
    Zij <- matrix(0, n, g)
    yest <- matrix(0, n, p)

    dens <- .eval_weighted_dens(cc, LI, LS, y, pii, mu, Sigma, family = "Normal")
    d2 <- pmax(rowSums(dens), .Machine$double.xmin)
    lk <- sum(log(d2))

    while ((criterio > error) && (count < iter.max)) {
      count <- count + 1L
      Zij <- dens / d2
      nj_vec <- colSums(Zij)
      pii_new <- nj_vec / n
      pii_new <- pmax(pii_new, 1e-10)
      pii_new <- pii_new / sum(pii_new)

      yest_acc <- matrix(0, n, p)

      for (j in seq_len(g)) {
        nj <- max(nj_vec[j], .Machine$double.xmin)
        muj <- mu[[j]]
        Sigj <- .sym(Sigma[[j]])
        soma1 <- numeric(p)
        soma2 <- matrix(0, p, p)

        if (has_uncens) {
          zj0 <- Zij[idx0, j]
          Xc0 <- sweep(Y0, 2L, muj, "-")
          soma1 <- soma1 + as.numeric(crossprod(zj0, Y0))
          soma2 <- soma2 + crossprod(Xc0, Xc0 * zj0)
          yest_acc[idx0, ] <- yest_acc[idx0, ] + Y0 * zj0
        }

        if (length(idx_cens) > 0L) {
          for (i in idx_cens) {
            zij <- Zij[i, j]
            if (zij < 1e-14) next
            cc1 <- cc[i, ]
            LI1 <- LI[i, ]
            LS1 <- LS[i, ]
            y1 <- y[i, ]

            if (sum(cc1) == p) {
              aux3 <- MomTrunc::meanvarTMD(lower = LI1, upper = LS1, mu = muj,
                                           Sigma = Sigj, dist = "normal")
              uy <- as.numeric(aux3$mean)
              uyy <- .sym(aux3$EYY)
            } else {
              i1 <- which(cc1 == 1)
              i0 <- which(cc1 == 0)
              y0 <- y1[i0]
              S00 <- Sigj[i0, i0, drop = FALSE]
              S10 <- Sigj[i1, i0, drop = FALSE]
              S11 <- Sigj[i1, i1, drop = FALSE]
              S10_inv <- S10 %*% .inv_spd(S00)
              muc <- muj[i1] + as.numeric(S10_inv %*% (y0 - muj[i0]))
              Sc <- .sym(S11 - S10_inv %*% t(S10))
              aux3 <- MomTrunc::meanvarTMD(lower = LI1[i1], upper = LS1[i1], mu = muc,
                                           Sigma = Sc, dist = "normal")
              w1 <- as.numeric(aux3$mean)
              w2 <- .sym(aux3$EYY)
              uy <- y1
              uy[i1] <- w1
              uyy <- matrix(0, p, p)
              uyy[i0, i0] <- tcrossprod(y0)
              uyy[i0, i1] <- tcrossprod(y0, w1)
              uyy[i1, i0] <- t(uyy[i0, i1])
              uyy[i1, i1] <- w2
            }

            soma1 <- soma1 + zij * uy
            soma2 <- soma2 + zij * (uyy - tcrossprod(muj, uy) - tcrossprod(uy, muj) + tcrossprod(muj))
            yest_acc[i, ] <- yest_acc[i, ] + zij * uy
          }
        }

        mu[[j]] <- soma1 / nj
        Sigma[[j]] <- .sym(soma2 / nj)
      }

      if (isTRUE(uni.Gama)) {
        Sigma.uni <- .sym(Reduce("+", Map("*", as.list(nj_vec / n), Sigma)))
        for (j in seq_len(g)) Sigma[[j]] <- Sigma.uni
      }

      pii <- pii_new
      yest <- yest_acc

      dens <- .eval_weighted_dens(cc, LI, LS, y, pii, mu, Sigma, family = "Normal")
      d2 <- pmax(rowSums(dens), .Machine$double.xmin)
      lk <- sum(log(d2))
      criterio <- if (is.finite(lkante) && abs(lkante) > 0) abs(lk / lkante - 1) else Inf
      lkante <- lk
    }

    Zij <- dens / d2
    ord <- order(pii, decreasing = TRUE)
    if (!identical(ord, seq_len(g))) {
      pii <- pii[ord]; mu <- mu[ord]; Sigma <- Sigma[ord]; Zij <- Zij[, ord, drop = FALSE]
    }
    mu <- lapply(mu, function(v) matrix(v, ncol = 1L))

    time.taken <- Sys.time() - start.time
    n_sig <- p * (p + 1L) / 2L
    d <- if (isTRUE(uni.Gama)) g * p + n_sig + (g - 1L) else g * (p + n_sig) + (g - 1L)

    out <- list(
      mu = mu, Sigma = Sigma, pii = pii, Zij = Zij, yest = yest,
      iter = count, n = n, group = apply(Zij, 1L, which.max),
      time = time.taken, family = family
    )
    if (isTRUE(criteria)) {
      out$logLik <- lk
      out$aic <- -2 * lk + 2 * d
      out$bic <- -2 * lk + log(n) * d
      out$edc <- -2 * lk + 0.2 * sqrt(n) * d
    }
    if (isTRUE(cal.im)) {
      out$MI <- imm.msnc.new(y, out, cc, LI, LS, family, uni.Gama)
    }
    return(out)
  }

  # ==========================================================================
  # Student-t family
  # ==========================================================================
  start.time <- Sys.time()
  if (isTRUE(uni.Gama)) {
    Sigma.uni <- .sym(Reduce("+", Sigma) / g)
    for (k in seq_len(g)) Sigma[[k]] <- Sigma.uni
  }

  criterio <- Inf
  count <- 0L
  lkante <- -Inf
  Zij <- matrix(0, n, g)
  yest <- matrix(0, n, p)

  dens <- .eval_weighted_dens(cc, LI, LS, y, pii, mu, Sigma, nu = nu, family = "t")
  d2 <- pmax(rowSums(dens), .Machine$double.xmin)
  lk <- sum(log(d2))

  while ((criterio > error) && (count < iter.max)) {
    count <- count + 1L
    Zij <- dens / d2
    nj_vec <- colSums(Zij)
    pii_new <- nj_vec / n
    pii_new <- pmax(pii_new, 1e-10)
    pii_new <- pii_new / sum(pii_new)

    yest_acc <- matrix(0, n, p)

    for (j in seq_len(g)) {
      nj <- max(nj_vec[j], .Machine$double.xmin)
      muj <- mu[[j]]
      Sigj <- .sym(Sigma[[j]])
      nuj <- nu[j]
      Rj <- .chol_psd(Sigj)
      scale_A <- nuj / (nuj + 2)
      Sigj_A <- .sym(scale_A * Sigj)

      soma1 <- numeric(p)
      soma2 <- 0
      soma3 <- matrix(0, p, p)

      if (has_uncens) {
        zj0 <- Zij[idx0, j]
        dm0 <- .maha_chol(Y0, muj, Rj)
        cdm0 <- (nuj + p) / (nuj + dm0)
        w0 <- zj0 * cdm0
        Xc0 <- sweep(Y0, 2L, muj, "-")
        soma1 <- soma1 + as.numeric(crossprod(w0, Y0))
        soma2 <- soma2 + sum(w0)
        soma3 <- soma3 + crossprod(Xc0, Xc0 * w0)
        yest_acc[idx0, ] <- yest_acc[idx0, ] + Y0 * zj0
      }

      if (length(idx_cens) > 0L) {
        for (i in idx_cens) {
          zij <- Zij[i, j]
          if (zij < 1e-14) next
          cc1 <- cc[i, ]
          LI1 <- LI[i, ]
          LS1 <- LS[i, ]
          y1 <- y[i, ]

          if (sum(cc1) == p) {
            L1 <- MomTrunc::pmvnormt(lower = LI1, upper = LS1, mean = muj,
                                     sigma = Sigj_A, nu = nuj + 2, uselog2 = TRUE)
            L2 <- MomTrunc::pmvnormt(lower = LI1, upper = LS1, mean = muj,
                                     sigma = Sigj, nu = nuj, uselog2 = TRUE)
            U0 <- if (is.finite(L1) && is.finite(L2)) 2^(L1 - L2) else 1
            MoMT <- MomTrunc::meanvarTMD(LI1, LS1, muj, Sigj_A, dist = "t", nu = nuj + 2)
            tuy <- U0 * as.numeric(MoMT$mean)
            tuyy <- U0 * .sym(MoMT$EYY)
            tu <- U0
          } else {
            i1 <- which(cc1 == 1)
            i0 <- which(cc1 == 0)
            n0 <- length(i0)
            nu1 <- nuj + n0
            y0 <- y1[i0]
            diff0 <- y0 - muj[i0]
            S00 <- Sigj[i0, i0, drop = FALSE]
            S10 <- Sigj[i1, i0, drop = FALSE]
            S11 <- Sigj[i1, i1, drop = FALSE]
            invS00 <- .inv_spd(S00)
            S10_inv <- S10 %*% invS00
            muc <- muj[i1] + as.numeric(S10_inv %*% diff0)
            Sc <- .sym(S11 - S10_inv %*% t(S10))
            ScA <- scale_A * Sc

            Qy1 <- as.numeric(crossprod(diff0, invS00 %*% diff0))
            Qy2 <- Qy1 / scale_A
            auxcte <- (nuj + Qy1) / nu1
            auxcte1 <- (nuj + 2 + Qy2) / (nu1 + 2)
            SigmaUi <- .sym(auxcte * Sc)
            SigmaUiA <- .sym(auxcte1 * ScA)

            L1 <- MomTrunc::pmvnormt(lower = LI1[i1], upper = LS1[i1], mean = muc,
                                     sigma = SigmaUiA, nu = nu1 + 2, uselog2 = TRUE)
            L2 <- MomTrunc::pmvnormt(lower = LI1[i1], upper = LS1[i1], mean = muc,
                                     sigma = SigmaUi, nu = nu1, uselog2 = TRUE)
            U0 <- if (is.finite(L1) && is.finite(L2)) 2^(L1 - L2) / auxcte else 1 / auxcte
            MoMT <- MomTrunc::meanvarTMD(lower = LI1[i1], upper = LS1[i1],
                                         mu = muc, Sigma = SigmaUiA, dist = "t", nu = nu1 + 2)
            U1 <- U0 * as.numeric(MoMT$mean)
            U2 <- U0 * .sym(MoMT$EYY)

            tuy <- y1 * U0
            tuy[i1] <- U1
            tuyy <- matrix(0, p, p)
            tuyy[i0, i0] <- tcrossprod(y0) * U0
            tuyy[i0, i1] <- tcrossprod(y0, U1)
            tuyy[i1, i0] <- t(tuyy[i0, i1])
            tuyy[i1, i1] <- U2
            tu <- U0
          }

          soma1 <- soma1 + zij * tuy
          soma2 <- soma2 + zij * tu
          soma3 <- soma3 + zij * (tuyy - tcrossprod(tuy, muj) - tcrossprod(muj, tuy) + tu * tcrossprod(muj))
          yest_acc[i, ] <- yest_acc[i, ] + zij * (tuy / max(tu, .Machine$double.xmin))
        }
      }

      mu[[j]] <- soma1 / max(soma2, .Machine$double.xmin)
      Sigma[[j]] <- .sym(soma3 / nj)
    }

    if (isTRUE(uni.Gama)) {
      Sigma.uni <- .sym(Reduce("+", Map("*", as.list(nj_vec / n), Sigma)))
      for (j in seq_len(g)) Sigma[[j]] <- Sigma.uni
    }

    pii <- pii_new
    yest <- yest_acc

    dens <- .eval_weighted_dens(cc, LI, LS, y, pii, mu, Sigma, nu = nu, family = "t")
    d2 <- pmax(rowSums(dens), .Machine$double.xmin)
    lk <- sum(log(d2))
    criterio <- if (is.finite(lkante) && abs(lkante) > 0) abs(lk / lkante - 1) else Inf
    lkante <- lk
  }

  Zij <- dens / d2
  ord <- order(pii, decreasing = TRUE)
  if (!identical(ord, seq_len(g))) {
    pii <- pii[ord]; mu <- mu[ord]; Sigma <- Sigma[ord]; nu <- nu[ord]; Zij <- Zij[, ord, drop = FALSE]
  }
  mu <- lapply(mu, function(v) matrix(v, ncol = 1L))

  time.taken <- Sys.time() - start.time
  n_sig <- p * (p + 1L) / 2L
  d <- if (isTRUE(uni.Gama)) g * p + n_sig + (g - 1L) else g * (p + n_sig) + (g - 1L)

  out <- list(
    mu = mu, Sigma = Sigma, pii = pii, nu = nu, Zij = Zij, yest = yest,
    iter = count, n = n, group = apply(Zij, 1L, which.max),
    time = time.taken, family = family
  )
  if (isTRUE(criteria)) {
    out$logLik <- lk
    out$aic <- -2 * lk + 2 * d
    out$bic <- -2 * lk + log(n) * d
    out$edc <- -2 * lk + 0.2 * sqrt(n) * d
  }
  if (isTRUE(cal.im)) {
    out$MI <- imm.msnc.new(y, out, cc, LI, LS, family, uni.Gama)
  }
  return(out)
}
