# Empirical information matrix and standard errors (SN, Normal, and Student-t)

.safe_se_from_mi <- function(MI) {
  MI <- .sym(MI)
  invMI <- tryCatch(
    solve(MI),
    error = function(e) {
      ev <- eigen(MI, symmetric = TRUE)
      keep <- ev$values > 1e-12 * max(1, max(abs(ev$values)))
      if (!any(keep)) return(matrix(NA_real_, nrow(MI), ncol(MI)))
      .sym(ev$vectors[, keep, drop = FALSE] %*% ((1 / ev$values[keep]) * t(ev$vectors[, keep, drop = FALSE])))
    }
  )
  dg <- diag(invMI)
  sqrt(ifelse(dg >= 0, dg, NA_real_))
}

imm.msnc.new <- function(y, model, cc, LI, LS, family, uni.Gama) {
  n <- nrow(y)
  p <- ncol(y)
  g <- length(model$pii)
  n_sig <- p * (p + 1L) / 2L
  cs <- rowSums(cc)

  # ==========================================================================
  # Skew-Normal (SN) family
  # ==========================================================================
  if (family == "SN") {
    if (isTRUE(uni.Gama)) {
      stop("Sorry. The information matrix cannot be calculated when uni.Gama is TRUE.", call. = FALSE)
    }

    ro <- g * (2L * p + 1L + n_sig) - 1L
    MI <- matrix(0, ro, ro)
    mu <- lapply(model$mu, as.numeric)
    shape <- lapply(model$shape, as.numeric)
    pii <- as.numeric(model$pii)
    Zij <- model$Zij
    Sigma <- lapply(model$Sigma, function(S) .sym(S %*% S))

    # Hoist all per-group matrix decompositions and derivative bases outside loop
    D_F <- .der_F_list(p)
    block_sz <- p + n_sig + p

    SS_list <- iSS_list <- delta_list <- Delta_list <- Gamma_list <- invG_list <- vector("list", g)
    M2_vec <- eta_vec <- numeric(g)
    varphi_list <- invG_D_list <- D_R_list <- vector("list", g)
    dev_gamma_list <- sig_aux_list <- tr_Gd_list <- fd_list <- dF_list <- vector("list", g)
    lamb1_list <- lamb2_list <- lamb3_list <- lamb4_list <- tr_Gl_list <- vector("list", g)

    for (j in seq_len(g)) {
      SSj <- .sqrtm(Sigma[[j]])
      iSSj <- .inv_spd(SSj)
      shj <- shape[[j]]
      denom_sh <- 1 + sum(shj^2)
      deltaj <- shj / sqrt(denom_sh)
      Deltaj <- as.numeric(SSj %*% deltaj)
      Gammaj <- .sym(Sigma[[j]] - tcrossprod(Deltaj))
      invG <- .inv_spd(Gammaj)
      M2 <- 1 / denom_sh

      SS_list[[j]] <- SSj
      iSS_list[[j]] <- iSSj
      delta_list[[j]] <- deltaj
      Delta_list[[j]] <- Deltaj
      Gamma_list[[j]] <- Gammaj
      invG_list[[j]] <- invG
      M2_vec[j] <- M2
      eta_vec[j] <- sqrt(2 / pi) * sqrt(M2)
      varphi_list[[j]] <- as.numeric(iSSj %*% shj)
      invG_D_list[[j]] <- as.numeric(invG %*% Deltaj)

      # Precompute Sigma-parameter derivative terms
      ddt <- tcrossprod(deltaj)
      sa <- vector("list", n_sig)
      trG <- numeric(n_sig)
      fd <- vector("list", n_sig)
      dF <- vector("list", n_sig)
      for (k in seq_len(n_sig)) {
        derF <- D_F[[k]]
        devG <- SSj %*% derF + derF %*% SSj - derF %*% ddt %*% SSj - SSj %*% ddt %*% derF
        sa[[k]] <- invG %*% devG %*% invG
        trG[k] <- sum(invG * t(devG))
        fd[[k]] <- as.numeric(invG %*% (derF %*% deltaj))
        dF[[k]] <- as.numeric(sa[[k]] %*% Deltaj)
      }
      sig_aux_list[[j]] <- sa
      tr_Gd_list[[j]] <- trG
      fd_list[[j]] <- fd
      dF_list[[j]] <- dF

      # Precompute shape-parameter derivative terms
      DR <- .der_R_list(shj)
      ShM <- tcrossprod(shj)
      l1 <- l2 <- l3 <- l4 <- vector("list", p)
      trL <- numeric(p)
      for (k in seq_len(p)) {
        ek <- numeric(p); ek[k] <- 1
        lam1 <- SSj %*% ((DR[[k]] * denom_sh - 2 * ShM * shj[k]) / denom_sh^2) %*% SSj
        lam2 <- invG %*% lam1 %*% invG
        v_ek <- (ek * denom_sh - shj[k] * shj) / denom_sh^1.5
        lam3 <- as.numeric(SSj %*% v_ek)
        l1[[k]] <- lam1
        l2[[k]] <- lam2
        l3[[k]] <- lam3
        l4[[k]] <- lam3 # symmetric: SSj is symmetric
        trL[k] <- sum(invG * t(lam1))
      }
      lamb1_list[[j]] <- l1
      lamb2_list[[j]] <- l2
      lamb3_list[[j]] <- l3
      lamb4_list[[j]] <- l4
      tr_Gl_list[[j]] <- trL
    }

    for (i in seq_len(n)) {
      si <- numeric(ro)
      cc1 <- cc[i, ]
      LI1 <- LI[i, ]
      LS1 <- LS[i, ]
      y1 <- y[i, ]
      is_unc <- (cs[i] == 0)
      is_full <- (cs[i] == p)

      for (j in seq_len(g)) {
        zij <- Zij[i, j]
        if (zij < 1e-14) next
        muj <- mu[[j]]
        Sigj <- Sigma[[j]]
        shj <- shape[[j]]
        Deltaj <- Delta_list[[j]]
        deltaj <- delta_list[[j]]
        Gammaj <- Gamma_list[[j]]
        invG <- invG_list[[j]]
        invG_D <- invG_D_list[[j]]
        M2 <- M2_vec[j]
        sqrtM2 <- sqrt(M2)
        varphi <- varphi_list[[j]]

        if (is_unc) {
          aux1 <- as.numeric(crossprod(varphi, y1 - muj))
          aux2 <- M2 * as.numeric(crossprod(invG_D, y1 - muj))
          im1 <- .invmills(aux1)
          t1.hat <- aux2 + sqrtM2 * im1
          t2.hat <- aux2^2 + sqrtM2 * aux2 * im1 + M2
          y.hat <- y1
          yy.hat <- tcrossprod(y1)
          ty.hat <- t1.hat * y1
        } else if (is_full) {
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
          gam <- eta_vec[j] * 2^(Ltemp - LLtemp)
          val <- as.numeric(crossprod(varphi, y.hat - muj))
          gam.ap <- .invmills(val)
          if (is.na(gam) || gam <= 0 || !is.finite(gam) || abs(gam) > 100 * abs(gam.ap)) {
            gam <- gam.ap
          }
          dm <- y.hat - muj
          S_c <- yy.hat - tcrossprod(y.hat, muj) - tcrossprod(muj, y.hat) + tcrossprod(muj)
          t1.hat <- M2 * as.numeric(crossprod(invG_D, dm)) + sqrtM2 * gam
          t2.hat <- M2^2 * as.numeric(crossprod(invG_D, S_c %*% invG_D)) + M2 +
            gam * M2^1.5 * as.numeric(crossprod(invG_D, w0.hat - muj))
          ty.hat <- as.numeric(M2 * ((yy.hat - tcrossprod(y.hat, muj)) %*% invG_D)) +
            gam * sqrtM2 * w0.hat
        } else {
          i1 <- which(cc1 == 1)
          i0 <- which(cc1 == 0)
          y0 <- y1[i0]
          diff0 <- y0 - muj[i0]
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
          Delta_cc <- as.numeric(SS_cc %*% lambda_co / denom_cc)
          Gamma_cc <- .sym(Sc - tcrossprod(Delta_cc))
          mub_cc <- (tau_co / denom_cc) * Delta_cc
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

        # Score for mu
        si.mu <- zij * as.numeric(invG %*% (y.hat - muj - Deltaj * t1.hat))

        # Score for Sigma (sqrtm parameterization)
        sa_j <- sig_aux_list[[j]]
        trG_j <- tr_Gd_list[[j]]
        fd_j <- fd_list[[j]]
        dF_j <- dF_list[[j]]
        si.sigma <- numeric(n_sig)
        M_c <- yy.hat - tcrossprod(y.hat, muj) - tcrossprod(muj, y.hat) + tcrossprod(muj)
        r_ty <- ty.hat - t1.hat * muj
        for (k in seq_len(n_sig)) {
          sigma_aux <- sa_j[[k]]
          v_k <- fd_j[[k]] - dF_j[[k]]
          si.sigma[k] <- -0.5 * zij * (
            trG_j[k] - sum(M_c * sigma_aux) -
              2 * as.numeric(crossprod(r_ty, v_k)) +
              t2.hat * (2 * as.numeric(crossprod(Deltaj, fd_j[[k]])) - as.numeric(crossprod(Deltaj, dF_j[[k]])))
          )
        }

        # Score for shape (lambda)
        l2_j <- lamb2_list[[j]]
        l3_j <- lamb3_list[[j]]
        trL_j <- tr_Gl_list[[j]]
        si.lambda <- numeric(p)
        for (k in seq_len(p)) {
          lam2 <- l2_j[[k]]
          w_k <- as.numeric(lam2 %*% Deltaj + invG %*% l3_j[[k]])
          si.lambda[k] <- 0.5 * zij * (
            trL_j[k] - sum(M_c * lam2) +
              2 * as.numeric(crossprod(r_ty, w_k)) -
              t2.hat * (as.numeric(crossprod(Deltaj, w_k)) + as.numeric(crossprod(l3_j[[k]], invG_D)))
          )
        }

        off <- (j - 1L) * block_sz
        si[(off + 1L):(off + block_sz)] <- c(si.mu, si.sigma, si.lambda)
      } # end j

      if (g > 1L) {
        pii_off <- g * block_sz
        for (j in seq_len(g - 1L)) {
          si[pii_off + j] <- Zij[i, j] / pii[j] - Zij[i, g] / pii[g]
        }
      }
      MI <- MI + tcrossprod(si)
    } # end i

    MI <- .sym(MI)
    dimnames(MI) <- list(.im_names(g, p, family = "SN", uni.Gama = FALSE),
                         .im_names(g, p, family = "SN", uni.Gama = FALSE))
    return(list(MI = .safe_se_from_mi(MI)))
  }

  # ==========================================================================
  # Normal and Student-t families (preallocated canonical order for ANY g >= 1)
  # ==========================================================================
  ro <- if (!isTRUE(uni.Gama)) g * (p + n_sig) + (g - 1L) else g * p + n_sig + (g - 1L)
  si_mat <- matrix(0, nrow = n, ncol = ro)
  mu <- lapply(model$mu, as.numeric)
  Sigma <- lapply(model$Sigma, .sym)
  pii <- as.numeric(model$pii)
  nu <- if (family == "t") as.numeric(model$nu) else NULL
  Zij <- model$Zij
  deriv_list <- .deriv_sigma_list(p)

  for (j in seq_len(g)) {
    muj <- mu[[j]]
    Sigj <- Sigma[[j]]
    invS <- .inv_spd(Sigj)
    Rj <- .chol_psd(Sigj)

    # Precompute invS %*% D_k and tr(invS %*% D_k)
    invS_D_invS <- lapply(deriv_list, function(Dk) invS %*% Dk %*% invS)
    tr_invS_D <- vapply(deriv_list, function(Dk) sum(invS * Dk), numeric(1L))

    mu_cols <- if (!isTRUE(uni.Gama)) {
      off <- (j - 1L) * (p + n_sig)
      (off + 1L):(off + p)
    } else {
      off <- (j - 1L) * p
      (off + 1L):(off + p)
    }
    sig_cols <- if (!isTRUE(uni.Gama)) {
      off <- (j - 1L) * (p + n_sig) + p
      (off + 1L):(off + n_sig)
    } else {
      (g * p + g):(g * p + g - 1L + n_sig)
    }

    if (family == "Normal") {
      for (i in seq_len(n)) {
        zij <- Zij[i, j]
        if (zij < 1e-14) next
        cc1 <- cc[i, ]
        y1 <- y[i, ]
        if (cs[i] == 0) {
          uy <- y1
          uyy <- tcrossprod(y1)
        } else if (cs[i] == p) {
          aux <- MomTrunc::meanvarTMD(lower = LI[i, ], upper = LS[i, ], mu = muj,
                                      Sigma = Sigj, dist = "normal")
          uy <- as.numeric(aux$mean)
          uyy <- .sym(aux$EYY)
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
          aux <- MomTrunc::meanvarTMD(lower = LI[i, i1], upper = LS[i, i1], mu = muc,
                                      Sigma = Sc, dist = "normal")
          w1 <- as.numeric(aux$mean)
          w2 <- .sym(aux$EYY)
          uy <- y1
          uy[i1] <- w1
          # Fixed: preserve observed and cross blocks in uyy
          uyy <- matrix(0, p, p)
          uyy[i0, i0] <- tcrossprod(y0)
          uyy[i0, i1] <- tcrossprod(y0, w1)
          uyy[i1, i0] <- t(uyy[i0, i1])
          uyy[i1, i1] <- w2
        }

        si_mat[i, mu_cols] <- zij * as.numeric(invS %*% (uy - muj))
        M_c <- uyy - tcrossprod(muj, uy) - tcrossprod(uy, muj) + tcrossprod(muj)
        alpha_vec <- numeric(n_sig)
        for (k in seq_len(n_sig)) {
          alpha_vec[k] <- -0.5 * zij * (tr_invS_D[k] - sum(M_c * invS_D_invS[[k]]))
        }
        si_mat[i, sig_cols] <- si_mat[i, sig_cols] + alpha_vec
      }
    } else {
      # Student-t family (fixed typo "shitfed" -> uses MomTrunc::pmvnormt in log2 space)
      nuj <- nu[j]
      scale_A <- nuj / (nuj + 2)
      Sigj_A <- .sym(scale_A * Sigj)

      for (i in seq_len(n)) {
        zij <- Zij[i, j]
        if (zij < 1e-14) next
        cc1 <- cc[i, ]
        y1 <- y[i, ]
        if (cs[i] == 0) {
          dm <- sum(backsolve(Rj, y1 - muj, transpose = TRUE)^2)
          cdm <- (nuj + p) / (nuj + dm)
          tuy <- y1 * cdm
          tuyy <- tcrossprod(y1) * cdm
          tu <- cdm
        } else if (cs[i] == p) {
          L1 <- MomTrunc::pmvnormt(lower = LI[i, ], upper = LS[i, ], mean = muj,
                                   sigma = Sigj_A, nu = nuj + 2, uselog2 = TRUE)
          L2 <- MomTrunc::pmvnormt(lower = LI[i, ], upper = LS[i, ], mean = muj,
                                   sigma = Sigj, nu = nuj, uselog2 = TRUE)
          U0 <- if (is.finite(L1) && is.finite(L2)) 2^(L1 - L2) else 1
          MoMT <- MomTrunc::meanvarTMD(LI[i, ], LS[i, ], muj, Sigj_A, dist = "t", nu = nuj + 2)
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

          L1 <- MomTrunc::pmvnormt(lower = LI[i, i1], upper = LS[i, i1], mean = muc,
                                   sigma = SigmaUiA, nu = nu1 + 2, uselog2 = TRUE)
          L2 <- MomTrunc::pmvnormt(lower = LI[i, i1], upper = LS[i, i1], mean = muc,
                                   sigma = SigmaUi, nu = nu1, uselog2 = TRUE)
          U0 <- if (is.finite(L1) && is.finite(L2)) 2^(L1 - L2) / auxcte else 1 / auxcte
          MoMT <- MomTrunc::meanvarTMD(lower = LI[i, i1], upper = LS[i, i1],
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

        si_mat[i, mu_cols] <- zij * as.numeric(invS %*% (tuy - tu * muj))
        M_c <- tuyy - tcrossprod(muj, tuy) - tcrossprod(tuy, muj) + tu * tcrossprod(muj)
        alpha_vec <- numeric(n_sig)
        for (k in seq_len(n_sig)) {
          alpha_vec[k] <- -0.5 * zij * (tr_invS_D[k] - sum(M_c * invS_D_invS[[k]]))
        }
        si_mat[i, sig_cols] <- si_mat[i, sig_cols] + alpha_vec
      }
    }
  }

  # Mixing-weight scores (works for ANY g >= 1)
  if (g > 1L) {
    pii_cols <- if (!isTRUE(uni.Gama)) {
      (g * (p + n_sig) + 1L):ro
    } else {
      (g * p + 1L):(g * p + g - 1L)
    }
    for (j in seq_len(g - 1L)) {
      si_mat[, pii_cols[j]] <- Zij[, j] / pii[j] - Zij[, g] / pii[g]
    }
  }

  MI <- .sym(crossprod(si_mat))
  nm <- .im_names(g, p, family = family, uni.Gama = uni.Gama)
  dimnames(MI) <- list(nm, nm)
  list(MI = .safe_se_from_mi(MI))
}
