# Exported fitting API: fit.FMMSNC

fit.FMMSNC <- function(cc, LI, LS, y, mu = NULL, Sigma = NULL, shape = NULL,
                       pii = NULL, nu = NULL, g = NULL, get.init = TRUE,
                       criteria = TRUE, family = "SN", error = 0.00001,
                       iter.max = 350, uni.Gama = FALSE, kmeans.param = NULL,
                       cal.im = FALSE) {

  out <- fit.EM.MSNC(cc = cc, LI = LI, LS = LS, y = y, mu = mu, Sigma = Sigma,
                     shape = shape, pii = pii, nu = nu, g = g, get.init = get.init,
                     criteria = criteria, family = family, error = error,
                     iter.max = iter.max, uni.Gama = uni.Gama,
                     kmeans.param = kmeans.param, cal.im = cal.im)

  fam_label <- switch(out$family,
    SN     = "the multivariate skew-normal distribution",
    Normal = "the multivariate normal distribution",
    t      = "the multivariate Student-t distribution"
  )

  y_mat <- as.matrix(y)
  p <- ncol(y_mat)
  n_row <- nrow(y_mat)
  g_out <- length(out$pii)

  message("\n")
  message("-------------------------------------------------------------")
  message("  Finite mixture modeling of censored and missing data using ")
  message("           ", fam_label)
  message("-------------------------------------------------------------")
  message("\n")
  message("-----------")
  message("  Details  ")
  message("-----------")
  message("Iterations = ", out$iter)
  message("Processing time = ", round(as.numeric(out$time), 4), " ", units(out$time))
  message("Family = ", out$family)
  message("Components = ", g_out)
  message("Row = ", n_row, ", Columns = ", p)
  message("\n")
  message("-------------")
  message("  Estimates  ")
  message("-------------")

  for (j in seq_len(g_out)) {
    muM <- matrix(as.numeric(out$mu[[j]]), ncol = 1L)
    rownames(muM) <- paste0("mu", j, seq_len(p))
    colnames(muM) <- paste0("mu", j)
    print(muM)
    message("\n")
  }

  prefix <- if (out$family == "SN") "alpha" else "sigma"
  header <- if (out$family == "SN") "F" else "Sigma"
  for (k in seq_len(g_out)) {
    a <- out$Sigma[[k]][lower.tri(out$Sigma[[k]], diag = TRUE)]
    b <- matrix(0, p, p)
    b[lower.tri(b, diag = TRUE)] <- a
    b <- round(t(b), digits = 4)
    nm <- paste0(prefix, seq_len(p))
    rownames(b) <- colnames(b) <- nm
    message(header, k)
    print(b)
    message("\n")
  }

  if (out$family == "SN") {
    for (j in seq_len(g_out)) {
      ShM <- matrix(as.numeric(out$shape[[j]]), ncol = 1L)
      rownames(ShM) <- paste0("shape", j, seq_len(p))
      colnames(ShM) <- paste0("Shape", j)
      print(ShM)
      message("\n")
    }
  }

  if (g_out != 1L) {
    PiM <- matrix(out$pii[-g_out], ncol = 1L)
    rownames(PiM) <- paste0("pii_", seq_len(g_out - 1L))
  } else {
    PiM <- matrix(out$pii, ncol = 1L)
    rownames(PiM) <- "pii_1"
  }
  colnames(PiM) <- "Pi"
  print(PiM)
  message("\n")

  if (out$family == "t") {
    Nu <- matrix(out$nu, ncol = 1L)
    rownames(Nu) <- paste0("nu_", seq_len(g_out))
    colnames(Nu) <- "Nu"
    print(Nu)
    message("\n")
  }

  if (isTRUE(cal.im)) {
    message("---------------------------")
    message("  Standard Error (SE)      ")
    message("---------------------------")
    MM <- data.frame(SE = out$MI)
    print(MM)
    message("\n")
  }

  if (isTRUE(criteria)) {
    message("----------------------------")
    message("  Model selection criteria  ")
    message("----------------------------")
    critFin <- round(matrix(c(out$logLik, out$aic, out$bic, out$edc), nrow = 1L), digits = 3)
    dimnames(critFin) <- list("Value", c("Loglik", "AIC", "BIC", "EDC"))
    print(critFin)
  }

  res <- list(
    group = out$group, yest = out$yest, family = out$family, SE = out$MI,
    iter = out$iter, mu = out$mu, Sigma = out$Sigma, pii = out$pii, time = out$time
  )
  if (out$family == "SN") {
    res$Gamma <- out$Gamma
    res$shape <- out$shape
  }
  if (out$family == "t") {
    res$nu <- out$nu
  }
  if (isTRUE(criteria)) {
    res$loglik <- out$logLik
    res$aic <- out$aic
    res$bic <- out$bic
    res$edc <- out$edc
  }

  cls <- switch(out$family,
    SN     = "FM-MSNC",
    Normal = "FM-MNC",
    t      = "FM-MtC"
  )
  obj.out <- list(res = res)
  class(obj.out) <- cls
  obj.out
}
