# Exported simulation and visualization API: rMSN, rMMSN, rMMSN.contour

# Vectorized multivariate Skew-Normal (and Normal) generator
rMSN <- function(n, mu, Sigma, shape) {
  mu <- as.numeric(mu)
  shape <- as.numeric(shape)
  Sigma <- .sym(Sigma)
  p <- length(mu)
  if (!is.numeric(n) || length(n) != 1L || n < 0 || n %% 1 != 0) {
    stop("n must be a non-negative integer.", call. = FALSE)
  }
  n <- as.integer(n)
  if (n == 0L) return(matrix(numeric(0), nrow = 0L, ncol = p))

  SS <- .sqrtm(Sigma)
  Z <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  if (all(shape == 0)) {
    Y <- Z %*% t(SS)
  } else {
    delta <- shape / sqrt(1 + sum(shape^2))
    S_orth <- .sqrtm(diag(p) - tcrossprod(delta))
    T_abs <- abs(stats::rnorm(n))
    # Row i: mu + SS %*% (delta * T_abs[i] + S_orth %*% Z[i, ])
    A <- SS %*% S_orth
    b <- as.numeric(SS %*% delta)
    Y <- Z %*% t(A) + tcrossprod(T_abs, b)
  }
  sweep(Y, 2L, mu, "+")
}

rMMSN <- function(n = NULL, mu = NULL, Sigma = NULL, shape = NULL,
                  percent = NULL, each = FALSE, pii = NULL, family = "SN") {
  if (!is.character(family) || length(family) != 1L || !(family %in% c("Normal", "SN"))) {
    stop(paste("Family", family, "not recognized.\n"), call. = FALSE)
  }
  if (is.null(n) || !is.numeric(n) || length(n) != 1L || n < 1 || n %% 1 != 0) {
    stop("n must be a positive integer.", call. = FALSE)
  }
  n <- as.integer(n)
  if (is.null(pii) || !is.numeric(pii) || any(!is.finite(pii)) || any(pii < 0) || abs(sum(pii) - 1) > 1e-6) {
    stop("Sum of pii different of one.", call. = FALSE)
  }
  pii <- as.numeric(pii) / sum(pii)
  g <- length(pii)
  if (is.null(mu) || length(mu) != g || is.null(Sigma) || length(Sigma) != g) {
    stop("mu and Sigma must be lists of length length(pii).", call. = FALSE)
  }
  if (family == "SN" && (is.null(shape) || length(shape) != g)) {
    stop("shape must be a list of length length(pii) for family = 'SN'.", call. = FALSE)
  }
  if (is.null(percent) || !is.numeric(percent) || any(!is.finite(percent)) || any(percent < 0 | percent > 1)) {
    stop("percent must contain values in [0, 1].", call. = FALSE)
  }
  if (isTRUE(each)) {
    if (length(percent) != g) stop("percent must have length equal to the number of components when each = TRUE.", call. = FALSE)
  } else {
    if (length(percent) != 1L) stop("percent must have length 1 when each = FALSE.", call. = FALSE)
  }

  p <- length(mu[[1L]])
  w <- stats::rmultinom(n, size = 1L, prob = pii)
  G_cnt <- rowSums(w)
  z <- matrix(0, nrow = n, ncol = p)
  h <- matrix(0, nrow = n, ncol = p)
  G_vec <- rep(seq_len(g), G_cnt)

  row_pos <- 1L
  if (sum(percent) > 0) {
    if (isTRUE(each)) {
      cutof <- matrix(NA_real_, nrow = 1L, ncol = g)
      for (r in seq_len(g)) {
        nr <- G_cnt[r]
        if (nr == 0L) next
        sh_r <- if (family == "Normal") numeric(p) else shape[[r]]
        yr <- rMSN(n = nr, mu = mu[[r]], Sigma = Sigma[[r]], shape = sh_r)
        if (percent[r] > 0) {
          aa <- sort(as.numeric(yr))
          k_idx <- max(1L, min(length(aa), ceiling(percent[r] * length(aa))))
          cutof[1L, r] <- aa[k_idx]
          ccr <- (yr < cutof[1L, r]) + 0
          yr[ccr == 1] <- cutof[1L, r]
        } else {
          ccr <- matrix(0, nrow = nr, ncol = p)
        }
        idx <- row_pos:(row_pos + nr - 1L)
        z[idx, ] <- yr
        h[idx, ] <- ccr
        row_pos <- row_pos + nr
      }
    } else {
      for (r in seq_len(g)) {
        nr <- G_cnt[r]
        if (nr == 0L) next
        sh_r <- if (family == "Normal") numeric(p) else shape[[r]]
        idx <- row_pos:(row_pos + nr - 1L)
        z[idx, ] <- rMSN(n = nr, mu = mu[[r]], Sigma = Sigma[[r]], shape = sh_r)
        row_pos <- row_pos + nr
      }
      aa <- sort(as.numeric(z))
      k_idx <- max(1L, min(length(aa), ceiling(percent * length(aa))))
      cutof <- aa[k_idx]
      h <- (z < cutof) + 0
      z[h == 1] <- cutof
    }
    return(list(y = z, cc = h, G = G_vec, cutoff = cutof))
  } else {
    for (r in seq_len(g)) {
      nr <- G_cnt[r]
      if (nr == 0L) next
      sh_r <- if (family == "Normal") numeric(p) else shape[[r]]
      idx <- row_pos:(row_pos + nr - 1L)
      z[idx, ] <- rMSN(n = nr, mu = mu[[r]], Sigma = Sigma[[r]], shape = sh_r)
      row_pos <- row_pos + nr
    }
    return(list(y = z, G = G_vec))
  }
}

rMMSN.contour <- function(model = NULL, y = NULL, mu = NULL, Sigma = NULL,
                          shape = NULL, nu = NULL, pii = NULL, Zij = NULL,
                          contour = FALSE, hist.Bin = 30, contour.Bin = 10,
                          slice = 100, col.names = NULL,
                          length.x = c(0.5, 0.5), length.y = c(0.5, 0.5),
                          family = "SN") {
  dens <- g <- x <- x1 <- x2 <- NULL

  if (!is.character(family) || length(family) != 1L || !(family %in% c("Normal", "SN", "t"))) {
    stop(paste("Family", family, "not recognized.\n"), call. = FALSE)
  }

  if (is.null(model)) {
    if (is.null(mu) || is.null(Sigma) || is.null(pii) || is.null(Zij) || is.null(y)) {
      stop("When model is NULL, y, mu, Sigma, pii, and Zij must be supplied.", call. = FALSE)
    }
    if (length(mu) != length(pii) || length(Sigma) != length(pii)) {
      stop("Parameters have not conforming size.", call. = FALSE)
    }
    if (family == "SN" && (is.null(shape) || length(shape) != length(pii))) {
      stop("Parameters have not conforming size.", call. = FALSE)
    }
    if (family == "t" && (is.null(nu) || length(nu) != length(pii))) {
      stop("For family = 't', nu must be a vector of length length(pii).", call. = FALSE)
    }
    if (abs(sum(pii) - 1) > 1e-6) stop("Sum of pii different of one.", call. = FALSE)
  } else {
    y <- model$res$yest
    Zij <- model$res$group
    mu <- model$res$mu
    family <- model$res$family
    if (family == "SN") {
      Sigma <- lapply(model$res$Sigma, function(S) .sym(S %*% S))
      shape <- model$res$shape
    } else {
      Sigma <- model$res$Sigma
    }
    if (family == "t") nu <- model$res$nu
    pii <- model$res$pii
  }

  y <- as.matrix(y)
  if (!is.null(col.names)) {
    if (length(col.names) != ncol(y)) {
      stop("col.names must be the same length as ncol(y).\n", call. = FALSE)
    }
    colnames(y) <- col.names
  }

  p <- ncol(y)
  if (isTRUE(contour) && p != 2L) {
    stop("The contour function is only appropriate for the bivariate analysis.\n", call. = FALSE)
  }

  graphc <- list()
  cont1 <- 1L
  cont2 <- 1L
  aux.grap1 <- .seq_r(p, 1, p)
  aux.grap2 <- setdiff(seq_len(max(aux.grap1)), aux.grap1)

  for (i1 in seq_len(p)) {
    for (i2 in i1:p) {
      lim.mim.x <- min(y[, i1]) - length.x[1L]
      lim.max.x <- max(y[, i1]) + length.x[2L]
      lim.mim.y <- min(y[, i2]) - length.y[1L]
      lim.max.y <- max(y[, i2]) + length.y[2L]

      if (i1 == i2) {
        df.hist <- data.frame(x = y[, cont1], g = as.factor(Zij))
        df.hist$title <- if (is.null(colnames(y))) paste0("y", cont1) else colnames(y)[cont1]
        graphc[[aux.grap1[cont1]]] <- ggplot2::ggplot(df.hist, ggplot2::aes(x = x, color = g)) +
          ggplot2::geom_histogram(fill = "gray", alpha = 0.5, position = "identity", bins = hist.Bin) +
          ggplot2::labs(x = "", y = "") +
          ggplot2::theme_bw(base_size = 12) +
          ggplot2::theme(legend.position = "none", panel.grid.major = ggplot2::element_blank(),
                         panel.grid.minor = ggplot2::element_blank(), panel.background = ggplot2::element_blank()) +
          ggplot2::facet_grid(. ~ title)
        cont1 <- cont1 + 1L
      } else {
        df <- data.frame(x = y[, i1], y = y[, i2], g = Zij)
        lbl_x <- if (is.null(colnames(y))) paste0("y", i1) else colnames(y)[i1]
        lbl_y <- if (is.null(colnames(y))) paste0("y", i2) else colnames(y)[i2]
        plt <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
          ggplot2::geom_point(ggplot2::aes(shape = factor(g), color = factor(g)), size = 1) +
          ggplot2::labs(x = lbl_x, y = lbl_y) +
          ggplot2::theme_bw(base_size = 12) +
          ggplot2::coord_cartesian(xlim = c(lim.mim.x, lim.max.x), ylim = c(lim.mim.y, lim.max.y)) +
          ggplot2::theme(legend.position = "none", panel.grid.major = ggplot2::element_blank(),
                         panel.grid.minor = ggplot2::element_blank(), panel.background = ggplot2::element_blank())

        if (isTRUE(contour) && p == 2L) {
          d1.SN <- expand.grid(
            x1 = seq(lim.mim.x, lim.max.x, length.out = slice),
            x2 = seq(lim.mim.y, lim.max.y, length.out = slice)
          )
          grid_mat <- as.matrix(d1.SN)
          d1.SN$dens <- as.numeric(switch(family,
            SN     = mixedMSN(y = grid_mat, pii = pii, mu = mu, Sigma = Sigma, shape = shape),
            Normal = mixedMN(y = grid_mat, pii = pii, mu = mu, Sigma = Sigma),
            t      = mixedMT(y = grid_mat, pii = pii, mu = mu, Sigma = Sigma, nu = nu)
          ))
          plt <- plt + ggplot2::geom_contour(data = d1.SN, ggplot2::aes(x1, x2, z = dens),
                                             colour = "gray50", bins = contour.Bin)
        }
        graphc[[aux.grap2[cont2]]] <- plt
        cont2 <- cont2 + 1L
      }
    }
  }

  Ma <- matrix(seq_len(p^2), p, p, byrow = FALSE)
  Ma[upper.tri(Ma)] <- NA
  gridExtra::grid.arrange(
    grobs = graphc,
    widths = rep(p, p),
    heights = rep(p, p),
    layout_matrix = Ma
  )
}
