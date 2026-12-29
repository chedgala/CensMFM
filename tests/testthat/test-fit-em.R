test_that("fit.FMMSNC runs across Normal, SN, and t with censoring and missingness", {
  mu <- list(c(-3, -4), c(2, 2))
  S <- list(matrix(c(3, 1, 1, 4.5), 2, 2), matrix(c(2, 1, 1, 3.5), 2, 2))
  sh <- list(c(-2, 2), c(-3, 4))
  pii <- c(0.6, 0.4)

  set.seed(654678)
  dat <- rMMSN(n = 80, pii = pii, mu = mu, Sigma = S, shape = sh,
               percent = c(0.1, 0.2), each = TRUE, family = "SN")
  cc <- dat$cc; y <- dat$y
  LI <- cc; LS <- cc
  LI[cc == 1] <- -Inf; LS[cc == 1] <- y[cc == 1]

  # Normal (left-censored)
  fit_n <- suppressMessages(fit.FMMSNC(cc, LI, LS, y, mu = mu, Sigma = S, pii = pii,
                                       g = 2, get.init = FALSE, family = "Normal",
                                       error = 1e-3, iter.max = 20))
  expect_s3_class(fit_n, "FM-MNC")
  expect_true(is.finite(fit_n$res$loglik))
  expect_equal(sum(fit_n$res$pii), 1, tolerance = 1e-10)
  expect_lte(fit_n$res$iter, 20L)

  # Student-t (left-censored)
  fit_t <- suppressMessages(fit.FMMSNC(cc, LI, LS, y, mu = mu, Sigma = S, pii = pii,
                                       nu = c(4, 5), g = 2, get.init = FALSE, family = "t",
                                       error = 1e-3, iter.max = 15))
  expect_s3_class(fit_t, "FM-MtC")
  expect_true(is.finite(fit_t$res$loglik))
  expect_equal(sum(fit_t$res$pii), 1, tolerance = 1e-10)

  # Skew-Normal (left-censored)
  fit_sn <- suppressMessages(fit.FMMSNC(cc, LI, LS, y, mu = mu, Sigma = S, shape = sh,
                                        pii = pii, g = 2, get.init = FALSE, family = "SN",
                                        error = 1e-3, iter.max = 10))
  expect_s3_class(fit_sn, "FM-MSNC")
  expect_true(is.finite(fit_sn$res$loglik))
  expect_equal(sum(fit_sn$res$pii), 1, tolerance = 1e-10)

  # Header prints correct family (no longer hardcoded skew-normal)
  msgs <- testthat::capture_messages(
    fit.FMMSNC(cc, LI, LS, y, mu = mu, Sigma = S, pii = pii, g = 2,
               get.init = FALSE, family = "Normal", error = 1e-2, iter.max = 3)
  )
  expect_true(any(grepl("multivariate normal distribution", msgs)))

  # Missing data + uni.Gama = TRUE + kmeans.param respected
  set.seed(99)
  y_mis <- y
  miss <- matrix(runif(length(y)), nrow(y), ncol(y)) < 0.15
  y_mis[miss] <- NA
  cc_m <- ifelse(miss, 1, 0)
  LI_m <- cc_m; LS_m <- cc_m
  LI_m[cc_m == 1] <- -Inf; LS_m[cc_m == 1] <- Inf
  fit_uni <- suppressMessages(
    fit.FMMSNC(cc_m, LI_m, LS_m, y_mis, g = 2, get.init = TRUE, family = "Normal",
               uni.Gama = TRUE, error = 1e-3, iter.max = 10,
               kmeans.param = list(iter.max = 20, n.start = 3, algorithm = "Hartigan-Wong"))
  )
  expect_equal(fit_uni$res$Sigma[[1]], fit_uni$res$Sigma[[2]], tolerance = 1e-12)
  expect_true(is.finite(fit_uni$res$loglik))
})

test_that("fit.FMMSNC works for single component g=1 and uni.Gama=TRUE for SN", {
  set.seed(7)
  S <- matrix(c(2, 0.5, 0.5, 2), 2, 2)
  y <- rMSN(60, c(0, 0), S, c(1, -1))
  cc <- matrix(0, 60, 2); LI <- cc; LS <- cc
  fit1 <- suppressMessages(fit.FMMSNC(cc, LI, LS, y, g = 1, get.init = TRUE,
                                      family = "Normal", error = 1e-3, iter.max = 10))
  expect_equal(fit1$res$pii, 1)
  expect_true(is.finite(fit1$res$loglik))

  fit_sn_uni <- suppressMessages(
    fit.FMMSNC(cc, LI, LS, y, mu = list(c(-1, -1), c(1, 1)),
               Sigma = list(S, S), shape = list(c(1, 0), c(-1, 0)),
               pii = c(0.6, 0.4), g = 2, get.init = FALSE,
               family = "SN", uni.Gama = TRUE, error = 1e-3, iter.max = 5)
  )
  expect_equal(fit_sn_uni$res$Gamma[[1]], fit_sn_uni$res$Gamma[[2]], tolerance = 1e-12)
})
