test_that("cal.im = TRUE works for censored Student-t (fixed 'shitfed' typo)", {
  mu <- list(c(-3, -4), c(2, 2))
  S <- list(matrix(c(3, 1, 1, 4.5), 2, 2), matrix(c(2, 1, 1, 3.5), 2, 2))
  sh <- list(c(0, 0), c(0, 0))
  set.seed(123)
  dat <- rMMSN(n = 80, pii = c(0.6, 0.4), mu = mu, Sigma = S, shape = sh,
               percent = c(0.1, 0.1), each = TRUE, family = "Normal")
  cc <- dat$cc; y <- dat$y
  LI <- cc; LS <- cc; LI[cc == 1] <- -Inf; LS[cc == 1] <- y[cc == 1]

  fit_t <- suppressMessages(
    fit.FMMSNC(cc, LI, LS, y, mu = mu, Sigma = S, pii = c(0.6, 0.4),
               nu = c(4, 5), g = 2, get.init = FALSE, family = "t",
               error = 1e-3, iter.max = 5, cal.im = TRUE)
  )
  se_t <- fit_t$res$SE$MI
  expect_equal(length(se_t), 11L)
  expect_true(all(is.finite(se_t) & se_t > 0))
})

test_that("cal.im = TRUE preserves SN label order and handles Normal partial censoring", {
  mu <- list(c(-3, -4), c(2, 2))
  S <- list(matrix(c(3, 1, 1, 4.5), 2, 2), matrix(c(2, 1, 1, 3.5), 2, 2))
  sh <- list(c(-2, 2), c(-3, 4))
  set.seed(456)
  dat <- rMMSN(n = 80, pii = c(0.6, 0.4), mu = mu, Sigma = S, shape = sh,
               percent = c(0.15, 0.15), each = TRUE, family = "SN")
  cc <- dat$cc; y <- dat$y
  LI <- cc; LS <- cc; LI[cc == 1] <- -Inf; LS[cc == 1] <- y[cc == 1]

  # SN SE labels match score vector order: mu, alpha, shape (fixed swapped labels!)
  fit_sn <- suppressMessages(
    fit.FMMSNC(cc, LI, LS, y, mu = mu, Sigma = S, shape = sh, pii = c(0.6, 0.4),
               g = 2, get.init = FALSE, family = "SN",
               error = 1e-3, iter.max = 5, cal.im = TRUE)
  )
  nm_sn <- names(fit_sn$res$SE$MI)
  expect_equal(nm_sn[1:7], c("mu1_1", "mu1_2", "alpha1_11", "alpha1_12", "alpha1_22", "shape1_1", "shape1_2"))
  expect_true(all(is.finite(fit_sn$res$SE$MI) & fit_sn$res$SE$MI > 0))

  # Normal partially censored SE (fixed zeroed observed/cross blocks in uyy)
  fit_n <- suppressMessages(
    fit.FMMSNC(cc, LI, LS, y, mu = mu, Sigma = S, pii = c(0.6, 0.4),
               g = 2, get.init = FALSE, family = "Normal",
               error = 1e-3, iter.max = 5, cal.im = TRUE)
  )
  expect_equal(length(fit_n$res$SE$MI), 11L)
  expect_true(all(is.finite(fit_n$res$SE$MI) & fit_n$res$SE$MI > 0))
})

test_that("cal.im = TRUE works for g = 4 components (previously broken column order)", {
  set.seed(789)
  mu4 <- list(c(-4, -4), c(-4, 4), c(4, -4), c(4, 4))
  S4 <- replicate(4, diag(2), simplify = FALSE)
  sh4 <- replicate(4, c(0, 0), simplify = FALSE)
  d4 <- rMMSN(n = 120, mu = mu4, Sigma = S4, shape = sh4,
              percent = 0, pii = rep(0.25, 4), family = "Normal")
  cc4 <- matrix(0, 120, 2); LI4 <- cc4; LS4 <- cc4
  fit4 <- suppressMessages(
    fit.FMMSNC(cc4, LI4, LS4, d4$y, mu = mu4, Sigma = S4, pii = rep(0.25, 4),
               g = 4, get.init = FALSE, family = "Normal",
               error = 1e-3, iter.max = 5, cal.im = TRUE)
  )
  expect_equal(length(fit4$res$SE$MI), 4 * (2 + 3) + 3)
  expect_equal(tail(names(fit4$res$SE$MI), 3), c("pii_1", "pii_2", "pii_3"))
  expect_true(all(is.finite(fit4$res$SE$MI) & fit4$res$SE$MI > 0))
})
