test_that("fit.FMMSNC validates inputs cleanly under R >= 4.2", {
  y <- matrix(rnorm(40), 20, 2)
  cc <- matrix(0, 20, 2)
  LI <- cc; LS <- cc

  expect_error(fit.FMMSNC(cc, LI, LS, y, g = 2, family = "Bad"), "not recognized")
  expect_error(fit.FMMSNC(cc, LI, LS, y, g = 0, family = "Normal"), "positive integer")
  expect_error(fit.FMMSNC(cc[-1, ], LI, LS, y, g = 2, family = "Normal"), "same dimensions")
  expect_error(fit.FMMSNC(cc, LI, LS, y, g = 2, family = "t", nu = NULL), "positive numeric vector")
  expect_error(fit.FMMSNC(cc, LI, LS, y, g = 2, family = "t", nu = c(4, -1)), "positive numeric vector")
  expect_error(
    fit.FMMSNC(cc, LI, LS, y, mu = list(c(0, 0), c(1, 1)),
               Sigma = list(diag(2), diag(2)), pii = c(0.4, 0.4),
               g = 2, get.init = FALSE, family = "Normal"),
    "summing to 1"
  )
  expect_error(
    fit.FMMSNC(cc, LI, LS, y, g = 2, family = "Normal", error = 0),
    "positive numeric scalar"
  )
})

test_that("rMMSN and rMMSN.contour validate arguments cleanly", {
  mu <- list(c(0, 0), c(2, 2))
  S <- list(diag(2), diag(2))
  sh <- list(c(1, -1), c(-1, 1))

  # Floating-point sum(pii) == 1 accepted (0.1 + 0.2 + 0.7)
  set.seed(1)
  res_fp <- rMMSN(n = 30, mu = list(c(0, 0), c(1, 1), c(2, 2)),
                  Sigma = list(diag(2), diag(2), diag(2)),
                  shape = list(c(0, 0), c(0, 0), c(0, 0)),
                  percent = 0, pii = c(0.1, 0.2, 0.7), family = "Normal")
  expect_equal(dim(res_fp$y), c(30L, 2L))

  expect_error(rMMSN(n = 10, mu = mu, Sigma = S, shape = sh, percent = 1.5, pii = c(0.5, 0.5)), "in \\[0, 1\\]")
  expect_error(rMMSN(n = 10, mu = mu, Sigma = S, shape = sh, percent = c(0.1, 0.2), each = FALSE, pii = c(0.5, 0.5)), "length 1")
  expect_error(rMMSN(n = 10, mu = mu, Sigma = S, shape = sh, percent = 0.1, each = TRUE, pii = c(0.5, 0.5)), "length equal")
  expect_error(rMMSN.contour(y = matrix(rnorm(20), 10, 2), mu = mu, Sigma = S, pii = c(0.5, 0.5),
                             Zij = rep(1:2, 5), family = "t", nu = NULL), "nu must be")
})
