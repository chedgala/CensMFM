test_that("vectorized rMSN and rMMSN handle Normal, SN, n=0, and zero-count groups", {
  set.seed(123)
  mu <- c(-2, 3)
  S <- matrix(c(2, 0.7, 0.7, 3), 2, 2)
  sh <- c(-2, 3)

  expect_equal(dim(rMSN(0, mu, S, sh)), c(0L, 2L))
  x_sn <- rMSN(2000, mu, S, sh)
  expect_equal(dim(x_sn), c(2000L, 2L))
  expect_true(all(is.finite(x_sn)))

  # Check theoretical SN mean: mu + sqrt(2/pi) * SS %*% delta
  delta <- sh / sqrt(1 + sum(sh^2))
  SS <- CensMFM:::.sqrtm(S)
  theo_mean <- mu + sqrt(2 / pi) * as.numeric(SS %*% delta)
  expect_lt(max(abs(colMeans(x_sn) - theo_mean)), 0.15)

  # rMMSN with extreme weight so one group has 0 draws
  set.seed(42)
  d0 <- rMMSN(n = 20, mu = list(c(0, 0), c(5, 5)), Sigma = list(diag(2), diag(2)),
              shape = list(c(1, 0), c(0, 1)), percent = c(0.1, 0.1), each = TRUE,
              pii = c(1.0, 0.0), family = "SN")
  expect_equal(dim(d0$y), c(20L, 2L))
  expect_true(all(is.finite(d0$y)))
})

test_that("vectorized density helpers match MomTrunc::dmvESN and handle large nu", {
  mu <- c(-1, 2)
  S <- matrix(c(3, 1, 1, 4.5), 2, 2)
  sh <- c(-2, 2)
  X <- matrix(c(-2, 0, 1, 3, -1, 2), ncol = 2, byrow = TRUE)

  got_sn <- as.numeric(CensMFM:::denMSN(X, mu, S, sh))
  ref_sn <- vapply(seq_len(nrow(X)), function(i) {
    MomTrunc::dmvESN(x = X[i, ], mu = mu, Sigma = S, lambda = sh, tau = 0)
  }, numeric(1L))
  expect_equal(got_sn, ref_sn, tolerance = 1e-10)

  # Large nu previously overflowed gamma() in denMT()
  got_t_big <- as.numeric(CensMFM:::denMT(X, mu, S, nu = 500))
  got_n <- as.numeric(CensMFM:::denMN(X, mu, S))
  expect_true(all(is.finite(got_t_big)))
  expect_equal(got_t_big, got_n, tolerance = 1e-2)
})

test_that("rMMSN.contour works for SN, Normal, and Student-t without errors", {
  set.seed(11)
  mu <- list(c(-2, -2), c(2, 2))
  S <- list(matrix(c(2, 0.5, 0.5, 2), 2, 2), matrix(c(2, -0.5, -0.5, 2), 2, 2))
  sh <- list(c(-1, 1), c(1, -1))
  d <- rMMSN(n = 60, mu = mu, Sigma = S, shape = sh, percent = 0, pii = c(0.5, 0.5), family = "SN")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_no_error(rMMSN.contour(y = d$y, mu = mu, Sigma = S, shape = sh, pii = c(0.5, 0.5),
                                Zij = d$G, contour = TRUE, slice = 20, family = "SN"))
  expect_no_error(rMMSN.contour(y = d$y, mu = mu, Sigma = S, pii = c(0.5, 0.5),
                                Zij = d$G, contour = TRUE, slice = 20, family = "Normal"))
  expect_no_error(rMMSN.contour(y = d$y, mu = mu, Sigma = S, nu = c(4, 5), pii = c(0.5, 0.5),
                                Zij = d$G, contour = TRUE, slice = 20, family = "t"))
})
