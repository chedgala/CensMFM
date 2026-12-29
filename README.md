# CensMFM

`CensMFM` fits finite mixture models for multivariate censored and/or missing data using Normal, Student-t, and Skew-Normal distributions, with empirical information matrix standard errors, data generation, and pairwise scatter/contour plotting.

## Installation

```r
# From CRAN
install.packages("CensMFM")
```

## Example

```r
library(CensMFM)

mu    <- list(c(-3, -4), c(2, 2))
Sigma <- list(matrix(c(3, 1, 1, 4.5), 2, 2), matrix(c(2, 1, 1, 3.5), 2, 2))
shape <- list(c(-2, 2), c(-3, 4))
pii   <- c(0.6, 0.4)

set.seed(654678)
dat <- rMMSN(n = 200, pii = pii, mu = mu, Sigma = Sigma, shape = shape,
             percent = c(0.1, 0.2), each = TRUE, family = "SN")
cc <- dat$cc
LI <- cc; LS <- cc
LI[cc == 1] <- -Inf
LS[cc == 1] <- dat$y[cc == 1]

fit <- fit.FMMSNC(cc, LI, LS, dat$y, mu = mu, Sigma = Sigma, shape = shape,
                  pii = pii, g = 2, get.init = FALSE, family = "SN")
```
