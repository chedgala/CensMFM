# CensMFM

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/CensMFM)](https://CRAN.R-project.org/package=CensMFM)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/CensMFM)](https://CRAN.R-project.org/package=CensMFM)
[![License: GPL (>= 2)](https://img.shields.io/badge/License-GPL%20%28%3E%3D%202%29-blue.svg)](https://www.gnu.org/licenses/gpl-2.0)
<!-- badges: end -->

`CensMFM` fits **finite mixture models for multivariate censored and/or missing data** under the Normal, Student-*t*, and Skew-Normal distributions using an EM-type algorithm, with asymptotic standard errors via the empirical information matrix, random data generation, and pairwise scatter/contour visualization. It implements the methodology introduced by **de Alencar, Galarza, Matos, and Lachos (2022)** ([doi:10.1007/s11634-021-00448-5](https://doi.org/10.1007/s11634-021-00448-5)) and complements **Lachos, Moreno, Chen, and Cabral (2017)** ([doi:10.1016/j.jmva.2017.05.005](https://doi.org/10.1016/j.jmva.2017.05.005)).

Multivariate truncated normal, Student-*t*, and extended skew-normal probabilities and moments are powered by [`MomTrunc`](https://CRAN.R-project.org/package=MomTrunc) (`>= 6.1.0`) via `MomTrunc::pmvnormt()`, `MomTrunc::pmvESN()`, and `MomTrunc::meanvarTMD()`.

## Functions at a Glance

| Function | Purpose |
| :--- | :--- |
| `fit.FMMSNC()` | Fit finite mixtures of censored and/or missing multivariate Normal, Student-*t*, or Skew-Normal distributions with optional empirical information matrix SEs (`cal.im = TRUE`) and model selection criteria (`AIC`, `BIC`, `EDC`). |
| `rMMSN()` | Generate random samples from a finite mixture of multivariate Normal or Skew-Normal distributions with global or per-group left censoring. |
| `rMSN()` | Generate random samples from a single multivariate Skew-Normal (or Normal when `shape = 0`) distribution. |
| `rMMSN.contour()` | Produce pairwise scatter plots, diagonal histograms, and (for $p = 2$) density contours from either a fitted `fit.FMMSNC()` object or known parameters. |

## Installation

```r
# Install the released version from CRAN
install.packages("CensMFM")

# Or install the development version from GitHub
# install.packages("remotes")
remotes::install_github("chedgala/CensMFM")
```

---

## Tutorial

### 1. Simulate Multivariate Censored Mixture Data

Use `rMMSN()` to generate a 2-component bivariate Skew-Normal mixture (`n = 200`, `p = 2`) with 10% and 20% left censoring per group (`each = TRUE`), and `rMSN()` for a single multivariate Skew-Normal sample:

```r
library(CensMFM)

# Single multivariate Skew-Normal draw
set.seed(42)
X <- rMSN(n = 500, mu = c(-1, 2), Sigma = matrix(c(2, 0.8, 0.8, 3), 2, 2), shape = c(-2, 3))
round(colMeans(X), 3)
#> [1] -1.458  2.902

# 2-component bivariate censored Skew-Normal mixture
mu    <- list(c(-3, -4), c(2, 2))
Sigma <- list(matrix(c(3, 1, 1, 4.5), 2, 2), matrix(c(2, 1, 1, 3.5), 2, 2))
shape <- list(c(-2, 2), c(-3, 4))
pii   <- c(0.6, 0.4)

set.seed(654678)
dat <- rMMSN(
  n = 200, pii = pii, mu = mu, Sigma = Sigma, shape = shape,
  percent = c(0.10, 0.20), each = TRUE, family = "SN"
)

dim(dat$y)
#> [1] 200   2
sum(dat$cc)  # 56 of 400 entries (14.0%) left-censored
#> [1] 56
table(dat$G)
#>   1   2
#> 114  86
```

### 2. Encode Censoring and Missing Values (`cc`, `LI`, `LS`)

Every entry `(i, j)` of the response matrix `y` is described by the indicator matrix `cc` (`0` = observed, `1` = censored/missing) together with lower (`LI`) and upper (`LS`) limit matrices:

| Observation type | `cc[i, j]` | `LI[i, j]` | `LS[i, j]` | `y[i, j]` |
| :--- | :---: | :---: | :---: | :---: |
| Observed | `0` | any (ignored) | any (ignored) | observed value |
| Left-censored at $c$ | `1` | `-Inf` | $c$ | $c$ |
| Right-censored at $c$ | `1` | $c$ | `+Inf` | $c$ |
| Interval-censored in $[a, b]$ | `1` | $a$ | $b$ | any finite placeholder |
| Missing (`NA`) | `1` | `-Inf` | `+Inf` | `NA` |

For the left-censored dataset generated above:

```r
cc <- dat$cc
LI <- cc
LS <- cc
LI[cc == 1] <- -Inf
LS[cc == 1] <- dat$y[cc == 1]
```

### 3. Fit Models and Compare Families

Fit Normal (`"Normal"`), Student-*t* (`"t"`), and Skew-Normal (`"SN"`) mixtures and compare them via `loglik`, `aic`, `bic`, and `edc`. Setting `cal.im = TRUE` computes asymptotic standard errors via the empirical information matrix.

```r
fit_n <- fit.FMMSNC(
  cc, LI, LS, dat$y, mu = mu, Sigma = Sigma, pii = pii,
  g = 2, get.init = FALSE, criteria = TRUE, family = "Normal",
  error = 1e-5, iter.max = 350, cal.im = FALSE
)

fit_t <- fit.FMMSNC(
  cc, LI, LS, dat$y, mu = mu, Sigma = Sigma, pii = pii, nu = c(4, 5),
  g = 2, get.init = FALSE, criteria = TRUE, family = "t",
  error = 1e-5, iter.max = 350, cal.im = FALSE
)

fit_sn <- fit.FMMSNC(
  cc, LI, LS, dat$y, mu = mu, Sigma = Sigma, shape = shape, pii = pii,
  g = 2, get.init = FALSE, criteria = TRUE, family = "SN",
  error = 1e-5, iter.max = 350, cal.im = TRUE
)
```

> **Note on parameterization:** For `family = "SN"`, `fit_sn$res$Sigma[[j]]` stores the symmetric square-root matrix $F_j = \Sigma_j^{1/2}$ (labeled `alpha` in the printed output and SE vector), so the estimated scale matrix is $\hat{\Sigma}_j = F_j F_j$. `rMMSN.contour(model = fit_sn, ...)` reconstructs $\hat{\Sigma}_j$ automatically.

Model comparison on the simulated left-censored Skew-Normal dataset:

| Family | Iter | Log-Lik | AIC | BIC | EDC |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Normal` | 6 | -751.37 | 1524.74 | 1561.02 | 1533.85 |
| `Student-t` (`nu = c(4, 5)`) | 8 | -759.44 | 1540.87 | 1577.16 | 1549.99 |
| `Skew-Normal` | 60 | **-743.62** | **1517.24** | 1566.71 | **1529.66** |

Inspect parameter estimates, standard errors (`fit_sn$res$SE$MI`), and clustering accuracy:

```r
round(fit_sn$res$pii, 4)
#> [1] 0.6182 0.3818
round(fit_sn$res$mu[[1]], 4)
#> [1] -3.2061 -4.3754
round(fit_sn$res$shape[[1]], 4)
#> [1] -2.7961  3.4943
round(fit_sn$res$Sigma[[1]] %*% fit_sn$res$Sigma[[1]], 4)  # Sigma_1 = F_1 F_1
#>        [,1]   [,2]
#> [1,] 2.6540 0.6003
#> [2,] 0.6003 5.7100

round(fit_sn$res$SE$MI, 4)
#>     mu1_1     mu1_2 alpha1_11 alpha1_12 alpha1_22  shape1_1  shape1_2
#>    0.3902    0.4935    0.2281    0.1436    0.4739    1.7256    2.4302
#>     mu2_1     mu2_2 alpha2_11 alpha2_12 alpha2_22  shape2_1  shape2_2
#>    0.3710    0.3301    0.1341    0.1841    0.2469    4.1920    6.5057
#>     pii_1
#>    0.0399

# Clustering accuracy against true group labels (up to label switching)
max(mean(fit_sn$res$group == dat$G), mean((3 - fit_sn$res$group) == dat$G))
#> [1] 0.97
```

*(When starting values are unknown, set `get.init = TRUE` and provide `g`; `fit.FMMSNC()` initializes clusters using `kmeans()` with optional `kmeans.param`.)*

### 4. Handling Missing Data (`NA`)

To model missing entries alongside (or instead of) censoring, set `y[missing] <- NA`, `cc[missing] <- 1`, `LI[missing] <- -Inf`, and `LS[missing] <- Inf`. The EM algorithm returns imputed conditional expectations in `fit_mis$res$yest`:

```r
set.seed(123)
y_mis   <- dat$y
missing <- matrix(runif(length(y_mis)), nrow = nrow(y_mis)) < 0.15
y_mis[missing] <- NA

cc_mis <- matrix(0, nrow = nrow(y_mis), ncol = ncol(y_mis))
cc_mis[missing] <- 1
LI_mis <- cc_mis
LS_mis <- cc_mis
LI_mis[cc_mis == 1] <- -Inf
LS_mis[cc_mis == 1] <-  Inf

fit_mis <- fit.FMMSNC(
  cc_mis, LI_mis, LS_mis, y_mis, mu = mu, Sigma = Sigma, shape = shape, pii = pii,
  g = 2, get.init = FALSE, criteria = TRUE, family = "SN",
  error = 1e-5, iter.max = 350, cal.im = FALSE
)

c(loglik = round(fit_mis$res$loglik, 2), iter = fit_mis$res$iter)
#>  loglik    iter
#> -655.64  196.00

round(head(fit_mis$res$yest), 4)  # Row 6, col 1 was missing and imputed
#>         [,1]    [,2]
#> [1,] -5.7733 -5.8015
#> [2,] -5.2460 -5.8015
#> [3,] -5.8015 -3.1109
#> [4,] -5.3077 -5.8015
#> [5,] -4.1717 -4.2509
#> [6,] -3.3889 -2.2423
```

### 5. Visualize Clusters and Density Contours

Pass the fitted model directly to `rMMSN.contour()` to display pairwise scatter plots, marginal histograms, and fitted mixture density contours (contours are drawn for $p = 2$):

```r
rMMSN.contour(model = fit_sn, contour = TRUE, col.names = c("Y1", "Y2"), family = "SN")
```

<p align="center">
  <img src="man/figures/README-contour-sn.png" width="75%" alt="Pairwise scatter plot, histograms, and fitted skew-normal density contours from rMMSN.contour()" />
</p>

---

## Citation

If you use `CensMFM` in your research, please cite:

```bibtex
@article{deAlencar2022CensMFM,
  author  = {de Alencar, Francisco H. C. and Galarza, Christian E. and Matos, Larissa A. and Lachos, Victor H.},
  title   = {Finite mixture modeling of censored and missing data using the multivariate skew-normal distribution},
  journal = {Advances in Data Analysis and Classification},
  year    = {2022},
  volume  = {16},
  number  = {3},
  pages   = {521--557},
  doi     = {10.1007/s11634-021-00448-5}
}
```

You can also run `citation("CensMFM")` in R.

## References

* Cabral, C. R. B., Lachos, V. H., & Prates, M. O. (2012). Multivariate mixture modeling using skew-normal independent distributions. *Computational Statistics & Data Analysis*, 56(1), 126–142. [doi:10.1016/j.csda.2011.06.026](https://doi.org/10.1016/j.csda.2011.06.026)
* de Alencar, F. H. C., Galarza, C. E., Matos, L. A., & Lachos, V. H. (2022). Finite mixture modeling of censored and missing data using the multivariate skew-normal distribution. *Advances in Data Analysis and Classification*, 16(3), 521–557. [doi:10.1007/s11634-021-00448-5](https://doi.org/10.1007/s11634-021-00448-5)
* Galarza, C. E., Matos, L. A., Dey, D. K., & Lachos, V. H. (2022). On moments of folded and doubly truncated multivariate extended skew-normal distributions. *Journal of Computational and Graphical Statistics*, 31(2), 455–465. [doi:10.1080/10618600.2021.2000869](https://doi.org/10.1080/10618600.2021.2000869)
* Lachos, V. H., Moreno, E. J. L., Chen, K., & Cabral, C. R. B. (2017). Finite mixture modeling of censored data using the multivariate Student-*t* distribution. *Journal of Multivariate Analysis*, 159, 151–167. [doi:10.1016/j.jmva.2017.05.005](https://doi.org/10.1016/j.jmva.2017.05.005)
* Prates, M. O., Lachos, V. H., & Cabral, C. R. B. (2013). `mixsmsn`: Fitting finite mixture of scale mixture of skew-normal distributions. *Journal of Statistical Software*, 54(12), 1–20. [doi:10.18637/jss.v054.i12](https://doi.org/10.18637/jss.v054.i12)

## Authors & Maintainer

* **Christian E. Galarza** (Author & Maintainer) — `cgalarza88@gmail.com` · [ORCID: 0000-0002-4818-6006](https://orcid.org/0000-0002-4818-6006)
* **Francisco H. C. de Alencar** (Author) — `hildemardealencar@gmail.com`
* **Larissa A. Matos** (Contributor) — `larissa.amatos@gmail.com`
* **Victor H. Lachos** (Contributor) — `hlachos@gmail.com`
