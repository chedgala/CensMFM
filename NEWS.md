# News for package CensMFM

## CensMFM 3.2 (2026-12-29)

* **Maintainer change:** Christian E. Galarza (`cgalarza88@gmail.com`) takes over maintenance from Francisco H. C. de Alencar (`hildemardealencar@gmail.com`).
* **Simplified dependencies:** Removed direct `mvtnorm` and `tlrmvnmvt` dependencies; all multivariate Normal and Student-t rectangle probabilities are now routed through `MomTrunc::pmvnormt()` (which handles exact C++ bivariate quadrature, checked Fortran `mvtdst` for moderate dimensions, and optimal `log2`-scaled `tlrmvnmvt` crossover for higher dimensions or non-integer degrees of freedom). Added `testthat` edition 3 tests.
* **Major performance optimization:**
  * Computed the `n x g` weighted mixture density matrix once per EM iteration instead of `g + 1` times.
  * Vectorized all uncensored observations in `fit.FMMSNC()`, `dmvNCens()`, `VerCensSN()`, `dmvTCens()`, `denMN()`, `denMT()`, `denMSN()`, and `rMSN()` via Cholesky/BLAS helpers.
  * Hoisted matrix decompositions (`sqrtm()`, inverses, derivative bases) outside observation loops and skipped negligible censored component weights (`Zij[i, j] < 1e-14`).
  * Replaced `kronecker(Zij[, w], Sigma[[w]])` under `uni.Gama = TRUE` with an exact weighted matrix average once per iteration.
  * Eliminated `rbind()` growth inside `rMMSN()` and `imm.msnc.new()`.
* **Bug fixes & numerical stability:**
  * Fixed `type = "shitfed"` crash in `imm.msnc.new()` for `family = "t"` with `cal.im = TRUE`.
  * Fixed missing observed and cross-product blocks in `uyy` for partially censored `family = "Normal"` standard errors.
  * Fixed swapped `shape`/`alpha` standard-error labels for `family = "SN"` and broken `g >= 4` column ordering for `Normal`/`t` in `imm.msnc.new()`.
  * Fixed mid-M-step component sorting and `pii[g]` updating inside `for (j in 1:g)` in `fit.EM.MSNC()`.
  * Fixed `lkante = 1` early-stop risk, `count <= iter.max` off-by-one, overwritten `yest` (now posterior-weighted), ignored `kmeans.param`, `gamma()` overflow in `denMT()`, `log2` probability ratios in `t` EM/IM, and `drop = FALSE` on 1-row/1-column submatrices.
  * Fixed hardcoded skew-normal header in `fit.FMMSNC()`, floating-point `sum(pii) != 1` and `G[r] == 0` crash in `rMMSN()`, and missing `nu` extraction in `rMMSN.contour()`.
  * Refactored `R/` into 7 modular files and cleaned up tracked `.Rproj.user`/`.RData`/`.Rhistory` clutter and `man/*.Rd` typos.

## CensMFM 3.1 (2024-05-14)

* Previous CRAN release.
