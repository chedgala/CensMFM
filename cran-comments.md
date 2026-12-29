## Release 3.2 (Maintainer Transfer & Optimization)

* **Maintainer change:** Ownership transfers from Francisco H. C. de Alencar
  (`hildemardealencar@gmail.com`) to coauthor Christian E. Galarza
  (`cgalarza88@gmail.com`), as Francisco has left academia.
* Removed direct `mvtnorm` and `tlrmvnmvt` dependencies in favor of
  `MomTrunc::pmvnormt()` (`>= 6.1.0`) and vectorized Cholesky density helpers.
* Fixed standard-error bugs in `family = "t"` (`"shitfed"` typo),
  `family = "Normal"` (partial-censoring blocks in `uyy`), `family = "SN"`
  (swapped `shape`/`alpha` SE labels), and `g >= 4` column ordering.
* Major pure-R EM/density/simulation speedups (single-pass mixture density per
  EM iteration, vectorized uncensored rows, hoisted decompositions, vectorized
  `rMSN()` and contour grids).
* Added a `testthat` edition 3 test suite (`49 / 49` passing).

## R CMD check results

### Win-Builder (`R-devel`)

Checked on Windows Server 2022 x64 (`R Under development (unstable) (2026-12-27 r91164 ucrt)`, GCC 14.3.0, checked `2026-12-29 15:49:15 UTC`, https://win-builder.r-project.org/AI0Ds0H2UJSs):

0 errors | 0 warnings | 1 note

* `checking CRAN incoming feasibility ... NOTE`:
  `New maintainer: Christian E. Galarza <cgalarza88@gmail.com>` (expected
  maintainer transfer from Francisco H. C. de Alencar
  `<hildemardealencar@gmail.com>`).

### Local (`R CMD check --as-cran --run-donttest`)

Windows 11 x64 (R 4.5.0):

0 errors | 0 warnings | 5 notes

* `New maintainer: Christian E. Galarza <cgalarza88@gmail.com>` (expected
  maintainer transfer from Francisco H. C. de Alencar).
* `unable to verify current time` (local network/clock note).
* `Files 'README.md' or 'NEWS.md' cannot be checked without 'pandoc' being installed.`
* `Skipping checking math rendering: package 'V8' unavailable.`
* `Examples with CPU (user + system) or elapsed time > 5s: fit.FMMSNC` (only
  triggered under `--run-donttest`; the long skew-normal examples are inside
  `\donttest{}`).
