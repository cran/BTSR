# BTSR 1.1.1 (2026-12-05)

## Bug fixes

- Fixed a bug in `dl.test()` (`src/DLtest.f90`) where reverse array slices
  `ym((i - 1):(i - p))` without a negative stride evaluated as empty/forward
  slices in FORTRAN whenever `p > 1`, yielding incorrect `Cp`/`Kp` statistics
  and p-values. Replaced with `ym((i - p):(i - 1))`, simplified the indicator
  check with `all(zi <= zj)`, moved `rndstart()`/`rndend()` outside the
  bootstrap loop, added input validation for `p >= length(y)` using
  `.stop.with.message()`, explicitly passed `n = as.integer(length(y))`, and
  fixed the documentation return names (`Cp.pval`/`Kp.pval`).
- Fixed a bug with lower and upper bounds for vectors. Now the code stops
  when lower or upper bounds have a different length from the non-fixed
  values.
- Fixed a bug where `BARC.fit`/`BARC.extract` (and `btsr.fit`/`btsr.extract`
  with `model = "BARC"`) with `nu` fixed via `fixed.values` issued the
  warning "only the first string in a char vector used in .Fortran" and
  silently passed character instead of numeric coefficients to FORTRAN.
- Fixed the documentation for the logistic chaotic map, which incorrectly
  stated T(u) = theta(1 - theta); the correct formula is
  T(u) = theta * u * (1 - u).

## Changes and improvements

- `BARC.sim`, `BARC.extract` and `BARC.fit` are now deprecated and kept only
  for backward compatibility. Use `btsr.sim(model = "BARC", ...)`,
  `btsr.extract(model = "BARC", ...)` and `btsr.fit(model = "BARC", ...)`
  instead.
- For `BARC`, link validation (`linkg`) now checks compatibility with the
  distribution's domain whenever the model is not in its "pure" form
  (`alpha != 0`, or `beta` and/or `phi` present), and the default `linkg`
  switches from `"linear"` to `"logit"` in that case. `BARC.sim`,
  `BARC.extract` and `BARC.fit` now default to `linkg = NULL` to pick up
  this model-dependent default. See `arguments.link` for details.
- Internal: refactored the BARC FORTRAN engine into `src/05_chaotic.f90`
  (module `chaotic`) using the shared distribution interface in
  `src/01_distrib.f90`.

## Documentation and maintenance

- Moved `inst/NEWS.md` and `inst/README.md` to `NEWS.md` and `README.md` in
  the package root and expanded `README.md`.
- Updated `inst/REFERENCES.bib` (published title for `pumi2026matsu` and
  BibTeX author separator for `pumi2026artfima`).

# BTSR 1.1.0 (2026-07-24)

- Added the ARTFIMA class.
- Fixed a bug related to setting fixed lags for the `beta` parameter.
- Fixed the warning about Rd files without `\usage`.

# BTSR 1.0.2 (2026-02-03)

- Fixed the expression of `Ed2llk_matsu` for Matsuoka distribution.

# BTSR 1.0.1 (2026-01-22)

- Fixed the signal of `Ed2llk_ul` for Unit-Lindley distribution.
- Fixed a constant in `Ed2llk_uw` for Unit-Weibull distribution.

# BTSR 1.0.0 (2025-06-18)

## Minor changes

- Renamed several modules and moved functions and subroutines for better file
  organization.
- Removed `00_specfun` module; migrated `trigamma` and `psi` to `00_lib_utils`.
  Other functions in `00_specfun` are no longer necessary. The COPYRIGHTS and
  DESCRIPTION files have been updated to reflect the changes.
- Consolidated `03_barfima`, `03_karfima`, `03_garfima`, and `03_uwarfima` into
  a single module named `05_generic`.
- Simplified the internal structure of the `link.btsr` function.

## Major changes

- Rewrote and renamed `01_RNG` to `01_distrib.f90`, now using R's native
  `rand_unif`, `rbeta`, `dbeta`, `rgamma`, and `dgamma`. The COPYRIGHTS and
  DESCRIPTION files have been updated to reflect these changes.
- Modified subroutines in `02_base` to support time-varying `nu`.
- Added input validation and variable conversion functions for backward
  compatibility.
- The `btsr.sim`, `btsr.extract`, and `btsr.fit` functions have been updated
  to support the new models. Regression models can now be easily fitted using
  these functions.
- Fixed parameter initialization typo:
  Old: `sigma2 <- sum(er^2)/((n1 - k) * (dlink)^2)`
  New: `sigma2 <- sum(er^2/((n1 - k) * (dlink)^2))`
- Changed the initialization of `xreg` from zero to the mean of the first
  `p` observations.
- Added a robust covariance calculation method that falls back to the outer
  product of gradients if Hessian calculation fails.

# BTSR 0.1.5 (2023-09-23)

- Added the `"_PACKAGE"` special sentinel to fix the problem related to the fact
  that `@docType package` no longer automatically adds a `-package` alias.
- Temporarily disabled all subroutines that use `integer(kind=8)` (file `01_RNG.f90`).
- Fixed the "not yet implemented: derived type components with non default
  lower bounds" message due to `mag01` component in `01_RNG.f90` file and changed
  subroutines that use this component accordingly.

# BTSR 0.1.4 (2023-01-19)

- Fixed some typos in `src/BTSR_init.c` and added the information about this
  file to `src/Makevars` (this was missing in the last version).
- Internal subroutines to simulate, extract and fit models were modified, but
  this caused no change in the results from previous versions. This change was
  done since using a construction such as `foo <- .check.model(model[1], "extract")`
  and then `.Fortran(foo, ...)` gives an error during the registration process.
  Therefore, we created auxiliary functions for each model.
- Fixed a typo in the FORTRAN subroutine used to predict BARC models. This
  should fix the memory allocation problem found in the last version.

# BTSR 0.1.3 (2023-01-10)

- Added the file `src/BTSR_init.c`.

# BTSR 0.1.2 (2022-11-16)

- `00_lb.f90` was merged with `00_lbfgsb.f90`.
- Added more information to `src/Makevars` in order to setup dependencies for
  parallel make.

# BTSR 0.1.1 (2022-11-10)

- Added explicit dependencies to `src/Makevars` to tell make the constraints on
  the order of compilation.

# BTSR 0.1.0 (2022-11-07)

- First version submitted to CRAN.
