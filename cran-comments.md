# pammtools 0.8.2

This release fixes the errors on the CRAN check pages
(issues need fixing before 2027-01-09).
`tidy_smooth2d()`, and through it the `gg_tensor()` example and three tests, called `purrr::cross_df()`, which is defunct in the current purrr release.
It now uses `tidyr::expand_grid()`.

The release also contains bug fixes for `as_ped()` with time-dependent covariates on competing risks data and a new `geom` argument for `gg_slice()`; see NEWS.md.

## R CMD check results

0 errors | 0 warnings | 0 notes

## Test environments

* local: Ubuntu 24.04, R 4.6.2

## Reverse dependencies

pammtools is a Suggested dependency for all of its reverse dependencies.
