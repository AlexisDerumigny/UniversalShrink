
This is a patch release fixing the signed integer overflow reported by the
UBSAN additional checks (clang-UBSAN, gcc-UBSAN and M1-SAN) in
`src/bell_polynomials.cpp`. The binomial coefficients are now only computed up
to the order that is needed, so that they always fit in a `long long`.

It also fixes the NOTE "Please ensure forceSymbols = TRUE" on native routine
registration, reported by the r-devel-linux-x86_64-fedora checks: the package
now calls `R_forceSymbols(dll, TRUE)` when it is loaded, and calls its native
routine via the registered symbol.

It also removes the warnings that appeared when running the examples:

* "Recycling array of length 1 in array-vector arithmetic is deprecated" in the
  example of `GMV_ridge_shrinkage()`: a 1x1 matrix is now converted to a scalar.
* "m is too large compared to p" in the example of
  `Moore_Penrose_higher_order_shrinkage()`: the example now sets
  `warn_large_m = FALSE`, since it uses a large `m` on purpose.


## Test environments

* Windows 11 (release)
* Windows Server 2025 (release)
* macOS 26.7.2 (release)
* Ubuntu Linux 26.04.1 (devel,release)
* Debian GNU/Linux 12 (release)


## R CMD check results
There were no ERRORs nor WARNINGs nor NOTEs.


## Reverse dependencies
There are no reverse dependencies.
