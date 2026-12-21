
This is a patch release fixing the signed integer overflow reported by the
UBSAN additional checks (clang-UBSAN, gcc-UBSAN and M1-SAN) in
`src/bell_polynomials.cpp`. The binomial coefficients are now only computed up
to the order that is needed, so that they always fit in a `long long`.


## Test environments

* Windows 11 (release)
* Windows Server 2025 (release)
* macOS 26.7.2 (release)
* Ubuntu Linux 26.04.1 (devel,release)
* Debian GNU/Linux 12 (release)


## R CMD check results
There were no ERRORs nor WARNINGs.
There were no NOTEs.


## Reverse dependencies
There are no reverse dependencies.
