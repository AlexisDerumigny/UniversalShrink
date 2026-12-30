
# UniversalShrink 0.1.2

* Fixed a signed integer overflow in the C++ computation of the binomial
  coefficients used by the Bell polynomials (reported by the UBSAN checks on
  CRAN). The table of binomial coefficients is now only computed up to the
  order that is needed, and `bellPolynomials()` gives an error for inputs of
  length larger than 67. The results are unchanged.

* Native routines are now called via their registered symbols, and
  `R_forceSymbols()` is called when loading the package (reported by the CRAN
  check on native routine registration).


# UniversalShrink 0.1.1

* Fixed typo in one DOI.


# UniversalShrink 0.1.0

* Initial CRAN submission.
