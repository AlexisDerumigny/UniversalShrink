#include <Rcpp.h>

// Called at the end of R_init_UniversalShrink (see RcppExports.cpp), so that
// native routines can only be called via their registered symbols, as required
// by the CRAN check "native routine registration".
// [[Rcpp::init]]
void force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
