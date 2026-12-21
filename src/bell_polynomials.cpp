#include <Rcpp.h>
using namespace Rcpp;


// C(67, 33) does not fit in a long long, so binomial coefficients
// can only be computed exactly up to n = 66.
const int MAXN = 66;
long long C[MAXN + 1][MAXN + 1];

// Fill the table of binomial coefficients C(n, r) for 0 <= r <= n <= nmax.
// The table is computed once before the main loop of bellPolynomials,
// instead of computing each coefficient on demand inside that loop.
void precompute_combinations(int nmax) {
  for (int n = 0; n <= nmax; n++) {
    C[n][0] = C[n][n] = 1;
    for (int r = 1; r < n; r++) {
      C[n][r] = C[n-1][r-1] + C[n-1][r];
    }
  }
}

// long long fact[MAXN + 1];
// 
// void precompute_factorials() {
//   fact[0] = 1;
//   for (int i = 1; i <= MAXN; i++)
//     fact[i] = fact[i - 1] * i;
// }


// [[Rcpp::export]]
NumericMatrix bellPolynomials(NumericVector x, int verbose) {
  
  int m = x.length();
  if (m > MAXN + 1) {
    stop("bellPolynomials: x must have length at most %i.", MAXN + 1);
  }

  // Only rows 0, ..., m - 1 of the table are used below.
  precompute_combinations(m - 1);

  // Elements of this matrix are B(n,k)
  NumericMatrix B(m + 1, m + 1);
  
  B(0,0) = 1;
  
  for (int n = 1; n <= m; n++) {
    B(n, 0) = 0;
    B(0, n) = 0;
    for (int k = 1; k <= n; k++) {
      double temp = 0;
      for (int j = 1; j <= n - k + 1; j++) {
        double temp_add = C[n-1][j-1] * x(j - 1) * B(n-j, k-1);
        if (verbose > 0) {
          Rcout << n << " " << k << " " << j << " " << temp_add << "\n";
          Rcout << C[n-1][j-1] << " " << x(j - 1) << " " << B(n-j, k-1) << "\n";
        }
        temp = temp + temp_add;
      }
      B(n, k) = temp;
    }
  }
  
  return B;
}



/*** R
bellPolynomials(c(1:20))
*/


