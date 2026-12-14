
# Numerical implementation of the QuEST function
#
# This file contains all the utilities related to the QuEST (Quantized
# Eigenvalues Sampling Transform) function of Ledoit and Wolf (2015), following
# the six-step numerical implementation of Ledoit and Wolf (2017):
#
#  0. grouping of the population eigenvalues            quest_group_eigenvalues
#  1. support of F in u-space            (CSDA §5)      quest_support
#  2. grid on the support                (CSDA §6)      quest_grid
#  3. fundamental equation in u-space    (CSDA §7)      quest_solve_y
#  4. density of F                       (CSDA §8)      quest_density
#  5. c.d.f. of F                        (CSDA §9)      quest_cdf
#  6. discretization into p eigenvalues  (CSDA §10)     quest_quantiles
#
# Notation: t is the vector of p population eigenvalues, n the sample size and
# c = p / n. The distinct non-zero values of t are s_1 < ... < s_K, with
# weights w_k = #{i : t_i = s_k} / p. In u-space, for u in C+ U R,
#   Delta(u) = u - c * u * (1/p) * sum_i t_i / (t_i - u),
# and for x in Supp(F), x = Delta(u) with u = -1 / m_{\underline F}(x).
#
# References:
# Ledoit, O. and Wolf, M. (2015). Spectrum estimation: A unified framework for
# covariance matrix estimation and PCA in large dimensions.
# Journal of Multivariate Analysis, 139, 360-384.
#
# Ledoit, O. and Wolf, M. (2017). Numerical implementation of the QuEST
# function. Computational Statistics & Data Analysis, 115, 199-223.


# Step 0: grouping ---------------------------------------------------------

#' Group the population eigenvalues into distinct non-zero values
#'
#' @param t vector of population eigenvalues (non-negative)
#'
#' @return a list with components `s` (sorted distinct non-zero values),
#' `w` (their weights, i.e. multiplicities divided by p), `p0` (number of
#' zero eigenvalues) and `p`.
#'
#' @noRd
quest_group_eigenvalues <- function(t)
{
  p = length(t)
  nonzero = t[t > 0]
  s = sort(unique(nonzero))
  w = as.numeric(table(factor(nonzero, levels = s))) / p

  return (list(s = s, w = w, p0 = p - length(nonzero), p = p))
}


# Small numerical helpers ---------------------------------------------------

#' Root finding on a bracket whose sign change is guaranteed by the theory
#'
#' @noRd
quest_uniroot <- function(f, lower, upper, tol)
{
  f_lower = f(lower)
  f_upper = f(upper)

  if (f_lower == 0) { return (lower) }
  if (f_upper == 0) { return (upper) }

  if (sign(f_lower) == sign(f_upper)) {
    stop(UniversalShrink_error_condition_base(
      message = paste0(
        "Internal error in the QuEST function: the bracket [", lower, ", ",
        upper, "] does not contain a sign change of the function. ",
        "Please report this issue."),
      subclass = c("QuESTNumericalError", "InternalError"),
      lower = lower, upper = upper))
  }

  result = stats::uniroot(f, lower = lower, upper = upper,
                          f.lower = f_lower, f.upper = f_upper,
                          tol = tol, maxiter = 1000)

  return (result$root)
}


#' The function phi(u) = sum_k w_k s_k^2 / (s_k - u)^2 (CSDA Eq. 5.1)
#'
#' @noRd
quest_phi <- function(u, s, w)
{
  return (sum(w * s^2 / (s - u)^2))
}


#' The derivative of phi
#'
#' @noRd
quest_dphi <- function(u, s, w)
{
  return (2 * sum(w * s^2 / (s - u)^3))
}


# Step 1: support in u-space ------------------------------------------------

#' Support of the limiting sample spectral distribution in u-space
#'
#' The support in u-space is the set of u such that phi(u) >= 1/c, where
#' phi(u) = sum_k w_k s_k^2 / (s_k - u)^2. Its complement is the set of u where
#' Delta is increasing, since Delta'(u) = 1 - c * phi(u).
#'
#' @param s,w distinct non-zero population eigenvalues and their weights, as
#' returned by `quest_group_eigenvalues`.
#' @param c concentration ratio p / n.
#'
#' @return a list with components
#' - `u_lower`, `u_upper`: lower and upper endpoints of the `nu` intervals
#'   that constitute the support in u-space, in increasing order.
#' - `n_eigen`: number of non-zero population eigenvalues that belong to each
#'   interval (this is called omega_i in Ledoit and Wolf (2017) Section 5.3).
#'
#' @noRd
quest_support <- function(s, w, c, p)
{
  K = length(s)
  inv_c = 1 / c
  ws2 = w * s^2
  tol = 1e-14 * s[K]

  f_phi = function(u) { quest_phi(u, s, w) - inv_c }
  f_dphi = function(u) { quest_dphi(u, s, w) }

  # Leftmost endpoint (Section 5.2.1)
  endpoints = quest_uniroot(f_phi,
                            lower = s[1] - sqrt(c * sum(ws2)) - 1,
                            upper = s[1] - sqrt(c * ws2[1]) / 2,
                            tol = tol)

  if (K >= 2) {
    # Necessary condition for spectral separation (Section 5.1.1, Eq. (5.3))
    k = seq_len(K - 1)
    a = ws2[k]
    b = ws2[k + 1]
    x_hat = (s[k + 1] * a^(1/3) + s[k] * b^(1/3)) / (a^(1/3) + b^(1/3))

    # Matrix of the terms w_j s_j^2 / (s_j - s_l)^2 (zero on the diagonal)
    terms = ws2 / outer(s, s, FUN = "-")^2
    diag(terms) = 0
    # psi^L_k(s_{k+1}) = sum_{j < k} w_j s_j^2 / (s_j - s_{k+1})^2
    # psi^R_k(s_k)     = sum_{j > k+1} w_j s_j^2 / (s_j - s_k)^2
    cum_lower = apply(terms, 2, cumsum)
    cum_upper = apply(terms[K:1, , drop = FALSE], 2, cumsum)[K:1, , drop = FALSE]
    psi_L = ifelse(k >= 2, cum_lower[cbind(pmax(k - 1, 1), k + 1)], 0)
    psi_R = ifelse(k + 2 <= K, cum_upper[cbind(pmin(k + 2, K), k)], 0)

    lower_bound_phi = a / (s[k] - x_hat)^2 + b / (s[k + 1] - x_hat)^2 +
      psi_L + psi_R

    for (k in which(lower_bound_phi < inv_c)) {
      sep = quest_spectral_separation(k = k, s = s, w = w, c = c,
                                      x_hat = x_hat[k], tol = tol)
      if (!is.null(sep)) {
        endpoints = c(endpoints, sep)
      }
    }
  }

  # Rightmost endpoint (Section 5.2.2)
  endpoints = c(endpoints,
                quest_uniroot(f_phi,
                              lower = s[K] + sqrt(c * ws2[K]) / 2,
                              upper = s[K] + sqrt(c * sum(ws2)) + 1,
                              tol = tol))

  u_lower = endpoints[c(TRUE, FALSE)]
  u_upper = endpoints[c(FALSE, TRUE)]

  # Number of population eigenvalues in each interval (Section 5.3)
  interval_of_s = findInterval(s, u_lower)
  n_eigen = as.numeric(tapply(w * p, factor(interval_of_s,
                                            levels = seq_along(u_lower)), sum))
  n_eigen[is.na(n_eigen)] = 0
  n_eigen = round(n_eigen)

  return (list(u_lower = u_lower, u_upper = u_upper, n_eigen = n_eigen))
}


#' Spectral separation between s_k and s_{k+1}
#'
#' Implements Sections 5.1.2 and 5.1.3 of Ledoit and Wolf (2017).
#'
#' @return `NULL` if there is no spectral separation between `s[k]` and
#' `s[k+1]`, otherwise the two support endpoints lying in this interval.
#'
#' @noRd
quest_spectral_separation <- function(k, s, w, c, x_hat, tol)
{
  inv_c = 1 / c
  K = length(s)
  ws2 = w * s^2
  a = ws2[k]
  b = ws2[k + 1]

  f_phi = function(u) { quest_phi(u, s, w) - inv_c }
  f_dphi = function(u) { quest_dphi(u, s, w) }

  # Minimum of phi on (s_k, s_{k+1}) (Section 5.1.2)
  dphi_hat = f_dphi(x_hat)
  if (dphi_hat == 0) {
    x_star = x_hat
  } else if (dphi_hat < 0) {
    upper = s[k + 1] - (2 * b / (2 * a / (x_hat - s[k])^3 - dphi_hat))^(1/3)
    x_star = quest_uniroot(f_dphi, lower = x_hat, upper = upper, tol = tol)
  } else {
    lower = s[k] + (2 * a / (2 * b / (s[k + 1] - x_hat)^3 + dphi_hat))^(1/3)
    x_star = quest_uniroot(f_dphi, lower = lower, upper = x_hat, tol = tol)
  }

  phi_star = quest_phi(x_star, s, w)
  if (phi_star >= inv_c) {
    return (NULL)
  }

  # Interval boundaries (Section 5.1.3)
  above = seq_len(K) > k
  below = seq_len(K) <= k

  denom_left = a / (s[k] - x_star)^2 + (inv_c - phi_star) +
    sum(ws2[above] / (s[above] - x_star)^2 - ws2[above] / (s[above] - s[k])^2)
  u_left = quest_uniroot(f_phi,
                         lower = s[k] + sqrt(a / denom_left),
                         upper = x_star, tol = tol)

  denom_right = b / (s[k + 1] - x_star)^2 + (inv_c - phi_star) +
    sum(ws2[below] / (s[below] - x_star)^2 -
          ws2[below] / (s[below] - s[k + 1])^2)
  u_right = quest_uniroot(f_phi,
                          lower = x_star,
                          upper = s[k + 1] - sqrt(b / denom_right), tol = tol)

  return (c(u_left, u_right))
}


# Step 2: grid ------------------------------------------------------------------

#' Grid covering the support in u-space
#'
#' Arcsine grid of Ledoit and Wolf (2017, Eq. (6.1)), with `n_eigen[i]`
#' interior points in the i-th interval of the support (multiplied by
#' `grid_factor`), plus both endpoints.
#'
#' @return a data frame with columns `interval`, `j`, `xi` (grid point) and
#' `weight` (the factor sin^2(pi j / (2 (omega_i + 1))) such that
#' xi = (1 - weight) * u_lower + weight * u_upper).
#'
#' @noRd
quest_grid <- function(support, grid_factor = 1)
{
  grids = lapply(seq_along(support$u_lower), function(i) {
    n_interior = max(1, ceiling(grid_factor * support$n_eigen[i]))
    j = 0:(n_interior + 1)
    weight = sin(pi * j / (2 * (n_interior + 1)))^2
    weight[length(weight)] = 1
    xi = (1 - weight) * support$u_lower[i] + weight * support$u_upper[i]

    data.frame(interval = i, j = j, xi = xi, weight = weight)
  })

  return (do.call(rbind, grids))
}


# Step 3: solving the fundamental equation in u-space -------------------------

#' Solve the fundamental equation in u-space at each grid point
#'
#' For each grid point xi, finds the unique y >= 0 such that
#' Gamma(y) = sum_k w_k s_k^2 / ((s_k - xi)^2 + y^2) - 1/c = 0
#' (Ledoit and Wolf, 2017, Section 7).
#' In terms of v = y^2, Gamma is convex and decreasing, so that Newton's
#' method started at the lower bound of Section 7.2 converges monotonically.
#' All grid points are solved simultaneously.
#'
#' @param xi vector of points in the support in u-space
#' @param is_endpoint logical vector indicating which points of `xi` are
#' endpoints of the support (for which y = 0).
#'
#' @return the vector of solutions y.
#'
#' @noRd
quest_solve_y <- function(xi, s, w, c, is_endpoint = rep(FALSE, length(xi)),
                          maxit = 500)
{
  ws2 = w * s^2
  B = outer(xi, s, FUN = "-")^2

  # Lower bound (Section 7.2)
  min_index = max.col(-B, ties.method = "first")
  delta = B[cbind(seq_along(xi), min_index)]
  v = pmax(0, c * ws2[min_index] - delta) / 4

  scale2 = (1e-12 * max(s))^2
  active = !is_endpoint

  for (iter in seq_len(maxit)) {
    if (!any(active)) { break }

    R = 1 / (B[active, , drop = FALSE] + v[active])
    gamma = as.vector(R %*% ws2) - 1 / c
    dgamma = - as.vector(R^2 %*% ws2)
    step = pmax(- gamma / dgamma, 0)

    v[active] = v[active] + step

    still_active = step > 1e-14 * v[active] & step > scale2
    active[active] = still_active
  }

  if (any(active)) {
    warning(UniversalShrink_warning_condition_base(
      message = paste0("The QuEST function did not converge when solving ",
                       "the fundamental equation at ", sum(active),
                       " grid points."),
      subclass = "QuESTConvergenceWarning"))
  }

  v[is_endpoint] = 0

  return (sqrt(v))
}
