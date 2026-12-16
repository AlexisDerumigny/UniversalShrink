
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
  # (`match` is used instead of `factor`, since distinct values may have the
  # same character representation)
  w = tabulate(match(nonzero, s), nbins = length(s)) / p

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


#' Cumulative sums of the columns of a matrix
#'
#' @noRd
quest_col_cumsum <- function(M)
{
  if (nrow(M) <= 1) {
    return (M)
  }
  return (apply(M, 2, cumsum))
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
    cum_lower = quest_col_cumsum(terms)
    cum_upper = quest_col_cumsum(terms[K:1, , drop = FALSE])[K:1, , drop = FALSE]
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


# Step 4: density -------------------------------------------------------------

#' Density of the limiting sample spectral distribution on the grid
#'
#' Maps each point z = xi + i y of u-space to x = Delta(z) and computes the
#' density F'(x) = Im(-1/z) / (c pi) (Ledoit and Wolf, 2017, Section 8).
#'
#' @return a list with components `x` and `f`.
#'
#' @noRd
quest_density <- function(xi, y, s, w, c)
{
  z = complex(real = xi, imaginary = y)
  
  m_LH = as.vector((1 / outer(z, s, FUN = function(z, s) s - z)) %*% (w * s))
  x = Re(z - c * z * m_LH)
  f = y / (c * pi * (xi^2 + y^2))
  
  return (list(x = x, f = f))
}


# Step 5: c.d.f. ----------------------------------------------------------------

#' Cumulative distribution function on the grid
#'
#' Trapezoidal integration of the density on each interval of the support,
#' renormalized so that the mass of each interval is exact
#' (Ledoit and Wolf, 2017, Section 9).
#'
#' @param interval index of the interval of each grid point
#' @param F_start,F_end values of F at the beginning and the end of each
#' interval of the support.
#'
#' @return a list with the vector `F` of values of the c.d.f. on the grid, as
#' well as `F_tilde` (before renormalization), needed for the Jacobian.
#'
#' @noRd
quest_cdf <- function(x, f, interval, F_start, F_end)
{
  F_values = F_tilde = numeric(length(x))
  
  for (i in seq_along(F_start)) {
    idx = which(interval == i)
    xi = x[idx]
    fi = f[idx]
    increments = c(0, diff(xi) * (fi[-1] + fi[-length(fi)]) / 2)
    F_tilde_i = F_start[i] + cumsum(increments)
    
    F_tilde[idx] = F_tilde_i
    F_values[idx] = F_start[i] + (F_tilde_i - F_start[i]) *
      (F_end[i] - F_start[i]) / (F_tilde_i[length(idx)] - F_start[i])
    
    # Exact values at the endpoints
    F_values[idx[length(idx)]] = F_end[i]
  }
  
  return (list(F = F_values, F_tilde = F_tilde))
}


# Step 6: discretization into p sample eigenvalues -------------------------------

#' Primitive of the piecewise linear quantile function
#'
#' The quantile function F^{-1} is approximated by the piecewise linear
#' function going through the points (F_j, x_j). This function computes
#' X(alpha) = int_{F_1}^{alpha} F^{-1}(v) dv
#' (Ledoit and Wolf, 2017, Section 10.1), as well as the matrices of partial
#' derivatives of X(alpha) with respect to the F_j and x_j if
#' `derivatives = TRUE`.
#'
#' @param F_knots,x_knots knots of the piecewise linear quantile function,
#' with `F_knots` non-decreasing.
#' @param alpha vector of values at which the primitive is evaluated.
#'
#' @noRd
quest_quantile_primitive <- function(F_knots, x_knots, alpha,
                                     derivatives = FALSE)
{
  n_knots = length(F_knots)
  dF = diff(F_knots)
  areas = dF * (x_knots[-1] + x_knots[-n_knots]) / 2
  cum_areas = c(0, cumsum(areas))
  
  # Segment containing each alpha (only segments of positive length)
  positive = which(dF > 0)
  segment = positive[pmax(1, findInterval(alpha, F_knots[positive]))]
  
  delta = dF[segment]
  a = pmin(pmax(alpha - F_knots[segment], 0), delta)
  slope = x_knots[segment + 1] - x_knots[segment]
  
  X = cum_areas[segment] + a * x_knots[segment] + a^2 / (2 * delta) * slope
  
  if (!derivatives) {
    return (list(X = X))
  }
  
  # Derivatives of the cumulative areas: cum_dF[l, ] is the gradient with
  # respect to F_knots of the sum of the areas of segments 1, ..., l-1.
  n_seg = n_knots - 1
  grad_F = matrix(0, nrow = n_seg, ncol = n_knots)
  grad_x = matrix(0, nrow = n_seg, ncol = n_knots)
  mid = (x_knots[-1] + x_knots[-n_knots]) / 2
  grad_F[cbind(1:n_seg, 1:n_seg)] = - mid
  grad_F[cbind(1:n_seg, 2:n_knots)] = mid
  grad_x[cbind(1:n_seg, 1:n_seg)] = dF / 2
  grad_x[cbind(1:n_seg, 2:n_knots)] = dF / 2
  
  cum_grad_F = rbind(0, quest_col_cumsum(grad_F))
  cum_grad_x = rbind(0, quest_col_cumsum(grad_x))
  
  dX_dF = cum_grad_F[segment, , drop = FALSE]
  dX_dx = cum_grad_x[segment, , drop = FALSE]
  
  # Derivatives of the partial area of the current segment
  rows = seq_along(alpha)
  dX_dF[cbind(rows, segment)] = dX_dF[cbind(rows, segment)] -
    x_knots[segment] + slope * (- a / delta + a^2 / (2 * delta^2))
  dX_dF[cbind(rows, segment + 1)] = dX_dF[cbind(rows, segment + 1)] -
    slope * a^2 / (2 * delta^2)
  dX_dx[cbind(rows, segment)] = dX_dx[cbind(rows, segment)] +
    a - a^2 / (2 * delta)
  dX_dx[cbind(rows, segment + 1)] = dX_dx[cbind(rows, segment + 1)] +
    a^2 / (2 * delta)
  
  return (list(X = X, dX_dF = dX_dF, dX_dx = dX_dx))
}


#' Discretization of the limiting sample spectral distribution
#'
#' Computes the p "smoothed" quantiles
#' q_i = p * int_{(i-1)/p}^{i/p} F^{-1}(v) dv,
#' following Ledoit and Wolf (2017, Section 10).
#'
#' @param F_knots,x_knots values of the c.d.f. and of x on the grid.
#' @param p number of eigenvalues.
#' @param n_zero number of zero sample eigenvalues, equal to p * F(0).
#'
#' @noRd
quest_quantiles <- function(F_knots, x_knots, p, n_zero, derivatives = FALSE)
{
  kappa = n_zero:p
  primitive = quest_quantile_primitive(
    F_knots = F_knots, x_knots = x_knots, alpha = kappa / p,
    derivatives = derivatives)
  
  q = c(rep(0, n_zero), p * diff(primitive$X))
  
  if (!derivatives) {
    return (list(q = q))
  }
  
  n_kappa = length(kappa)
  dq_dF = rbind(matrix(0, nrow = n_zero, ncol = length(F_knots)),
                p * (primitive$dX_dF[-1, , drop = FALSE] -
                       primitive$dX_dF[-n_kappa, , drop = FALSE]))
  dq_dx = rbind(matrix(0, nrow = n_zero, ncol = length(F_knots)),
                p * (primitive$dX_dx[-1, , drop = FALSE] -
                       primitive$dX_dx[-n_kappa, , drop = FALSE]))
  
  return (list(q = q, dq_dF = dq_dF, dq_dx = dq_dx))
}


# Jacobian ------------------------------------------------------------------------

#' Analytical Jacobian of the QuEST function
#'
#' Computes the derivatives of the outputs of each step of the QuEST function
#' with respect to the population eigenvalues t_1, ..., t_p, following
#' Ledoit and Wolf (2017): Eq. (5.6) for the support endpoints, Eq. (6.2) for
#' the grid, Eqs. (7.4)-(7.5) for the solution of the fundamental equation,
#' Eqs. (8.3)-(8.6) for the density, Eqs. (9.5)-(9.6) for the c.d.f. and
#' Eqs. (10.4)-(10.6) for the quantiles.
#'
#' The arguments are the intermediate results computed by `QuEST`.
#'
#' @return the p x p matrix of the derivatives d q_i / d t_k.
#'
#' @noRd
quest_jacobian <- function(t, c, support, grid, y, density, cdf, quantiles,
                           F_start, F_end)
{
  tt = t
  p = length(tt)
  xi = grid$xi
  G = length(xi)
  is_endpoint = grid$weight %in% c(0, 1)

  # Step 1: endpoints of the support (Eq. (5.6)).
  # Rows: u_lower[1], u_upper[1], u_lower[2], u_upper[2], ...
  u_end = as.vector(rbind(support$u_lower, support$u_upper))
  t_minus_u = outer(u_end, tt, FUN = function(u, tt) tt - u)
  numerator = outer(u_end, tt, FUN = function(u, tt) tt * u) / t_minus_u^3
  denominator = as.vector((1 / t_minus_u^3) %*% tt^2)
  dU = numerator / denominator

  # Step 2: grid (Eq. (6.2))
  dXi = (1 - grid$weight) * dU[2 * grid$interval - 1, , drop = FALSE] +
    grid$weight * dU[2 * grid$interval, , drop = FALSE]

  # Step 3: solution of the fundamental equation (Eqs. (7.4)-(7.5))
  t_mat = matrix(tt, nrow = G, ncol = p, byrow = TRUE)
  t_minus_xi = t_mat - xi
  D = t_minus_xi^2 + y^2
  dGamma_dt = (2 * t_mat / D - 2 * t_mat^2 * t_minus_xi / D^2) / p
  dGamma_dxi = rowSums(2 * t_mat^2 * t_minus_xi / D^2) / p
  dGamma_dy = - rowSums(2 * t_mat^2 * y / D^2) / p
  dY = - (dGamma_dt + dGamma_dxi * dXi) / dGamma_dy
  dY[is_endpoint, ] = 0

  # Step 4: density (Eqs. (8.3)-(8.6))
  z = complex(real = xi, imaginary = y)
  t_minus_z = t_mat - z
  m_LH = rowSums(t_mat / t_minus_z) / p
  dm_dz = rowSums(t_mat / t_minus_z^2) / p
  dm_dt = (- z / t_minus_z^2) / p
  dZ = dXi + 1i * dY
  dm = dm_dt + dm_dz * dZ
  dX = Re(dZ * (1 - c * m_LH) - c * z * dm)
  df = Im(dZ / z^2) / (c * pi)

  # Step 5: c.d.f. (Eqs. (9.5)-(9.6))
  dF = matrix(0, nrow = G, ncol = p)
  for (i in seq_along(F_start)) {
    idx = which(grid$interval == i)
    E = length(idx)
    x_i = density$x[idx]
    f_i = density$f[idx]
    dX_i = dX[idx, , drop = FALSE]
    df_i = df[idx, , drop = FALSE]

    increments = (dX_i[-1, , drop = FALSE] - dX_i[-E, , drop = FALSE]) *
      (f_i[-1] + f_i[-E]) / 2 +
      (x_i[-1] - x_i[-E]) *
      (df_i[-1, , drop = FALSE] + df_i[-E, , drop = FALSE]) / 2
    dF_tilde = rbind(0, quest_col_cumsum(increments))

    F_tilde = cdf$F_tilde[idx]
    mass_tilde = F_tilde[E] - F_start[i]
    mass = F_end[i] - F_start[i]

    dF[idx, ] = mass * (dF_tilde / mass_tilde -
                          outer(F_tilde - F_start[i], dF_tilde[E, ]) /
                          mass_tilde^2)
  }

  # Step 6: quantiles (Eqs. (10.4)-(10.6))
  J = quantiles$dq_dF %*% dF + quantiles$dq_dx %*% dX

  return (J)
}


# Exact method ----------------------------------------------------------------------
#
# Alternative to Steps 2 and 4-6, which computes the QuEST function as defined
# in Ledoit and Wolf (2015, Eq. (2.17)) up to quadrature errors, instead of the
# discretized approximation of Ledoit and Wolf (2017).
# This method was designed by Nestor Parolya. It relies on three facts:
#
# * On the i-th interval [u_lower, u_upper] of the support in u-space, the
#   curve u(theta) = x + i y(x), with x = u_lower + (u_upper - u_lower)
#   sin^2(theta) and theta in [0, pi/2], is mapped by Delta onto the i-th
#   interval of the support of F, and all quantities are smooth in theta up to
#   the edges.
#
# * Exact c.d.f.: along this curve, d xi = Delta'(u) du is real, so that
#   dF = Im(-1/u) d xi / (pi c) = Im(-Delta'(u) / u du) / (pi c).
#   Since Delta'(u) = 1 - (1/n) sum_j t_j^2 / (t_j - u)^2, and
#   t^2 / (u (t - u)^2) = 1/u + 1/(t - u) + t / (t - u)^2, we get that
#   -Delta'(u) / u is the derivative of
#   A(u) = (c - 1) log(u) + (1/n) sum_j [- log(t_j - u) + t_j / (t_j - u)],
#   so that F = constant + Im A(u) / (pi c), where
#   Im A(u) = (c - 1) arg(u) + (1/n) sum_j atan2(y, t_j - x)
#             + (1/n) sum_j t_j y / |t_j - u|^2.
#
# * The sample eigenvalues q_i = p * int_{bin i} xi dF are computed by
#   Gauss-Legendre quadrature in theta on each bin {(i-1)/p <= F <= i/p}, whose
#   endpoints are found by Newton's method on the exact c.d.f.


#' Imaginary part of the primitive A(u) of -Delta'(u) / u
#'
#' @param x,y real and imaginary parts of u.
#' @param w0 proportion of zero population eigenvalues.
#'
#' @noRd
quest_ImA <- function(x, y, s, w, w0, c)
{
  N = length(x)
  s_minus_x = outer(x, s, FUN = function(x, s) s - x)
  y_mat = matrix(y, nrow = N, ncol = length(s))
  ws_over_dist2 = as.vector((1 / (s_minus_x^2 + y_mat^2)) %*% (w * s))

  ImA = (c - 1) * atan2(y, x) +
    c * as.vector(atan2(y_mat, s_minus_x) %*% w) +
    c * w0 * atan2(y, -x) +
    c * y * ws_over_dist2

  return (ImA)
}


#' Points of the curve u(theta) in u-space and the corresponding quantities
#'
#' @param theta vector of values between 0 and pi/2.
#' @param u_lower,u_upper endpoints of an interval of the support in u-space.
#' @param s,w,w0,c distinct non-zero population eigenvalues, their weights,
#' the proportion of zero population eigenvalues and the concentration ratio.
#' @param F_start value of the c.d.f. F at the beginning of the interval.
#' @param derivatives if `TRUE`, also computes the derivatives of xi and F
#' with respect to theta.
#'
#' @return a list with components `theta`, `x`, `y` (u = x + i y),
#' `xi` (= Delta(u), the corresponding point in the support of F),
#' `f` (the density of F at xi), `F` (the c.d.f. at xi), and if
#' `derivatives = TRUE`, `dxi_dtheta` and `dF_dtheta`.
#'
#' @noRd
quest_curve <- function(theta, u_lower, u_upper, s, w, w0, c, F_start,
                        derivatives = TRUE)
{
  L = u_upper - u_lower
  x = u_lower + L * sin(theta)^2
  is_endpoint = theta <= 0 | theta >= pi / 2
  y = quest_solve_y(xi = x, s = s, w = w, c = c, is_endpoint = is_endpoint)

  dist2 = outer(x, s, FUN = function(x, s) (s - x)^2) + y^2
  ws_over_dist2 = as.vector((1 / dist2) %*% (w * s))

  # On the curve, Im(Delta(u)) = 0 and Re(Delta(u)) simplifies to
  # c |u|^2 sum_k w_k s_k / |s_k - u|^2.
  modulus2 = x^2 + y^2
  xi = c * modulus2 * ws_over_dist2
  f = y / (pi * c * modulus2)

  ImA_start = quest_ImA(x = u_lower, y = 0, s = s, w = w, w0 = w0, c = c)
  ImA = quest_ImA(x = x, y = y, s = s, w = w, w0 = w0, c = c)
  F_values = F_start + (ImA - ImA_start) / (pi * c)

  result = list(theta = theta, x = x, y = y, xi = xi, f = f, F = F_values)

  if (derivatives) {
    dx_dtheta = L * sin(2 * theta)

    # Implicit differentiation of sum_k w_k s_k^2 / ((s_k - x)^2 + y^2) = 1/c
    numerator = as.vector(((outer(x, s, FUN = "-") * (-1)) / dist2^2) %*%
                            (w * s^2))
    denominator = as.vector((1 / dist2^2) %*% (w * s^2))
    dy_dtheta = ifelse(y > 0, numerator / (y * denominator) * dx_dtheta, 0)

    # d xi = Re(Delta'(u) du), with Delta'(u) = 1 - c sum_k w_k s_k^2 / (s_k - u)^2
    u = complex(real = x, imaginary = y)
    Delta_prime = 1 - c * as.vector(
      (1 / outer(u, s, FUN = function(u, s) s - u)^2) %*% (w * s^2))
    dxi_dtheta = Re(Delta_prime) * dx_dtheta - Im(Delta_prime) * dy_dtheta

    result$dxi_dtheta = dxi_dtheta
    result$dF_dtheta = f * dxi_dtheta
  }

  return (result)
}


#' Nodes and weights of the Gauss-Legendre quadrature on (-1, 1)
#'
#' Computed by the Golub-Welsch algorithm.
#'
#' @noRd
quest_gauss_legendre <- function(m)
{
  if (m == 1) {
    return (list(x = 0, w = 2))
  }
  k = seq_len(m - 1)
  b = k / sqrt(4 * k^2 - 1)
  J = matrix(0, nrow = m, ncol = m)
  J[cbind(k, k + 1)] = b
  J[cbind(k + 1, k)] = b
  eig = eigen(J, symmetric = TRUE)
  o = order(eig$values)

  return (list(x = eig$values[o], w = 2 * eig$vectors[1, o]^2))
}


#' Values of theta at which the exact c.d.f. reaches given targets
#'
#' Vectorized Newton's method, safeguarded by bisection, on F(theta) - target,
#' where F is increasing in theta. The initial brackets are given by a grid
#' of values of theta and of the c.d.f.
#'
#' @param targets values of the c.d.f., in increasing order.
#' @param theta_grid,F_grid grid of values of theta, and the corresponding
#' values of the c.d.f.
#' @param curve_fun function of theta returning the result of `quest_curve`.
#'
#' @noRd
quest_exact_bin_edges <- function(targets, theta_grid, F_grid, curve_fun,
                                  maxit = 100)
{
  G = length(theta_grid)
  j = pmin(pmax(findInterval(targets, F_grid, left.open = TRUE), 1), G - 1)
  lower = theta_grid[j]
  upper = theta_grid[j + 1]

  # Initial value: linear interpolation in the cell
  ratio = (targets - F_grid[j]) / (F_grid[j + 1] - F_grid[j])
  ratio[!is.finite(ratio)] = 0.5
  theta = lower + (upper - lower) * pmin(pmax(ratio, 0), 1)

  active = seq_along(targets)
  for (iter in seq_len(maxit)) {
    if (length(active) == 0) { break }

    curve = curve_fun(theta[active])
    residual = curve$F - targets[active]

    below = residual < 0
    lower[active[below]] = theta[active[below]]
    upper[active[!below]] = theta[active[!below]]

    converged = abs(residual) <= 4 * .Machine$double.eps |
      upper[active] - lower[active] <= 4 * .Machine$double.eps

    new_theta = theta[active] - residual / curve$dF_dtheta
    outside = !is.finite(new_theta) | new_theta <= lower[active] |
      new_theta >= upper[active]
    new_theta[outside] = (lower[active[outside]] + upper[active[outside]]) / 2

    theta[active[!converged]] = new_theta[!converged]
    active = active[!converged]
  }

  return (theta)
}


#' Jacobian of the exact QuEST function on the bins of an interval
#'
#' The derivative of q_i with respect to t_j is
#'   d q_i / d t_j = (1 / pi) int_{bin i} y / |t_j - u|^2 d xi,
#' where u = x + i y is the point of u-space corresponding to xi.
#'
#' Derivation (by Nestor Parolya's formula, checked as follows). Since
#' q_i = p int_{(i-1)/p}^{i/p} F^{-1}(v; t) dv, and F(F^{-1}(v; t); t) = v,
#'   d q_i / d t_j = - p int_{bin i} dF(xi; t) / d t_j d xi,
#' where the derivative of F is taken at fixed xi. Using F = constant +
#' Im A(u; t) / (pi c) and xi = Delta(u; t), with A' = -Delta' / u,
#'   dA / d t_j = A'(u) du / d t_j + (partial A / partial t_j)
#'              = (partial Delta / partial t_j) / u
#'                + (partial A / partial t_j)
#'              = (1/n) u / (t_j - u)^2 - (1/n) t_j / (t_j - u)^2
#'              = - (1/n) / (t_j - u),
#' so that dF / d t_j = - Im(1 / (t_j - u)) / (pi p) = - y / (pi p |t_j - u|^2).
#' (The constant only depends on t through the numbers of eigenvalues in
#' each interval of the support, which are locally constant.)
#'
#' This satisfies Euler's identity sum_j t_j d q_i / d t_j = q_i, since
#' sum_j t_j / |t_j - u|^2 = n xi / |u|^2 and y / |u|^2 = pi c f(xi).
#'
#' @param curve_nodes result of `quest_curve` at the quadrature nodes.
#' @param weights quadrature weights (in theta).
#' @param bin index of the bin of each node.
#'
#' @return a matrix with one row per bin and p columns.
#'
#' @noRd
quest_exact_jacobian_bins <- function(t, curve_nodes, weights, bin)
{
  values = unique(t)
  dist2 = outer(curve_nodes$x, values, FUN = function(x, t) (t - x)^2) +
    curve_nodes$y^2
  integrand = (weights * curve_nodes$y * curve_nodes$dxi_dtheta / pi) / dist2
  J_values = rowsum(integrand, bin)

  return (J_values[, match(t, values), drop = FALSE])
}


#' QuEST function computed by the exact method
#'
#' @inheritParams QuEST
#' @noRd
quest_exact <- function(t, n, jacobian, nodes, call)
{
  quest_check_arguments(t = t, n = n, call = call)

  p = length(t)
  c = p / n
  groups = quest_group_eigenvalues(t)
  s = groups$s
  w = groups$w
  w0 = groups$p0 / p

  support = quest_support(s = s, w = w, c = c, p = p)
  masses = quest_interval_masses(groups = groups, support = support, n = n)

  q = numeric(p)
  J = if (jacobian) { matrix(0, nrow = p, ncol = p) } else { NULL }
  position = masses$n_zero
  grids = vector("list", length(support$u_lower))

  for (i in seq_along(support$u_lower)) {
    curve_fun = function(theta, derivatives = TRUE) {
      quest_curve(theta, u_lower = support$u_lower[i],
                  u_upper = support$u_upper[i], s = s, w = w, w0 = w0, c = c,
                  F_start = masses$F_start[i], derivatives = derivatives)
    }
    # Number of sample eigenvalues in this interval
    m = round(p * (masses$F_end[i] - masses$F_start[i]))

    # Grid on the curve, used for the initial brackets and returned
    n_grid = max(32, 4 * m)
    theta_grid = (pi / 2) * (0:n_grid) / n_grid
    curve_grid = curve_fun(theta_grid, derivatives = FALSE)
    grids[[i]] = data.frame(interval = i, u = curve_grid$x, y = curve_grid$y,
                            x = curve_grid$xi, f = curve_grid$f,
                            F = curve_grid$F)

    if (m == 0) { next }

    # Endpoints of the bins {F_start + (k-1)/p <= F <= F_start + k/p}
    if (m > 1) {
      edges = quest_exact_bin_edges(
        targets = masses$F_start[i] + seq_len(m - 1) / p,
        theta_grid = theta_grid, F_grid = cummax(curve_grid$F),
        curve_fun = curve_fun)
      bounds = c(0, edges, pi / 2)
    } else {
      bounds = c(0, pi / 2)
    }

    # Gauss-Legendre quadrature on each bin (more nodes for few bins)
    n_nodes = min(64, max(nodes, ceiling(256 / m)))
    gauss_legendre = quest_gauss_legendre(n_nodes)
    half_width = diff(bounds) / 2
    middle = (bounds[-1] + bounds[-length(bounds)]) / 2
    theta_nodes = as.vector(outer(gauss_legendre$x, half_width) +
                              rep(middle, each = n_nodes))
    weights = as.vector(outer(gauss_legendre$w, half_width))
    bin = rep(seq_len(m), each = n_nodes)

    curve_nodes = curve_fun(theta_nodes)
    weighted_dF = weights * curve_nodes$dF_dtheta
    bin_mass = rowsum(weighted_dF, bin)[, 1]
    # q = p * int_bin xi dF, written as the mean of xi on the bin
    q[position + seq_len(m)] = rowsum(weighted_dF * curve_nodes$xi, bin)[, 1] /
      bin_mass

    if (jacobian) {
      J[position + seq_len(m), ] = quest_exact_jacobian_bins(
        t = t, curve_nodes = curve_nodes, weights = weights, bin = bin)
    }

    position = position + m
  }

  grid = do.call(rbind, grids)
  first = !duplicated(grid$interval)
  last = !duplicated(grid$interval, fromLast = TRUE)

  result = list(
    q = q,
    jacobian = J,
    support = data.frame(u_lower = support$u_lower,
                         u_upper = support$u_upper,
                         x_lower = grid$x[first],
                         x_upper = grid$x[last],
                         n_eigen = support$n_eigen),
    grid = grid,
    F0 = masses$F0, n = n, p = p, c = c)

  return (result)
}


# Steps 0 to 4 --------------------------------------------------------------------

#' Check the arguments `t` and `n` of the QuEST function
#'
#' @noRd
quest_check_arguments <- function(t, n, call = sys.call(-1))
{
  if (!is.numeric(t) || length(t) == 0 || any(!is.finite(t)) || any(t < 0) ||
      all(t == 0)) {
    stop(UniversalShrink_error_condition_base(
      message = paste0("`t` must be a vector of finite non-negative numbers, ",
                       "not all equal to zero."),
      subclass = "InvalidArgumentError",
      argument = "t",
      call = call))
  }
  if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || n <= 0) {
    stop(UniversalShrink_error_condition_base(
      message = "`n` must be a positive number.",
      subclass = "InvalidArgumentError",
      argument = "n",
      call = call))
  }

  invisible(NULL)
}


#' Steps 0 to 4 of the QuEST function
#'
#' Computes the support, the grid, the solution of the fundamental equation
#' and the density of the limiting sample spectral distribution on the grid.
#'
#' @noRd
quest_density_on_grid <- function(t, n, grid_factor = 1, call = sys.call(-1))
{
  quest_check_arguments(t = t, n = n, call = call)

  p = length(t)
  c = p / n

  # Step 0: grouping
  groups = quest_group_eigenvalues(t)
  s = groups$s
  w = groups$w

  # Step 1: support in u-space
  support = quest_support(s = s, w = w, c = c, p = p)

  # Step 2: grid
  grid = quest_grid(support = support, grid_factor = grid_factor)
  is_endpoint = grid$weight %in% c(0, 1)

  # Step 3: fundamental equation
  y = quest_solve_y(xi = grid$xi, s = s, w = w, c = c,
                    is_endpoint = is_endpoint)

  # Step 4: density
  density = quest_density(xi = grid$xi, y = y, s = s, w = w, c = c)

  return (list(p = p, c = c, groups = groups, support = support, grid = grid,
               is_endpoint = is_endpoint, y = y, density = density))
}


#' Mass at zero and masses of the intervals of the support
#'
#' The limiting distribution F has a mass max(1 - n/p, p0/p) at zero, and the
#' number of sample eigenvalues in each interval of its support is given by
#' the number of population eigenvalues in this interval (exact separation,
#' Bai and Silverstein, 1999).
#'
#' @return a list with components `F0` (the mass at zero), `n_zero` (the
#' number of zero sample eigenvalues, p * F0), `F_start` and `F_end` (the
#' values of F at the beginning and the end of each interval).
#'
#' @noRd
quest_interval_masses <- function(groups, support, n)
{
  p = groups$p
  F0 = max(0, 1 - n / p, groups$p0 / p)
  F_end = (groups$p0 + cumsum(support$n_eigen)) / p
  F_start = c(F0, F_end[-length(F_end)])

  return (list(F0 = F0, n_zero = round(p * F0),
               F_start = F_start, F_end = F_end))
}


# The QuEST function ------------------------------------------------------------

#' QuEST function of Ledoit and Wolf (2015)
#'
#' Computes the Quantized Eigenvalues Sampling Transform (QuEST) function
#' \eqn{Q_{n,p}(\mathbf{t})}, which maps a vector of \eqn{p} population
#' eigenvalues \eqn{\mathbf{t}} to the vector of \eqn{p} sample eigenvalues
#' that are expected under large-dimensional asymptotics for a sample of size
#' \eqn{n}.
#'
#' For \eqn{z \in \mathbb{C}^+}, let \eqn{m = m_{n,p}^{\mathbf{t}}(z)} be the
#' unique solution in
#' \eqn{\{m \in \mathbb{C} : -(n-p)/(nz) + (p/n) m \in \mathbb{C}^+\}} of
#' \deqn{m = \frac{1}{p} \sum_{i=1}^p
#' \frac{1}{t_i (1 - p/n - (p/n) z m) - z}.}
#' This is the Stieltjes transform of the limiting distribution
#' \eqn{F_{n,p}^{\mathbf{t}}} of the sample eigenvalues. The QuEST function is
#' then defined by
#' \deqn{q_{n,p}^i(\mathbf{t}) = p \int_{(i-1)/p}^{i/p}
#' \left(F_{n,p}^{\mathbf{t}}\right)^{-1}(u) \, du,
#' \quad i = 1, \dots, p.}
#'
#' Two numerical methods are available. Both start by computing the support
#' of \eqn{F_{n,p}^{\mathbf{t}}} in u-space, after the change of variable
#' \eqn{u = -1 / \breve{m}_{\underline{F}}(x)}, and solve the fundamental
#' equation in u-space.
#'
#' - \code{method = "LW2017"} follows the six steps of Ledoit and Wolf (2017):
#'   choice of a grid on the support with about one point per population
#'   eigenvalue, resolution of the fundamental equation on the grid,
#'   computation of the density, of the c.d.f. (by the trapezoidal rule), and
#'   discretization into \eqn{p} sample eigenvalues (by integrating a
#'   piecewise linear approximation of the quantile function). This is a
#'   discretized approximation of the QuEST function, whose error is of the
#'   order of \eqn{10^{-3}} for \eqn{p} around 50, and which is not continuous
#'   in \eqn{\mathbf{t}} when the number of intervals of the support changes.
#'
#' - \code{method = "exact"} computes the QuEST function as defined above, up to
#'   quadrature errors. It uses a closed-form expression of the c.d.f.
#'   \eqn{F_{n,p}^{\mathbf{t}}} along a smooth parametrization of each
#'   interval of the support, finds the quantiles
#'   \eqn{(F_{n,p}^{\mathbf{t}})^{-1}(i/p)} by Newton's method, and computes
#'   each \eqn{q_{n,p}^i(\mathbf{t})} by Gauss-Legendre quadrature. This
#'   method was designed by Nestor Parolya. It is more accurate, but slower.
#'
#' The Jacobian of the QuEST function is computed analytically.
#'
#' @param t vector of \eqn{p} non-negative population eigenvalues
#' (not all zero).
#' @param n sample size. Note that, when the sample covariance matrix is
#' computed with centering, this should be the effective sample size
#' \eqn{n - 1}.
#' @param jacobian if \code{TRUE}, the Jacobian matrix of the QuEST function
#' is also computed.
#' @param method numerical method used to compute the QuEST function: either
#' \code{"LW2017"} (default), the discretization of Ledoit and Wolf (2017),
#' or \code{"exact"}. See Details.
#' @param grid_factor only used for \code{method = "LW2017"}: the number of
#' interior grid points in each interval of the support is
#' \code{grid_factor} times the number of population eigenvalues
#' corresponding to this interval. The default value \code{1} corresponds to
#' the choice of Ledoit and Wolf (2017).
#' @param nodes only used for \code{method = "exact"}: the minimal number of
#' Gauss-Legendre nodes used to compute each \eqn{q_{n,p}^i(\mathbf{t})}.
#'
#' @return a list with components
#' - \code{q}: the vector of the \eqn{p} sample eigenvalues
#'   \eqn{q_{n,p}^i(\mathbf{t})}, in increasing order.
#' - \code{jacobian}: if \code{jacobian = TRUE}, the \eqn{p \times p} matrix
#'   whose \eqn{(i,k)}-th entry is \eqn{\partial q_{n,p}^i / \partial t_k}.
#'   Otherwise, \code{NULL}.
#' - \code{support}: a data frame describing the intervals of the support,
#'   with the endpoints in u-space (\code{u_lower}, \code{u_upper}) and in
#'   x-space (\code{x_lower}, \code{x_upper}), as well as the number of
#'   population eigenvalues corresponding to each interval (\code{n_eigen}).
#' - \code{grid}: a data frame with points in u-space
#'   (\code{u + i y}), the corresponding points \code{x} in the support of
#'   \eqn{F_{n,p}^{\mathbf{t}}}, the density \code{f} and the c.d.f. \code{F}
#'   at these points. For \code{method = "LW2017"}, these are the points of
#'   the grid of Ledoit and Wolf (2017); for \code{method = "exact"}, they are
#'   a regular grid of the parametrization of each interval of the support.
#' - \code{F0}: the mass of \eqn{F_{n,p}^{\mathbf{t}}} at zero.
#' - \code{n}, \code{p}, \code{c}: the sample size, the dimension and the
#'   concentration ratio \eqn{p/n}.
#' - \code{method}: the numerical method used.
#'
#' @references
#' Ledoit, O., & Wolf, M. (2015).
#' Spectrum estimation: A unified framework for covariance matrix estimation
#' and PCA in large dimensions.
#' Journal of Multivariate Analysis, 139, 360-384.
#' \doi{10.1016/j.jmva.2015.04.006}
#'
#' Ledoit, O., & Wolf, M. (2017).
#' Numerical implementation of the QuEST function.
#' Computational Statistics & Data Analysis, 115, 199-223.
#' \doi{10.1016/j.csda.2017.06.004}
#'
#' @seealso [cov_NLQuEST_LW_2015()] for the nonlinear shrinkage estimator of
#' the covariance matrix based on the QuEST function.
#'
#' @examples
#' # Marchenko-Pastur case: all population eigenvalues are equal to 1
#' result = QuEST(t = rep(1, 100), n = 200)
#' plot(result$grid$x, result$grid$f, type = "l",
#'      xlab = "x", ylab = "density")
#' range(result$q) # close to (1 - sqrt(1/2))^2 and (1 + sqrt(1/2))^2
#'
#' # The exact method is more accurate than the discretization of
#' # Ledoit and Wolf (2017): the trace is preserved up to rounding errors
#' sum(QuEST(t = rep(1, 100), n = 200)$q) - 100
#' sum(QuEST(t = rep(1, 100), n = 200, method = "exact")$q) - 100
#'
#' # Population eigenvalues 1, 3 and 10
#' t = rep(c(1, 3, 10), times = c(40, 30, 30))
#' result = QuEST(t = t, n = 1000)
#' plot(result$grid$x, result$grid$f, type = "l",
#'      xlab = "x", ylab = "density")
#' result$support
#'
#' @export
QuEST <- function(t, n, jacobian = FALSE, method = c("LW2017", "exact"),
                  grid_factor = 1, nodes = 16)
{
  method = match.arg(method)
  call_ = sys.call()

  result = switch(
    method,
    "LW2017" = quest_LW2017(t = t, n = n, jacobian = jacobian,
                            grid_factor = grid_factor, call = call_),
    "exact" = quest_exact(t = t, n = n, jacobian = jacobian, nodes = nodes,
                          call = call_)
  )
  result$method = method

  return (result)
}


#' QuEST function with the discretization of Ledoit and Wolf (2017)
#'
#' @inheritParams QuEST
#' @noRd
quest_LW2017 <- function(t, n, jacobian, grid_factor, call)
{
  # Steps 0 to 4
  steps = quest_density_on_grid(t = t, n = n, grid_factor = grid_factor,
                                call = call)
  p = steps$p
  c = steps$c
  groups = steps$groups
  support = steps$support
  grid = steps$grid
  is_endpoint = steps$is_endpoint
  y = steps$y
  density = steps$density

  masses = quest_interval_masses(groups = groups, support = support, n = n)
  F0 = masses$F0
  n_zero = masses$n_zero
  F_start = masses$F_start
  F_end = masses$F_end

  # Step 5: c.d.f.
  cdf = quest_cdf(x = density$x, f = density$f, interval = grid$interval,
                  F_start = F_start, F_end = F_end)
  
  # Step 6: quantiles
  quantiles = quest_quantiles(F_knots = cdf$F, x_knots = density$x, p = p,
                              n_zero = n_zero, derivatives = jacobian)
  
  if (jacobian) {
    J = quest_jacobian(t = t, c = c, support = support, grid = grid, y = y,
                       density = density, cdf = cdf, quantiles = quantiles,
                       F_start = F_start, F_end = F_end)
  } else {
    J = NULL
  }
  
  endpoints_x = density$x[is_endpoint]
  
  result = list(
    q = quantiles$q,
    jacobian = J,
    support = data.frame(u_lower = support$u_lower,
                         u_upper = support$u_upper,
                         x_lower = endpoints_x[c(TRUE, FALSE)],
                         x_upper = endpoints_x[c(FALSE, TRUE)],
                         n_eigen = support$n_eigen),
    grid = data.frame(interval = grid$interval, u = grid$xi, y = y,
                      x = density$x, f = density$f, F = cdf$F),
    F0 = F0, n = n, p = p, c = c)
  
  return (result)
}


# Estimation of the population eigenvalues --------------------------------------

#' Estimation of the population eigenvalues by inversion of the QuEST function
#'
#' Computes the estimator of Ledoit and Wolf (2015, Eq. (2.19))
#' \deqn{\hat{\tau} = \arg\min_{t \in [0, \infty)^p} \frac{1}{p}
#' \sum_{i=1}^p (q_{n,p}^i(t) - \lambda_i)^2,}
#' using `stats::optim` with method `"L-BFGS-B"` and the analytical gradient
#' of the objective function.
#'
#' Since the QuEST function is homogeneous of degree 1, the problem is solved
#' for the rescaled eigenvalues `lambda / mean(lambda)`, and the solution is
#' then scaled back.
#'
#' @param lambda vector of the p sample eigenvalues.
#' @param n (effective) sample size.
#' @param quest_method numerical method used to compute the QuEST function,
#' passed to `QuEST` as its argument `method`.
#' @param bounds constraints on the estimated population eigenvalues:
#' - `"none"`: they are only constrained to be positive, through
#'   `lower_bound`. This is the estimator of Ledoit and Wolf (2015).
#' - `"sample"`: they are constrained to lie between the smallest positive
#'   sample eigenvalue and the largest sample eigenvalue. This is an
#'   additional regularization, which stabilizes the estimation of the
#'   smallest population eigenvalues.
#' @param optim_control list of control parameters passed to `stats::optim`.
#' @param lower_bound lower bound on the rescaled population eigenvalues,
#' to keep them strictly positive (only used for `bounds = "none"`).
#'
#' @return a list with components `tau` (the estimated population eigenvalues,
#' sorted in increasing order), `initial_value`, `objective`, `convergence`,
#' `message` and `counts` (as returned by `stats::optim`).
#'
#' @noRd
estimate_eigenvalues_QuEST <- function(lambda, n, quest_method = "LW2017",
                                       bounds = "none",
                                       optim_control = list(),
                                       lower_bound = 1e-6, verbose = 0)
{
  p = length(lambda)
  lambda = sort(lambda)
  scale = mean(lambda)
  lambda_scaled = lambda / scale
  
  # Initial value
  if (p <= n) {
    t0 = lambda_scaled
  } else {
    # Interpolation of the non-zero eigenvalues, rescaled to the right trace
    nonzero = utils::tail(lambda_scaled, floor(n))
    t0 = stats::approx(x = seq(0, 1, length.out = length(nonzero)),
                       y = nonzero,
                       xout = seq(0, 1, length.out = p))$y
    t0 = t0 / mean(t0)
  }

  # Constraints
  if (bounds == "sample") {
    lower = min(lambda_scaled[lambda_scaled > 0])
    upper = max(lambda_scaled)
  } else {
    lower = lower_bound
    upper = Inf
  }
  t0 = pmin(pmax(t0, lower), upper)
  
  # Caching, since `optim` calls `fn` and `gr` at the same points
  last_t = NULL
  last_result = NULL
  evaluate = function(t) {
    if (!identical(t, last_t)) {
      last_result <<- QuEST(t = t, n = n, jacobian = TRUE,
                            method = quest_method)
      last_t <<- t
    }
    return (last_result)
  }
  fn = function(t) {
    result = evaluate(t)
    return (mean((result$q - lambda_scaled)^2))
  }
  gr = function(t) {
    result = evaluate(t)
    return (as.vector(2 / p * crossprod(result$jacobian,
                                        result$q - lambda_scaled)))
  }
  
  control = utils::modifyList(list(maxit = 1000), optim_control)
  if (verbose > 0) {
    control$trace = max(control$trace, verbose)
  }
  
  optimum = stats::optim(par = t0, fn = fn, gr = gr, method = "L-BFGS-B",
                         lower = lower, upper = upper, control = control)
  
  # With quest_method = "LW2017", the discretized QuEST function is not
  # continuous at the points where the number of intervals of the support
  # changes, since the number of grid points on each interval changes there.
  # An optimum located at such a point makes the line search of L-BFGS-B
  # terminate abnormally (code 52), and restarting the optimization from this
  # point does not improve it. Therefore this case is not considered as a
  # failure.
  if (!(optimum$convergence %in% c(0, 52))) {
    warning(UniversalShrink_warning_condition_base(
      message = paste0("The inversion of the QuEST function did not converge ",
                       "(code ", optimum$convergence, "): ",
                       optimum$message),
      subclass = "QuESTConvergenceWarning"))
  }
  
  return (list(tau = sort(optimum$par) * scale,
               initial_value = sort(t0) * scale,
               objective = optimum$value * scale^2,
               convergence = optimum$convergence,
               message = optimum$message,
               counts = optimum$counts))
}


# Stieltjes transform at given points ---------------------------------------------

#' The function Delta on the real line
#'
#' Delta(u) = u - c * u * sum_k w_k s_k / (s_k - u), for real u.
#'
#' @noRd
quest_Delta_real <- function(u, s, w, c)
{
  m_LH = as.vector((1 / outer(u, s, FUN = function(u, s) s - u)) %*% (w * s))
  return (u - c * u * m_LH)
}


#' Change of variable u = -1 / m_{\underline F}(x) at given points
#'
#' For each x > 0, computes u(x) = -1 / m_{\underline F}(x), where
#' m_{\underline F}(x) is the limit of the Stieltjes transform of the limiting
#' distribution of the eigenvalues of (1/n) Y Y' when z in C+ goes to x.
#'
#' - If x is in the support of F, u = xi + i y is the unique point with y > 0
#'   such that Delta(u) = x. Since Delta(xi + i y(xi)) is increasing in xi on
#'   each interval of the support in u-space, xi is found by bisection on the
#'   grid cell that contains x (all points are solved simultaneously).
#' - Otherwise, u is the unique real number outside the support in u-space,
#'   on the branch where Delta is increasing, such that Delta(u) = x.
#'
#' @param x vector of positive real numbers.
#' @inheritParams QuEST
#'
#' @return a complex vector of the same length as `x`.
#'
#' @noRd
quest_u_at <- function(x, t, n, grid_factor = 1, n_bisection = 50)
{
  steps = quest_density_on_grid(t = t, n = n, grid_factor = grid_factor)
  s = steps$groups$s
  w = steps$groups$w
  c = steps$c
  support = steps$support
  grid = steps$grid
  x_grid = steps$density$x
  n_intervals = length(support$u_lower)
  tol = 1e-14 * max(s)
  
  last_of_interval = cumsum(table(grid$interval))
  x_lower = x_grid[grid$weight == 0]
  x_upper = x_grid[grid$weight == 1]
  
  interval_of_x = findInterval(x, x_lower)
  inside = interval_of_x >= 1 & x <= x_upper[pmax(interval_of_x, 1)]
  
  result = complex(length(x))
  
  # Inside the support: bisection on the grid cell containing x
  if (any(inside)) {
    x_in = x[inside]
    j = findInterval(x_in, x_grid)
    j = pmin(j, last_of_interval[interval_of_x[inside]] - 1)
    lower = grid$xi[j]
    upper = grid$xi[j + 1]
    
    for (iter in seq_len(n_bisection)) {
      middle = (lower + upper) / 2
      y_middle = quest_solve_y(xi = middle, s = s, w = w, c = c)
      x_middle = quest_density(xi = middle, y = y_middle, s = s, w = w, c = c)$x
      below = x_middle < x_in
      lower[below] = middle[below]
      upper[!below] = middle[!below]
    }
    
    u_in = (lower + upper) / 2
    y_in = quest_solve_y(xi = u_in, s = s, w = w, c = c)
    result[inside] = complex(real = u_in, imaginary = y_in)
  }
  
  # Outside the support: real solution of Delta(u) = x
  for (index in which(!inside)) {
    x0 = x[index]
    i = interval_of_x[index]
    f = function(u) { quest_Delta_real(u, s = s, w = w, c = c) - x0 }
    
    if (i == 0) {
      # Below the support: u in (-Inf, u_lower[1])
      upper = support$u_lower[1]
      width = 1 + abs(upper)
      while (f(upper - width) > 0) { width = 2 * width }
      lower = upper - width
    } else if (i < n_intervals) {
      # In a gap of the support
      lower = support$u_upper[i]
      upper = support$u_lower[i + 1]
    } else {
      # Above the support: u in (u_upper[nu], Inf)
      lower = support$u_upper[n_intervals]
      width = 1 + abs(lower)
      while (f(lower + width) < 0) { width = 2 * width }
      upper = lower + width
    }
    
    result[index] = quest_uniroot(f, lower = lower, upper = upper, tol = tol)
  }
  
  return (result)
}


#' Change of variable u = -1 / m_{\underline F}(0) at zero
#'
#' When p > n, m_{\underline F}(0) is the unique positive solution of
#' Eq. (3.10) of Ledoit and Wolf (2015). Equivalently, u_0 is the unique
#' negative solution of c * (1/p) * sum_i t_i / (t_i - u) = 1.
#'
#' @inheritParams QuEST
#'
#' @noRd
quest_u0 <- function(t, n)
{
  quest_check_arguments(t = t, n = n)
  
  p = length(t)
  c = p / n
  groups = quest_group_eigenvalues(t)
  s = groups$s
  w = groups$w
  
  if (c * sum(w) <= 1) {
    stop(UniversalShrink_error_condition_base(
      message = paste0("The limiting distribution of the sample eigenvalues ",
                       "has no mass at zero coming from p > n: the number of ",
                       "non-zero population eigenvalues must be larger ",
                       "than n."),
      subclass = "InvalidArgumentError",
      argument = "t"))
  }
  
  f = function(u) { c * sum(w * s / (s - u)) - 1 }
  
  return (quest_uniroot(f, lower = - 2 * c * sum(w * s), upper = 0,
                        tol = 1e-14 * max(s)))
}


#' Nonlinear shrinkage of the sample eigenvalues based on the QuEST function
#'
#' Computes the nonlinear shrinkage formula of Ledoit and Wolf (2015),
#' Eqs. (3.6), (3.8) and (3.11), for the population eigenvalues `t`.
#' Using the change of variable u = -1 / m_{\underline F}, it can be
#' rewritten as
#' - d_i = |u(lambda_i)|^2 / lambda_i if lambda_i > 0,
#' - d_i = -u_0 / (c - 1) if lambda_i = 0 (in the case p > n).
#'
#' @param lambda vector of sample eigenvalues. Exact zeros are treated as
#' the zero eigenvalues of a singular sample covariance matrix.
#' @inheritParams QuEST
#'
#' @return the vector of shrunk eigenvalues, in the same order as `lambda`.
#'
#' @noRd
quest_nonlinear_shrinkage <- function(lambda, t, n, grid_factor = 1)
{
  c = length(t) / n
  d = numeric(length(lambda))
  positive = lambda > 0
  
  if (any(positive)) {
    u = quest_u_at(x = lambda[positive], t = t, n = n,
                   grid_factor = grid_factor)
    d[positive] = Mod(u)^2 / lambda[positive]
  }
  if (any(!positive)) {
    u0 = quest_u0(t = t, n = n)
    d[!positive] = - u0 / (c - 1)
  }
  
  return (d)
}


# Angle between sample and population eigenvectors -----------------------------

#' Estimator of the squared dot product of sample and population eigenvectors
#'
#' Computes the estimator theta(lambda_i, t_j) of the dimension-normalized
#' squared dot product p (u_i' v_j)^2 between the i-th sample eigenvector and
#' the j-th population eigenvector, given in Eqs. (8) and (27) of Ledoit and
#' Wolf (2021):
#' - for lambda_i > 0,
#'   theta = c lambda_i t_j /
#'   |t_j (1 - c - c lambda_i m_F(lambda_i)) - lambda_i|^2,
#' - for lambda_i = 0 (null space, when p > n),
#'   theta = 1 / ((1 - 1/c) (1 + m_{\underline F}(0) t_j)).
#'
#' Using the change of variable u = -1 / m_{\underline F}, we have
#' 1 - c - c lambda m_F(lambda) = lambda / u, so that the first formula can be
#' rewritten as theta = c t_j |u|^2 / (lambda |t_j - u|^2).
#'
#' @param lambda vector of sample eigenvalues. Exact zeros are treated as
#' the zero eigenvalues of a singular sample covariance matrix.
#' @inheritParams QuEST
#'
#' @return a matrix of size `length(lambda) * length(t)` whose (i, j)-th
#' entry is theta(lambda_i, t_j).
#'
#' @references
#' Ledoit, O. and Wolf, M. (2021). Shrinkage estimation of large covariance
#' matrices: Keep it simple, statistician? Journal of Multivariate Analysis,
#' 186, 104796.
#'
#' @noRd
quest_squared_dot_product <- function(lambda, t, n, grid_factor = 1)
{
  p = length(t)
  c = p / n
  theta = matrix(0, nrow = length(lambda), ncol = p)
  positive = lambda > 0
  
  if (any(positive)) {
    u = quest_u_at(x = lambda[positive], t = t, n = n,
                   grid_factor = grid_factor)
    distance2 = Mod(outer(u, t, FUN = function(u, t) t - u))^2
    theta[positive, ] = c * outer(Mod(u)^2 / lambda[positive], t) / distance2
  }
  if (any(!positive)) {
    m0 = - 1 / quest_u0(t = t, n = n)
    theta[!positive, ] = matrix(1 / ((1 - 1 / c) * (1 + m0 * t)),
                                nrow = sum(!positive), ncol = p, byrow = TRUE)
  }
  
  return (theta)
}


#' Nonlinear shrinkage formulas of Ledoit and Wolf (2021)
#'
#' Computes the shrunk eigenvalues phi(lambda_i) of the covariance matrix
#' estimator sum_i phi(lambda_i) u_i u_i' that is asymptotically optimal for a
#' given loss function, using the estimator of the squared dot product of
#' sample and population eigenvectors (`quest_squared_dot_product`).
#'
#' Currently implemented:
#' - `type = "invQuad"`: Inverse Quadratic loss ||S^{-1} Sigma - I||_F^2 / p
#'   (Theorem 6, Eq. (15), and Table 4 for the null space):
#'   phi(lambda_i) = sum_j t_j^2 theta(lambda_i, t_j) /
#'                   sum_j t_j theta(lambda_i, t_j).
#'
#' @param lambda vector of sample eigenvalues. Exact zeros are treated as
#' the zero eigenvalues of a singular sample covariance matrix.
#' @param type name of the loss function.
#' @inheritParams QuEST
#'
#' @return the vector of shrunk eigenvalues (of the covariance matrix), in the
#' same order as `lambda`.
#'
#' @noRd
quest_shrinkage_LW2021 <- function(lambda, t, n, type = "invQuad",
                                   grid_factor = 1)
{
  type = match.arg(type, choices = c("invQuad"))
  
  theta = quest_squared_dot_product(lambda = lambda, t = t, n = n,
                                    grid_factor = grid_factor)
  
  phi = switch(
    type,
    "invQuad" = as.vector(theta %*% t^2) / as.vector(theta %*% t)
  )
  
  return (phi)
}
