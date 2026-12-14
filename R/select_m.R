# Data-driven selection of the order m of the higher-order shrinkage
# estimators (covariance and precision matrices).
#
# The estimated loss L_hat(m) is monotone in m, and satisfies the recursion
#   L_hat(m) = L_hat(m - 1) +- psi_hat(m - 1)^2 * xi_m,
# where xi_m = |M_n(m)| / |M_n(m-1)| and
#   psi_hat(m - 1) = (hm_m - m_tilde(m - 1)' alpha_hat(m - 1)) / xi_m.
# (+ for covariance matrices, where the loss is increasing in m, and - for
# precision matrices, where it is decreasing.)
# All the estimators of order 0, ..., m_max can therefore be obtained in one
# pass, which is implemented in `compute_hos_path()`. The adapters
# `compute_cov_hos_path()` (and the ones for precision matrices) compute the
# ingredients specific to each estimator.


#' Path of the higher-order shrinkage estimators of orders 0, ..., m_max
#' 
#' Generic recursion, shared by the covariance and the precision estimators.
#' It computes, in one pass, the coefficients of the estimators of all orders
#' from 0 to `m_max` using the recursion of the paper, together with the
#' estimated loss and its relative gain at each order.
#' 
#' The matrix `M(k)` is the Hankel matrix with entries `M[i, j] = h[i + j - 1]`
#' where `h = c(M00, all_tr)`, for `i, j = 1, ..., k + 1`.
#' 
#' @param hm vector of size `m_max + 1` containing `hat m(m_max)`.
#' Its first `k + 1` entries are `hat m(k)`.
#' @param all_tr the entries of the Hankel matrix after the first one,
#' a vector of size at least `2 * m_max`.
#' @param M00 first entry of the Hankel matrix, i.e. `M(0)`.
#' @param L0 estimated loss of order 0.
#' @param loss_direction `"increasing"` (covariance case, where the loss
#' measures the quality of the approximation) or `"decreasing"` (precision
#' case, where the loss is the distance to the target).
#' @inheritParams compute_M_inverse
#' 
#' @returns a list with components
#' \itemize{
#'   \item `m`: the orders `0:m_max_valid`.
#'   \item `alpha`: a list. Its `k + 1`-th element is
#'   the vector of coefficients `alpha_hat(k)` (of size `k + 1`).
#'   \item `xi`, `psi`: vectors (`NA` for order 0).
#'   \item `gain`: `psi^2 * xi`, i.e. the absolute change of the loss between
#'   order `k - 1` and `k` (`NA` for order 0).
#'   \item `loss_hat`: estimated loss for each order.
#'   \item `rel_gain`: relative change of the loss 
#'   `gain(k) / loss_hat(k - 1)` (`NA` for order 0).
#'   \item `m_max_valid`: largest order for which the recursion was
#'   numerically valid (i.e. `xi_k` finite and positive). Equal to `m_max`
#'   unless a numerical problem occurred.
#' }
#' All components are truncated at `m_max_valid`.
#' 
#' @noRd
compute_hos_path <- function(hm, all_tr, M00, L0,
                             loss_direction = c("increasing", "decreasing"),
                             verbose = 0, mpfr = FALSE, precBits = 2^16)
{
  loss_direction = match.arg(loss_direction)
  loss_sign = if (loss_direction == "increasing") 1 else -1
  
  m_max = length(hm) - 1L
  alpha0 = hm[1] / M00
  
  if (m_max == 0){
    return (list(m = 0L, alpha = list(alpha0), xi = NA_real_, psi = NA_real_,
                 gain = NA_real_, loss_hat = L0, rel_gain = NA_real_,
                 m_max_valid = 0L))
  }
  
  recursion = compute_M_inverse(
    m = m_max, all_tr0 = 1 / M00, all_tr = all_tr, verbose = verbose,
    mpfr = mpfr, precBits = precBits, return_path = TRUE)
  
  xi = c(NA_real_, recursion$xi)
  psi = rep(NA_real_, m_max + 1)
  gain = rep(NA_real_, m_max + 1)
  alpha = vector("list", m_max + 1)
  loss_hat = rep(NA_real_, m_max + 1)
  rel_gain = rep(NA_real_, m_max + 1)
  
  alpha[[1]] = alpha0
  loss_hat[1] = L0
  m_max_valid = m_max
  
  for (k in seq_len(m_max)){
    xi_k = xi[k + 1]
    if (!is.finite(xi_k) || xi_k <= 0){
      m_max_valid = k - 1L
      break
    }
    
    m_tilde = all_tr[k:(2 * k - 1)]
    psi_k = (hm[k + 1] - sum(m_tilde * alpha[[k]])) / xi_k
    
    psi[k + 1] = psi_k
    alpha[[k + 1]] = c(alpha[[k]] - psi_k * recursion$corr[[k]], psi_k)
    gain[k + 1] = psi_k^2 * xi_k
    loss_hat[k + 1] = loss_hat[k] + loss_sign * gain[k + 1]
    rel_gain[k + 1] = gain[k + 1] / loss_hat[k]
  }
  
  keep = seq_len(m_max_valid + 1)
  return (list(m = keep - 1L,
               alpha = alpha[keep], xi = xi[keep], psi = psi[keep],
               gain = gain[keep], loss_hat = loss_hat[keep],
               rel_gain = rel_gain[keep],
               m_max_valid = as.integer(m_max_valid)))
}


#' Path of the higher-order shrinkage estimators of the covariance matrix
#' 
#' Computes the traces of the powers of `S` and the estimators of `f_j`,
#' and then calls `compute_hos_path()`.
#' 
#' @param S sample covariance matrix.
#' @param m_max maximum order. Non-negative integer.
#' @inheritParams compute_M_covariance
#' 
#' @noRd
compute_cov_hos_path <- function(S, c_n, m_max, verbose = 0,
                                 mpfr = FALSE, precBits = 2^16)
{
  p = nrow(S)
  q1 = tr(S) / p
  
  if (m_max == 0){
    return (compute_hos_path(hm = q1, all_tr = numeric(0), M00 = 1, L0 = q1^2,
                             loss_direction = "increasing"))
  }
  
  list_power_S = list()
  power_S = S
  for (k in seq_len(2 * m_max)){
    if (k > 1){
      power_S = power_S %*% S
    }
    list_power_S[[k]] <- power_S
  }
  
  all_tr = compute_trace_power_matrix(list_power_S = list_power_S,
                                      m = 2 * m_max, verbose = verbose - 1)
  u = compute_HigherOrderCov_hat_u(m = m_max + 1, c_n = c_n, p = p,
                                   verbose = verbose - 1, all_tr = all_tr)
  # f[j] does not depend on m_max, so this also contains f_hat for all
  # smaller orders.
  f = compute_HigherOrderCov_hat_f(u = u, m = m_max, p = p,
                                   verbose = verbose - 1, all_tr = all_tr)
  
  return (compute_hos_path(
    hm = c(q1, f), all_tr = all_tr / p, M00 = 1, L0 = q1^2,
    loss_direction = "increasing", verbose = verbose,
    mpfr = mpfr, precBits = precBits))
}


#' Joint path over a grid of regularization parameters t
#' 
#' For the estimators depending on a regularization parameter `t` (ridge and
#' Moore-Penrose-ridge), `m` and `t` are selected jointly. For each `t` of the
#' grid, `path_fun(t)` computes the path of the estimators of orders
#' `0, ..., m_max`. For each order `k`, these paths are then aggregated into
#' \itemize{
#'   \item `loss_hat[k]`: the minimum over the grid of the estimated loss of
#'   order `k`, reached at `t_hat[k]`;
#'   \item `gain[k]`: the supremum over the grid of the absolute change of the
#'   loss between orders `k - 1` and `k`;
#'   \item `rel_gain[k] = gain[k] / loss_hat[k - 1]`, i.e. the supremum
#'   criterion of the paper, with the minimum over `t` of the loss of order
#'   `k - 1` as normalization.
#' }
#' The result has the same structure as the output of `compute_hos_path()`
#' (with `loss_hat`, `rel_gain`, `m_max_valid`), so that the same selection
#' criteria can be used.
#' 
#' A grid point `t` for which `path_fun` fails, or for which the path is
#' invalid (see `compute_hos_path()`) beyond some order, is ignored for the
#' orders that are not valid for it, both for the minimum of the loss and for
#' the supremum of the gains. `m_max_valid` is the largest order that is valid
#' for at least one grid point.
#' 
#' @param path_fun function of `t`, returning the output of
#' `compute_hos_path()`.
#' @param grid numeric vector of positive values of `t`.
#' 
#' @returns a list with the components `m`, `loss_hat`, `gain`, `rel_gain`,
#' `t_hat`, `m_max_valid` and also the matrices `loss_matrix`, `gain_matrix`
#' (one row per order, one column per element of `grid`) and `grid`.
#' 
#' @noRd
compute_joint_hos_path <- function(path_fun, grid, call = NULL)
{
  if (!is.numeric(grid) || length(grid) == 0 || any(!is.finite(grid)) ||
      any(grid <= 0)){
    stop(UniversalShrink_error_condition_base(
      message = "`grid` must be a non-empty vector of positive numbers.",
      subclass = "InvalidArgumentError", call = call) )
  }
  
  paths = lapply(grid, function(t){
    tryCatch(path_fun(t), error = function(e) NULL)
  })
  
  m_max_valid_by_t = vapply(
    paths, function(path) if (is.null(path)) -1L else path$m_max_valid,
    integer(1))
  
  if (all(m_max_valid_by_t < 0)){
    stop(UniversalShrink_error_condition_base(
      message = paste0(
        "The computation of the estimators failed for all the values of ",
        "t of the grid."),
      subclass = c("NumericalError", "GridFailureError"), call = call) )
  }
  
  K = max(m_max_valid_by_t)
  loss_matrix = matrix(NA_real_, nrow = K + 1, ncol = length(grid))
  gain_matrix = loss_matrix
  
  for (b in seq_along(grid)){
    if (m_max_valid_by_t[b] >= 0){
      rows = seq_len(m_max_valid_by_t[b] + 1)
      loss_matrix[rows, b] = paths[[b]]$loss_hat
      gain_matrix[rows, b] = paths[[b]]$gain
    }
  }
  
  # Every order <= K is valid for at least one grid point
  loss_hat = apply(loss_matrix, 1, min, na.rm = TRUE)
  t_hat = grid[apply(loss_matrix, 1, which.min)]
  gain = apply(gain_matrix, 1, function(x){
    if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  })
  rel_gain = c(NA_real_, gain[-1] / loss_hat[-(K + 1)])
  
  return (list(m = 0:K, loss_hat = loss_hat, gain = gain, rel_gain = rel_gain,
               t_hat = t_hat, m_max_valid = as.integer(K),
               loss_matrix = loss_matrix, gain_matrix = gain_matrix,
               grid = grid))
}


#' Joint selection of m and t from a grid of t
#' 
#' @inheritParams select_m_from_path
#' @inheritParams compute_joint_hos_path
#' 
#' @returns a list with the selected order `m`, the corresponding `t` (the
#' minimizer over the grid of the estimated loss of order `m`, `NA` if `m = 0`),
#' and a data frame `selection` with columns `m`, `loss_hat` (minimum over the
#' grid), `rel_gain` (sup criterion) and `t_hat`.
#' 
#' @noRd
select_m_and_t <- function(path_fun, grid, criterion, m_max, epsilon,
                           call = NULL)
{
  joint = compute_joint_hos_path(path_fun = path_fun, grid = grid, call = call)
  m = select_m_from_path(joint, criterion = criterion, m_max = m_max,
                         epsilon = epsilon, call = call)
  
  selection = data.frame(m = joint$m, loss_hat = joint$loss_hat,
                         rel_gain = joint$rel_gain, t_hat = joint$t_hat)
  # The order 0 does not depend on t
  selection$t_hat[1] = NA_real_
  
  t = selection$t_hat[m + 1]
  
  return (list(m = m, t = t, selection = selection))
}


#' Quantities common to the ridge-type estimators, for the selection of m
#' 
#' @param t the value of `t` if it is known, `NULL` otherwise.
#' @inheritParams cov_with_centering
#' @inheritParams ridge_higher_order_shrinkage
#' 
#' @returns a list with `n`, `p`, `c_n`, `S`, `q1`, `q2`, and `grid`, the grid
#' of values of `t` on which the selection is performed: `t` if it is known,
#' otherwise `optimizationControls$grid` or the default grid.
#' 
#' @noRd
prepare_ridge_type_selection <- function(X, centeredCov, t, optimizationControls,
                                         verbose = 0)
{
  n = nrow(X)
  p = ncol(X)
  
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov,
                       verbose = verbose)
  S = cov_with_centering(X = X, centeredCov = centeredCov)
  q1 = tr(S) / p
  q2 = tr(S %*% S) / p - c_n * q1^2
  
  if (!is.null(t)){
    grid = t
  } else if (!is.null(optimizationControls$grid)){
    grid = optimizationControls$grid
  } else {
    grid = grid_optimization_default(
      S = S, c_n = c_n, p = p, n = n, centeredCov = centeredCov,
      max_length = optimizationControls$max_length, verbose = verbose)
  }
  
  return (list(n = n, p = p, c_n = c_n, S = S, q1 = q1, q2 = q2, grid = grid))
}


#' Path of estimators from the output of the `compute_M_t_*` functions
#' 
#' @param estimatedM output of `compute_M_t_ridge()` or `compute_M_t_MPR()`
#' @param q1 first moment, only used to compute the loss at order 0.
#' 
#' @noRd
hos_path_precision_from_M <- function(estimatedM, verbose = 0,
                                      mpfr = FALSE, precBits = 2^16)
{
  s2 = estimatedM$s2
  hm = estimatedM$hm
  
  return (compute_hos_path(
    hm = hm, all_tr = s2[-1], M00 = s2[1], L0 = 1 - hm[1]^2 / s2[1],
    loss_direction = "decreasing", verbose = verbose,
    mpfr = mpfr, precBits = precBits))
}


#' Criterion: relative decrease of the estimated loss
#' 
#' Returns the first order `m` such that the estimated relative gain of
#' going from order `m` to order `m + 1` is smaller than `epsilon`, i.e.
#' `m = k - 1` for the first `k >= 1` with `rel_gain[k] < epsilon`.
#' 
#' @returns an integer in `path$m`, or `NA_integer_` if the criterion is not
#' met by any order of the path.
#' 
#' @noRd
criterion_relative_loss_decrease <- function(path, epsilon)
{
  check_epsilon(epsilon)
  
  # rel_gain[1] is NA (order 0)
  idx = which(path$rel_gain < epsilon)
  if (length(idx) == 0){
    return (NA_integer_)
  }
  
  # idx is the position of order k = idx - 1 in the path, and we select k - 1.
  return (as.integer(path$m[min(idx)] - 1L))
}


check_epsilon <- function(epsilon, call = sys.call(-1))
{
  if (!is.numeric(epsilon) || length(epsilon) != 1 || !is.finite(epsilon) ||
      epsilon <= 0){
    stop(UniversalShrink_error_condition_base(
      message = paste0("`epsilon` must be a positive number, but we see: ",
                       "epsilon = ", utils::capture.output(dput(epsilon))),
      subclass = "InvalidArgumentError",
      call = call
    ) )
  }
  invisible(NULL)
}


#' Selection of the order m from a path of estimators
#' 
#' @param path output of `compute_cov_hos_path()`.
#' @param criterion either the name of a criterion (currently only
#' `"relative_loss_decrease"`) or a function `function(path, ...)` returning
#' the selected order (an element of `path$m`), or `NA` when the criterion is
#' not met by any order of the path.
#' @param m_max the maximum order that was requested when computing `path`.
#' @param ... arguments passed to the criterion (e.g. `epsilon`).
#' 
#' If the criterion is not met by any valid order, the largest valid order is
#' selected and a warning is raised: `MaxOrderReached_Warning` if `m_max` was
#' reached, and `NumericalInstability_Warning` if the path was truncated because
#' the recursion became numerically invalid before `m_max`. No warning is
#' raised if the criterion is met before any numerical problem.
#' 
#' @returns the selected order `m`, an integer.
#' 
#' @noRd
select_m_from_path <- function(path, criterion = "relative_loss_decrease",
                               m_max = path$m_max_valid, ..., call = NULL)
{
  if (is.character(criterion)){
    criterion = match.arg(criterion, choices = "relative_loss_decrease")
    criterion_fun = criterion_relative_loss_decrease
  } else if (is.function(criterion)){
    criterion_fun = criterion
  } else {
    stop(UniversalShrink_error_condition_base(
      message = "`criterion` must be a character string or a function.",
      subclass = "InvalidArgumentError", call = call) )
  }
  
  selected = criterion_fun(path, ...)
  
  if (is.na(selected)){
    selected = path$m_max_valid
    
    if (path$m_max_valid < m_max){
      warning(UniversalShrink_warning_condition_base(
        message = paste0(
          "The selection criterion was not met for any order up to ",
          path$m_max_valid, ", and the recursion became numerically unstable ",
          "at order ", path$m_max_valid + 1, ". The order m = ", selected,
          " is returned."),
        subclass = "NumericalInstability_Warning", call = call) )
    } else {
      warning(UniversalShrink_warning_condition_base(
        message = paste0(
          "The selection criterion was not met for any order up to m_max = ",
          m_max, ". Consider increasing `m_max`. The order m = ", selected,
          " is returned."),
        subclass = "MaxOrderReached_Warning", call = call) )
    }
  }
  
  return (as.integer(selected))
}
