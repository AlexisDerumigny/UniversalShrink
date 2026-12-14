# Data-driven selection of the order m of the higher-order shrinkage
# estimator of the covariance matrix.
#
# The estimated loss L_hat(m) is nondecreasing in m, and satisfies the recursion
#   L_hat(m) = L_hat(m - 1) + psi_hat(m - 1)^2 * xi_m,   L_hat(0) = q_1^2,
# where xi_m = |M_n(m)| / |M_n(m-1)| and
#   psi_hat(m - 1) = (f_hat_m - m_tilde(m - 1)' alpha_hat(m - 1)) / xi_m.
# All the estimators of order 0, ..., m_max can therefore be obtained in one
# pass, which is implemented in `compute_cov_hos_path()`.


#' Path of the higher-order shrinkage estimators of orders 0, ..., m_max
#' 
#' Computes, in one pass, the coefficients of the estimators of all orders
#' from 0 to `m_max` using the recursion of the paper, together with the
#' estimated loss and its relative gain at each order.
#' 
#' @param S sample covariance matrix.
#' @param m_max maximum order. Non-negative integer.
#' @inheritParams compute_M_covariance
#' 
#' @returns a list with components
#' \itemize{
#'   \item `m`: the orders `0:m_max` (possibly truncated, see `m_max_valid`).
#'   \item `alpha`: a list of length `m_max + 1`. Its `k + 1`-th element is
#'   the vector of coefficients `alpha_hat(k)` (of size `k + 1`).
#'   \item `xi`, `psi`: vectors of size `m_max + 1` (`NA` for order 0).
#'   \item `loss_hat`: estimated loss for each order.
#'   \item `rel_gain`: relative gain 
#'   `(loss_hat(k) - loss_hat(k - 1)) / loss_hat(k - 1)` (`NA` for order 0).
#'   \item `m_max_valid`: largest order for which the recursion was
#'   numerically valid (i.e. `xi_k` finite and positive). Equal to `m_max`
#'   unless a numerical problem occurred.
#' }
#' All components are truncated at `m_max_valid`.
#' 
#' @noRd
compute_cov_hos_path <- function(S, c_n, m_max, verbose = 0,
                                 mpfr = FALSE, precBits = 2^16)
{
  p = nrow(S)
  q1 = tr(S) / p
  
  if (m_max == 0){
    return (list(m = 0L, alpha = list(q1), xi = NA_real_, psi = NA_real_,
                 loss_hat = q1^2, rel_gain = NA_real_, m_max_valid = 0L))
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
  
  recursion = compute_M_inverse(
    m = m_max, all_tr0 = 1, all_tr = all_tr / p, verbose = verbose,
    mpfr = mpfr, precBits = precBits, return_path = TRUE)
  
  xi = c(NA_real_, recursion$xi)
  psi = rep(NA_real_, m_max + 1)
  alpha = vector("list", m_max + 1)
  loss_hat = rep(NA_real_, m_max + 1)
  rel_gain = rep(NA_real_, m_max + 1)
  
  alpha[[1]] = q1
  loss_hat[1] = q1^2
  m_max_valid = m_max
  
  for (k in seq_len(m_max)){
    xi_k = xi[k + 1]
    if (!is.finite(xi_k) || xi_k <= 0){
      m_max_valid = k - 1L
      break
    }
    
    m_tilde = all_tr[k:(2 * k - 1)] / p
    psi_k = (f[k] - sum(m_tilde * alpha[[k]])) / xi_k
    
    psi[k + 1] = psi_k
    alpha[[k + 1]] = c(alpha[[k]] - psi_k * recursion$corr[[k]], psi_k)
    gain = psi_k^2 * xi_k
    loss_hat[k + 1] = loss_hat[k] + gain
    rel_gain[k + 1] = gain / loss_hat[k]
  }
  
  keep = seq_len(m_max_valid + 1)
  return (list(m = seq_len(m_max_valid + 1) - 1L,
               alpha = alpha[keep], xi = xi[keep], psi = psi[keep],
               loss_hat = loss_hat[keep], rel_gain = rel_gain[keep],
               m_max_valid = as.integer(m_max_valid)))
}
