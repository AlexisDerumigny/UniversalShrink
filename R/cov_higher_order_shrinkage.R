

#' Higher order shrinkage for estimation of the covariance matrix
#'
#' This function computes an estimator of the covariance matrix using
#' the polynomial
#' \deqn{
#' \mathbf{S}_{n;HOS}(m)=\hat{\alpha}_0(m)\mathbf{I}_p
#' +\sum_{j=1}^m\hat{\alpha}_j(m)\mathbf{S}_n^j,
#' }
#' where \eqn{\hat{\boldsymbol{\alpha}}(m)
#' =(\hat{\alpha}_0(m),\hat{\alpha}_1(m),\ldots,
#' \hat{\alpha}_m(m))^\top} is given by
#' \deqn{
#' \hat{\boldsymbol{\alpha}}(m)
#' =\mathbf{M}_n(m)^{-1}\hat{\mathbf{m}}(m)
#' }
#' with
#' \deqn{
#' \hat{\mathbf{m}}(m)=
#' \begin{pmatrix}
#' \hat{f}_0\\
#' \hat{f}_1\\
#' \vdots\\
#' \hat{f}_m
#' \end{pmatrix}
#' \quad \text{and}\quad
#' \mathbf{M}_n(m)=
#' \begin{pmatrix}
#' 1 & \hat{t}_1 & \ldots & \hat{t}_m\\
#' \hat{t}_1 & \hat{t}_2 & \ldots & \hat{t}_{m+1}\\
#' \vdots & \vdots & \ddots & \vdots\\
#' \hat{t}_m & \hat{t}_{m+1} & \ldots & \hat{t}_{2m}
#' \end{pmatrix},
#' }
#' where \eqn{\hat{t}_j=p^{-1}\operatorname{tr}(\mathbf{S}_n^j)},
#' \eqn{\mathbf{S}_n} is the sample covariance matrix and
#' \eqn{\mathbf{I}_p} is the identity matrix of size \eqn{p}.
#' The terms \eqn{\hat{f}_j} are computed using partial Bell
#' polynomials and consistent estimators of the population moments.
#' This procedure ensures that the loss 
#' \eqn{||\mathbf{S}_{n;HOS}(m)-\boldsymbol{\Sigma}||^2_F}
#' is asymptotically minimized with probability one.
#' 
#' @template param-X
#' 
#' @inheritParams cov_with_centering
#' 
#' @param m the order of the shrinkage. It must be an integer larger or equal
#' to 0, or `"auto"` (the default) to select it from the data, see 
#' `m_max`, `epsilon` and `criterion` below. 
#' @param warn_large_m If `TRUE`, a warning is raised when `m` (or `m_max` if
#' `m = "auto"`) is too large compared to `p`, as the asymptotic validity of the
#' estimators requires `p` to be (much) larger than `m`.
#' 
#' @template param-m-selection
#' @template param-mpfr
#' 
#' @template returns-EstimatedCovarianceMatrix
#' 
#' @details
#' When `m = "auto"`, the estimated loss \eqn{\hat{L}_2(m)} of the
#' estimator of order `m` is nondecreasing in `m`, and satisfies a recursion
#' that allows to compute it for all orders up to `m_max` at once. 
#' The returned object then additionally contains the selected `m` and 
#' a data frame `selection` with the columns `m`, `loss_hat` (the estimated
#' loss) and `rel_gain` (its relative increase from order `m - 1` to `m`).
#' 
#' @examples
#' p = 100
#' n = 20
#' Sigma = diag(seq(1, 0.02, length.out = p))
#' mu = rep(0, p)
#' 
#' X <- MASS::mvrnorm(n = n, mu = mu, Sigma = Sigma)
#' estimatedCov_sample = cov(X)
#' estimatedCov_analytical = cov_analytical_NL_shrinkage(X)
#' estimatedCov_QIS = cov_quadratic_inverse_shrinkage(X)
#' 
#' # We now compare the distances between the truth and the estimators.
#' Losses(estimatedCov_sample, Sigma, type = "covariance")
#' Losses(estimatedCov_analytical, Sigma)
#' Losses(estimatedCov_QIS, Sigma)
#' 
#' # Data-driven choice of the order m
#' estimatedCov_auto = cov_higher_order_shrinkage(X, m = "auto", m_max = 4,
#'                                                warn_large_m = FALSE)
#' estimatedCov_auto$m
#' estimatedCov_auto$selection
#' 
#' for (m in 0:3){
#'   estimatedCov_shrink_higher = cov_higher_order_shrinkage(X, m = m)
#'   
#'   loss = LossFrobenius2(estimatedCov_shrink_higher, Sigma)
#'   cat("m = ", m, ", loss = ", loss, "\n")
#'   
#'   print(coef(estimatedCov_shrink_higher))
#'   cat("\n")
#' }
#' 
#' oracle_Estimator = cov_NL_oracle(X, Sigma = Sigma)
#' Losses(oracle_Estimator, Sigma)
#' 
#' 
#' \donttest{
#' # Example of spiked covariance matrix model
#' 
#' p1 <- 0.2*p
#' p2 <- 0.4*p
#' X0 <- matrix(rnorm(p * 10*p), nrow = p, ncol = 10*p)
#' H <- eigen(X0 %*% t(X0))$vectors
#' 
#' eigenvalues = c(rep(1, p1) , rep(3, p2) , rep(5, p-p1-p2-1), sqrt(p))
#' D <- diag(eigenvalues)
#' sqD <- diag(sqrt(eigenvalues))
#' 
#' Sigma <- H %*% D %*% t(H)
#' }
#' 
#' @export
cov_higher_order_shrinkage <- function(
    X, centeredCov = TRUE, m = "auto", verbose = 0,
    mpfr = FALSE, precBits = 2^16, warn_large_m = TRUE,
    m_max = 5, epsilon = 0.01, criterion = "relative_loss_decrease")
{
  call_ = match.call()
  
  if (verbose > 0){
    cat("Starting `cov_higher_order_shrinkage`...\n")
  }
  check_Rmpfr(mpfr)
  
  # Get sizes of X
  n = nrow(X)
  p = ncol(X)
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov, verbose = verbose)
  
  # Identity matrix of size p
  Ip = diag(nrow = p)
  
  # Sample covariance matrix
  S <- cov_with_centering(X = X, centeredCov = centeredCov)
  
  selection = NULL
  
  if (identical(m, "auto")){
    check_large_m(warn = warn_large_m, p = p, m = m_max)
    
    path = compute_cov_hos_path(S = S, c_n = c_n, m_max = m_max,
                                verbose = verbose, mpfr = mpfr,
                                precBits = precBits)
    m = select_m_from_path(path, criterion = criterion, m_max = m_max,
                           epsilon = epsilon, call = call_)
    alpha = path$alpha[[m + 1]]
    
    selection = data.frame(
      m = path$m, loss_hat = path$loss_hat, rel_gain = path$rel_gain)
    estimatedM = list()
    
    if (verbose > 0){
      cat("*  Selected m = ", m, "\n")
    }
    
  } else {
    check_large_m(warn = warn_large_m, p = p, m = m)
    
    if (verbose > 0){
      cat("*  m = ", m, "\n")
    }
    estimatedM = NULL
  }
  
  list_power_S = list()
  power_S = Ip
  
  for (k in seq_len(2 * m)){
    if (k == 1){
      power_S = S
    } else {
      power_S = power_S %*% S
    }
    list_power_S[[k]] <- power_S
  }
  
  if (is.null(estimatedM)){
    estimatedM = compute_M_covariance(
      m = m, c_n = c_n, p = p, S = S, verbose = verbose,
      list_power_S = list_power_S, mpfr = mpfr, precBits = precBits)
    
    alpha = estimatedM$invM %*% estimatedM$hm
  }
  
  if (verbose > 0){
    cat("Optimal alpha: \n")
    print(alpha)
  }
  
  estimated_covariance_matrix = alpha[1] * Ip
  
  # Here the case m = 0 is handled since seq_len(0)=numeric(0)
  # and therefore skips the loop.
  for (k in seq_len(m)){
    estimated_covariance_matrix = estimated_covariance_matrix + 
      alpha[k + 1] * list_power_S[[k]]
  }
  
  result = new_estimated_covariance_matrix(
    estimate = estimated_covariance_matrix,
    n = n,
    p = p,
    centeredCov = centeredCov,
    method = "cov_higher_order_shrinkage",
    call = call_,
    invM = estimatedM$invM,
    hm = estimatedM$hm,
    alpha = alpha,
    m = m,
    selection = selection
  )
  
  return (result)
}


compute_M_covariance <- function(m, c_n, p, S, verbose, list_power_S,
                                 mpfr, precBits){
  q1 = tr(S) / p
  
  if (m == 0){
    
    result = list(invM = 1, hm = q1)
    return (result)
  }
  
  # Now m is at least 1
  
  all_tr = compute_trace_power_matrix(list_power_S = list_power_S,
                                      m = 2 * m, verbose = verbose - 1)
  
  u = compute_HigherOrderCov_hat_u(m = m + 1, c_n = c_n, p = p,
                                   verbose = verbose - 1, all_tr = all_tr)
  
  f = compute_HigherOrderCov_hat_f(u = u, m = m, p = p, verbose = verbose - 1,
                                   all_tr = all_tr)
  
  hm = c(q1, f)
  
  invM = compute_M_inverse(
    m = m,
    all_tr0 = 1, # For covariance matrices, the initialization is at 1.
    all_tr = all_tr / p, verbose = verbose,
    mpfr = mpfr, precBits = precBits)
  
  return (list(invM = invM, hm = hm))
}


# This returns a vector of size m, where the j-th element corresponds to hat f_j.
# This computes f_1, ...., f_m. Not f_0.
compute_HigherOrderCov_hat_f <- function(u, m, p, verbose, all_tr){
  q = rep(NA, m + 1)
  f = rep(NA, m)
  
  q[1] = all_tr[1] / p
  
  # all_Bell_polynomials = matrix(ncol = m + 1, nrow = m + 1)
  # 
  # for (j in 1:(m+1)){
  #   for (k in 1:j){
  #     
  #     all_Bell_polynomials[j, k] = 
  #       kStatistics::e_eBellPol(j, k, c(u[1:(j - k + 1)], rep(0, k - 1)) )
  #     
  #     if (verbose > 0){
  #       cat("This is term j =", j, ", k =", k,
  #           ", Bell polynomial =", all_Bell_polynomials[j, k], "\n")
  #     }
  #   }
  # }
  all_Bell_polynomials = bellPolynomials(u, verbose = verbose - 1)
  # Removing the lines corresponding to n = 0 and k = 0
  all_Bell_polynomials = all_Bell_polynomials[-1, -1]
  
  
  for (j in 2:(m+1)){
    q[j] = all_tr[j] / p
    
    for (k in 1:(j - 1)){
      
      Bell_polynomial = all_Bell_polynomials[j, k]
      corr_term = (-1)^(k+j) * (factorial(k) / factorial(j) ) * q[k] * Bell_polynomial
      
      q[j] = q[j] - corr_term
      
      if (verbose > 0){
        cat("This is term j =", j, ", k =", k,
            ", corr_term =", corr_term, "\n")
      }
    }
  }
  
  for (j in 1:m){
    f[j] = 0
    
    for (k in 1:j){
      
      Bell_polynomial = all_Bell_polynomials[j, k]
      add_term = (-1)^(k+j) * (factorial(k) / factorial(j) ) * q[k+1] * Bell_polynomial
      
      f[j] = f[j] + add_term
      
      if (verbose > 0){
        cat("This is term j =", j, ", k =", k,
            ", add_term =", add_term, "\n")
      }
    }
  }
  
  return (f)
}

# This returns a vector of size m, where the j-th element corresponds to hat u_j.
compute_HigherOrderCov_hat_u <- function(m, c_n, p, verbose, all_tr){
  u = rep(NA, m)
  u[1] = 1
  
  for (j in 2:m){
    u[j] <- (-1)^(j - 1) * factorial(j) * (c_n / p) * all_tr[j - 1]
  }
  return (u)
}


#' Compute all traces until m
#' 
#' @returns a vector of size `m` containing the trace of S^j for j = 1, ..., m.
#' 
#' @noRd
compute_trace_power_matrix <- function(list_power_S, m, verbose){
  all_tr = rep(NA, m)
  
  for (j in 1:m){
    all_tr[j] <- tr(list_power_S[[j]])
  }
  return (all_tr)
}
