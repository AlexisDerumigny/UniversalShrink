

#' Estimate the derivatives of the function v at t = o
#' 
#' @param m parameter describing the derivatives to take. We want to estimate
#' all the derivatives from i = 1 to i = m
#' 
#' @param c_n ratio p/n, eventually adjusted for centering
#' 
#' @param p number of variables
#' 
#' @param D_MP diagonal matrix containing on the diagonal the eigenvalues of
#' the Moore-Penrose inverse of the sample covariance matrix.
#' 
#' @returns a vector of size \code{m} containing
#' \eqn{\widehat{v'}(0), \dots, \widehat{v^{(m)}}(0)}.
#' 
#' @noRd
estimator_vhat_derivative_t0 <- function(m, c_n, p, D_MP){
  v <- rep(NA, m)
  
  for (i in 1:m)
  {
    v[i] <- (-1)^i * factorial(i) * c_n * (1/p) * sum(diag(D_MP)^(i+1))
  }
  
  return (v)
}

estimator_w_hat_derivative_t0 <- function(m, c_n, p, D_MP){
  w <- rep(NA, m)
  
  for (i in 1:m)
  {
    w[i] <- (-1)^(i-1) * factorial(i) * c_n * (1/p) * sum(diag(D_MP)^(i))
  }
  return (w)
} 

#' This function estimates \eqn{\widehat{v(0)}}
#'
#' @noRd
estimator_vhat_t0 <- function(c_n, p, D_MP){
  v <- c_n * (1/p) * tr(D_MP)
  
  return (v)
}

estimator_w_hat_tilde_derivative_t0 <- function(m, c_n, w_hat, verbose = 0){
  wtilde <- rep(NA, m)
  wtilde[1] <- 1 / (1 - c_n)
  
  Bell_polynomials = bellPolynomials(w_hat, verbose = verbose - 1)
  # Removing the lines corresponding to n = 0 and k = 0
  Bell_polynomials = Bell_polynomials[-1, -1]
  
  for (j in 2:m)
  {
    wtilde[j] <- 0
    for (k in 1:(j-1)) {
      # Bell_polynomial = 
      #   kStatistics::e_eBellPol(j - 1, k, c(w_hat[1:(j - k)], rep(0, k - 1)))
      Bell_polynomial = Bell_polynomials[j - 1, k]
      
      additional_term = 
        ((-1)^k * factorial(k) / (1 - c_n)^(k + 1)) * Bell_polynomial
      
      wtilde[j] <- wtilde[j] + additional_term
    }
    wtilde[j] <- j * wtilde[j]
  }
  return (wtilde)
} 


estimator_d_hat_tilde_p_small <- function(m, c_n, w_hat, Bell_polynomials){
  d = rep(NA, m)
  for (j in 1:m){
    second_term = 0
    if (j > 1){
      for (k in 1:(j - 1)) {
        # Bell_polynomial = kStatistics::e_eBellPol(
        #   j, k, c(w_hat_tilde[1:(j - k + 1)], rep(0, k - 1)))
        Bell_polynomial = Bell_polynomials[j, k]
        
        new_term = (-1)^k * factorial(k) * d[k] * Bell_polynomial
        second_term = second_term + new_term
      }
      second_term = second_term * c_n
    }
    num = w_hat[j] + second_term
    den = c_n * (-1)^(j + 1) * factorial(j) * (1 - c_n)^(- j)
    d[j] <- num / den
  }
  return (d)
}


# Compute the matrix M for the higher-order shrinkage in the p > n regime.
compute_M_MoorePenrose_plarge <- function(
    m, n, p, c_n, ihv0, q1, q2, h2, h3, hv0, centeredCov, D_MP, method_invM,
    verbose, mpfr, precBits)
{
  if (verbose > 0){
    cat("Starting compute_M_MoorePenrose_plarge...\n")
  }
  
  v <- estimator_vhat_derivative_t0(m = 2 * m, c_n, p = p, D_MP = D_MP)
  
  # Bell_polynomials = matrix(nrow = 2 * m, ncol = 2 * m)
  # for (j in 1:(2*m))
  # {
  #   for (k in 1:j)
  #   {
  #     Bell_polynomials[j, k] = 
  #       kStatistics::e_eBellPol(j, k, c(v[1:(j - k + 1)], rep(0, k - 1)))
  #   }
  # }
  Bell_polynomials = bellPolynomials(v, verbose = verbose - 1)
  # Removing the lines corresponding to n = 0 and k = 0
  Bell_polynomials = Bell_polynomials[-1, -1]
  
  h <- rep(NA, 2*m+1)
  h[2] <- h2
  h[3] <- h3
  
  if (m > 1)
  { 
    for (i in 3:(2*m))
    {
      sh<- 0
      for (k in 2:(i-1))
      {
        sh <- sh + (-1)^k * factorial(k) * h[k+1] * Bell_polynomials[i, k]
      }
      h[i+1] <- (v[i] + v[1] * sh) / ((v[1])^(i+1) * (-1)^(i+1) * factorial(i))
    }
  }
  
  d <- matrix(NA, nrow = 2 * m, ncol = 2)
  for (k in 1:(2*m))
  {
    for (l in 1:2)
    {
      if (l == 1){
        d[k,l] <- 1 / c_n * (1 / (hv0^(k+1)) - h[k+1])
      } else if (l == 2 && k == 1) {
        # if (centeredCov){
        #   d[k,l] <- ihv0 * 
        #      (ihv0 * (q1 - ihv0 * ( (1 - 1/n) / c_n ) ) - d[1,1] )
        # } else {
        #   d[k,l] <- ihv0 * (ihv0 * (q1 - ihv0 * ( 1 / c_n ) ) - d[1,1] )
        # }
        
        d[k,l] <- ihv0 * (ihv0 * (q1 - ihv0 * ( 1 / c_n ) ) - d[1,1] )
      } else if (l == 2 && k > 1) {
        d[k,l] <- ihv0 * (d[k-1,2] - d[k,1])
      }
    }
  }
  
  s2 <- rep(NA , 2 * m + 1)
  s2[1] <- q2
  
  for (j in 1:(2*m))
  {
    s2[j+1] <- 0
    for (k in 1:j)
    {
      s2[j+1] <- s2[j+1] + (-1)^(j + k + 1) * factorial(k) / factorial(j) * 
        d[k,2] * Bell_polynomials[j, k]
    }
  }
  
  if (method_invM == "solve"){
    if (verbose > 0){
      cat("Numerical inversion of the matrix M...\n")
    }
    # M <- s2[1:(m+1)]
    # for (j in 2:(m+1))
    # {
    #   M <- cbind(M, s2[j:(m+j)])
    # }
    
    ## Fast generation of Hankel matrices
    id <- 1:(m+1) + rep(0:m, each = m + 1)
    
    M <- matrix(s2[id], nrow = m + 1)
    
    invM = solve(M)
    
    if (verbose > 1){
      cat("M = \n")
      print(M)
      cat("M^{-1} = \n")
      print(invM)
    }
    
  }  else if (method_invM == "ginv"){
    if (!requireNamespace("MASS", quietly = TRUE)){
      stop(UniversalShrink_error_condition_base(
        message = paste0(
          "Package `MASS` must be installed to use `method_invM = \"ginv\"`."
        ),
        subclass = "MissingPackageError"
      ))
    }
    
    if (verbose > 0){
      cat("Computing the Moore-Penrose generalized inverse",
          "of the matrix M...\n")
    }
    
    id <- 1:(m + 1) + rep(0:m, each = m + 1)
    M <- matrix(s2[id], nrow = m + 1)
    
    invM = MASS::ginv(M)
    
    if (verbose > 1){
      cat("M = \n")
      print(M)
      cat("M generalized inverse = \n")
      print(invM)
    }
    
  } else if (method_invM == "recursive"){
    if (verbose > 0){
      cat("Using the recursive formula to compute the inverse of",
          "the matrix M...\n")
    }
    # M is not computed but we still need to declare this variable because it
    # is used in the returned list.
    M = NULL
    
    # We avoid computing M and inverting it numerically. Here we compute the
    # inverse of the matrix M by using the recursive formula.
    invM = compute_M_inverse(m = m, all_tr0 = 1 / s2[1],
                             all_tr = s2[-1], verbose = verbose - 2,
                             mpfr = mpfr, precBits = precBits)
    if (verbose > 1){
      cat("M^{-1} = \n")
      print(invM)
    }
  } else {
    stop(error_invalid_method_invM(method_invM) )
  }
  
  
  # Computation of hm
  
  hm <- rep(NA, m + 1)
  
  hm[1] <- q1
  
  for (j in 1:m)
  {
    hm[j+1]<-0
    for (k in 1:j)
    {
      hm[j+1] <- hm[j+1] +
        (-1)^(j + k + 1) * factorial(k) / factorial(j) * d[k,1] * 
        Bell_polynomials[j, k]
    }
  }
  hm <- Re(hm)
  if (verbose > 0){
    cat("hm = \n")
    print(hm)
  }
  
  alpha = invM %*% hm
  
  return(list(M = M, invM = invM, hm = hm, v = v, alpha = alpha, s2 = s2))
}



# Compute the matrix M for the higher-order shrinkage in the p < n regime.
compute_M_MoorePenrose_psmall <- function(
    m, n, p, c_n, q1, q2, centeredCov, D_MP, method_invM, verbose,
    mpfr, precBits)
{
  if (verbose > 0){
    cat("Starting compute_M_MoorePenrose_psmall...\n")
  }
  w_hat <- estimator_w_hat_derivative_t0(
    m = 2 * m, c_n = c_n, p = p, D_MP = D_MP)
  
  w_hat_tilde <- estimator_w_hat_tilde_derivative_t0(
    m = 2 * m, c_n = c_n, w_hat = w_hat, verbose = verbose - 1)
  
  
  # Bell_polynomials = matrix(nrow = 2 * m, ncol = 2 * m)
  # for (j in 1:(2*m))
  # {
  #   for (k in 1:j)
  #   {
  #     Bell_polynomials[j, k] = kStatistics::e_eBellPol(
  #     j, k, c(w_hat_tilde[1:(j - k + 1)], rep(0, k - 1) ) )
  #   }
  # }
  Bell_polynomials = bellPolynomials(w_hat_tilde, verbose = verbose - 1)
  # Removing the lines corresponding to n = 0 and k = 0
  Bell_polynomials = Bell_polynomials[-1, -1]
  
  
  d_hat_tilde_positive <- estimator_d_hat_tilde_p_small(
    m = 2 * m, c_n = c_n, w_hat = w_hat,
    Bell_polynomials = Bell_polynomials)
  
  d_hat_tilde_0 = 1
  d_hat_tilde_minus1 = q1
  
  # Function that represents an array from -1 to 2 * m
  d_hat_tilde = function(k){
    if (k == -1){
      return (d_hat_tilde_minus1)
    } else if (k == 0){
      return (d_hat_tilde_0)
    } else {
      return (d_hat_tilde_positive[k])
    }
  }
  
  s2 <- rep(NA , 2 * m + 1)
  
  s2[1] <- q2
  s2[2] <- q1 / (1 - c_n)
  
  for (j in 2:(2*m))
  {
    s2[j+1] <- 0
    for (k in 1:j)
    {
      s2[j+1] <- s2[j+1] +
        (-1)^(j + k) * factorial(k) / factorial(j) * d_hat_tilde(k - 2) * 
        Bell_polynomials[j, k]
    }
  }
  
  if (method_invM == "solve"){
    if (verbose > 0){
      cat("Numerical inversion of the matrix M...\n")
    }
    # M <- s2[1:(m+1)]
    # for (j in 2:(m+1))
    # {
    #   M <- cbind(M, s2[j:(m+j)])
    # }
    
    ## Fast generation of Hankel matrices
    id <- 1:(m+1) + rep(0:m, each = m + 1)
    
    M <- matrix(s2[id], nrow = m + 1)
    
    invM = solve(M)
    
    if (verbose > 1){
      cat("M = \n")
      print(M)
      cat("M^{-1} = \n")
      print(invM)
    }
  } else if (method_invM == "ginv"){
    if (!requireNamespace("MASS", quietly = TRUE)){
      stop(UniversalShrink_error_condition_base(
        message = paste0(
          "Package `MASS` must be installed to use `method_invM = \"ginv\"`."
        ),
        subclass = "MissingPackageError"
      ) )
    }
    
    if (verbose > 0){
      cat("Computing the Moore-Penrose generalized inverse",
          "of the matrix M...\n")
    }
    
    id <- 1:(m + 1) + rep(0:m, each = m + 1)
    M <- matrix(s2[id], nrow = m + 1)
    
    invM = MASS::ginv(M)
    
    if (verbose > 1){
      cat("M = \n")
      print(M)
      cat("M generalized inverse = \n")
      print(invM)
    }
    
  } else if (method_invM == "recursive"){
    if (verbose > 0){
      cat("Using the recursive formula to compute the inverse of",
          "the matrix M...\n")
    }
    # M is not computed but we still need to declare this variable because it
    # is used in the returned list.
    M = NULL
    
    # We avoid computing M and inverting it numerically. Here we compute the
    # inverse of the matrix M by using the recursive formula.
    invM = compute_M_inverse(m = m, all_tr0 = 1 / s2[1],
                             all_tr = s2[-1], verbose = verbose - 2,
                             mpfr = mpfr, precBits = precBits)
    if (verbose > 1){
      cat("M^{-1} = \n")
      print(invM)
    }
  } else {
    stop(error_invalid_method_invM(method_invM) )
  }
  
  
  # Computation of hm. This is s_{j,1}.
  
  hm <- rep(NA, m + 1)
  
  hm[1] <- q1
  hm[2] <- 1 / (1 - c_n)
  if (verbose > 0){
    cat("hm[1] = ", hm[1], "\n")
    cat("hm[2] = ", hm[2], "\n")
  }
  
  if (m >= 2){ # Indeed if m = 1 there is nothing to be done.
    for (j in 2:m)
    {
      hm[j+1]<-0
      for (k in 1:j)
      {
        hm[j+1] <- hm[j+1] +
          (-1)^(j + k) * factorial(k) / factorial(j) * d_hat_tilde(k - 1) *
          Bell_polynomials[j, k]
      }
      if (verbose > 0){
        cat("hm[", j + 1, "] = ", hm[j + 1], "\n")
      }
    }
  }
  
  hm <- Re(hm)
  if (verbose > 0){
    cat("hm = \n")
    print(hm)
  }
  
  alpha = invM %*% hm
  
  return(list(M = M, invM = invM, hm = hm, alpha = alpha, s2 = s2))
}



# Quantities that do not depend on m, for the Moore-Penrose higher-order
# shrinkage estimator.
prepare_MoorePenrose <- function(X, centeredCov, verbose = 0)
{
  n = nrow(X)
  p = ncol(X)
  
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov,
                       verbose = verbose)
  
  # Sample covariance matrix
  S <- cov_with_centering(X = X, centeredCov = centeredCov)
  
  # Moore-Penrose inverse of the sample covariance matrix
  iS_MP <- Moore_Penrose(X = X, centeredCov = centeredCov)
  iS_MP_ <- as.matrix(iS_MP)
  
  D_MP <- diag(eigen(iS_MP_, symmetric = TRUE, only.values = TRUE)$values)
  q1 <- tr(S) / p
  q2 <- tr(S %*% S) / p - c_n * q1^2
  
  return (list(n = n, p = p, c_n = c_n, centeredCov = centeredCov, S = S,
               iS_MP = iS_MP, iS_MP_ = iS_MP_, D_MP = D_MP, q1 = q1, q2 = q2))
}


# Path of the Moore-Penrose higher-order shrinkage estimators of orders
# 0, ..., m_max, see `compute_hos_path()`.
# The matrices M(m) and the vectors hm(m) are nested in m, so everything is
# computed once for m_max. The recursive computation of the inverse of M is
# always used here, whatever the `method_invM` used for the final estimator.
compute_MP_hos_path <- function(prep, m_max, verbose = 0,
                                mpfr = FALSE, precBits = 2^16)
{
  q1 = prep$q1
  q2 = prep$q2
  
  if (m_max == 0){
    return (compute_hos_path(
      hm = q1, all_tr = numeric(0), M00 = q2, L0 = 1 - q1^2 / q2,
      loss_direction = "decreasing"))
  }
  
  estimatedM = compute_M_MoorePenrose(
    m = m_max, prep = prep, method_invM = "recursive",
    verbose = verbose - 1, mpfr = mpfr, precBits = precBits)
  s2 = estimatedM$s2
  
  return (compute_hos_path(
    hm = estimatedM$hm, all_tr = s2[-1], M00 = s2[1], L0 = 1 - q1^2 / s2[1],
    loss_direction = "decreasing", verbose = verbose,
    mpfr = mpfr, precBits = precBits))
}


# Computation of M, hm and alpha (and of the Hankel entries s2) for the
# Moore-Penrose higher-order shrinkage estimator of order m.
# This dispatches between the cases p < n_adjusted and p > n_adjusted.
compute_M_MoorePenrose <- function(m, prep, method_invM, verbose,
                                   mpfr, precBits)
{
  n = prep$n
  p = prep$p
  c_n = prep$c_n
  q1 = prep$q1
  q2 = prep$q2
  
  if (p < prep$iS_MP$n_adjusted){
    estimatedM = compute_M_MoorePenrose_psmall(
      m = m, n = n, p = p, c_n = c_n, q1 = q1, q2 = q2,
      centeredCov = prep$centeredCov, D_MP = prep$D_MP,
      method_invM = method_invM, verbose = verbose, mpfr = mpfr,
      precBits = precBits)
    
  } else if (p > prep$iS_MP$n_adjusted){
    iS_MP_ = prep$iS_MP_
    
    # trS1 <- tr(iS_MP_) / p
    trS2 <- tr(iS_MP_ %*% iS_MP_) / p
    trS3 <- tr(iS_MP_ %*% iS_MP_ %*% iS_MP_) / p
    
    hv0 <- estimator_vhat_t0(c_n = c_n, p = p, D_MP = prep$D_MP)
    ihv0 <- 1 / hv0
    
    h2 <- 1 / (trS2 * c_n)
    h3 <- trS3 / (trS2^3 * c_n^2)
    
    estimatedM = compute_M_MoorePenrose_plarge(
      m = m, n = n, p = p, c_n = c_n, ihv0 = ihv0,
      q1 = q1, q2 = q2, h2 = h2, h3 = h3, hv0 = hv0,
      centeredCov = prep$centeredCov, D_MP = prep$D_MP,
      method_invM = method_invM, verbose = verbose, mpfr = mpfr,
      precBits = precBits)
  } else {
    stop(error_undefined_moore_penrose(
      p = p, n = n, centeredCov = prep$centeredCov,
      estimatorName = "Moore_Penrose_higher_order_shrinkage") )
  }
  
  return (estimatedM)
}


#' Moore-Penrose higher order shrinkage of the precision matrix
#' 
#' This function computes an estimator of the precision matrix by using the
#' polynomial
#' \deqn{
#' \mathbf{S}_{n;HOS}^+=\hat{\alpha}_0^+\mathbf{I}_p 
#' +\sum_{j=1}^m\hat{\alpha}^+_j(\mathbf{S}^+_n)^j,
#' }
#' where \eqn{\hat{\boldsymbol{\alpha}}^{+}(m)
#' = (\hat{\alpha}_0^+,\hat{\alpha}_1^+, \ldots,\hat{\alpha}_m^+)^\top}
#' given by
#' \deqn{
#' \hat{\boldsymbol{\alpha}}^{+}(m)
#' = \widehat{\mathbf{M}}^+(m)^{-1} \hat{\mathbf{m}}^+(m)
#' }  with
#' \deqn{
#' \hat{\mathbf{m}}^+(m)=
#'  \begin{pmatrix}
#' \hat{q}_1\\
#' \hat{s}_{1,1}\\
#' \vdots\\
#' \hat{s}_{m,1}
#' \end{pmatrix}
#' \quad \text{and}\quad
#' \widehat{\mathbf{M}}^+(m)=\begin{pmatrix}
#' \hat{q}_2 & \hat{s}_{1,2}  & \ldots & \hat{s}_{m,2} \\
#' \hat{s}_{1,2}& \hat{s}_{2,2}  & \ldots & \hat{s}_{m+1,2} \\
#' \vdots&\vdots&\ddots&\vdots\\
#' \hat{s}_{m,2}& \hat{s}_{m+1,2} & \ldots & \hat{s}_{2m,2}
#' \end{pmatrix},
#' } where
#' \eqn{\mathbf{S}^+_n} is the Moore-Penrose inverse of the sample
#' covariance matrix and \eqn{\mathbf{I}_p} is the identity matrix of
#' size \eqn{p}.
#' The details on the computation of the terms \eqn{\hat q_1}, \eqn{\hat q_2}
#' and \eqn{s_{i,j}} are given in Theorem 2.5 of Bodnar and Parolya (2025). This
#'  procedure ensures that the loss 
#'  \eqn{||\widehat{\boldsymbol{\Pi}}_{MPR}\boldsymbol{\Sigma}-\mathbf{I}_p||^2_F}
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
#' @template param-method_invM
#' 
#' @template returns-EstimatedPrecisionMatrix
#' 
#' @details
#' When `m = "auto"`, the estimated loss \eqn{\hat{L}_2(m)} of the
#' estimator of order `m` is nonincreasing in `m` (up to estimation error),
#' and satisfies a recursion that allows to compute it for all orders up to
#' `m_max` at once. The estimator of the selected order is then computed
#' as when `m` is given.
#' The returned object additionally contains the selected `m` and 
#' a data frame `selection` with the columns `m`, `loss_hat` (the estimated
#' loss) and `rel_gain` (its relative decrease from order `m - 1` to `m`).
#' The recursion is always computed with `method_invM = "recursive"`.
#' 
#' @references
#' Nestor Parolya & Taras Bodnar (2025).
#' Higher-order nonlinear shrinkage estimator of large-dimensional precision
#' matrix.
#' Theory of Probability and Mathematical Statistics, 113, 23-38.
#' \doi{10.1090/tpms/1239}
#' 
#' @examples
#' 
#' n = 10
#' p = 2 * n
#' mu = rep(0, p)
#' 
#' # Generate Sigma
#' X0 <- MASS::mvrnorm(n = 10*p, mu = mu, Sigma = diag(p))
#' H <- eigen(t(X0) %*% X0)$vectors
#' Sigma = H %*% diag(seq(1, 0.02, length.out = p)) %*% t(H)
#' 
#' # Generate example dataset
#' X <- MASS::mvrnorm(n = n, mu = mu, Sigma=Sigma)
#' 
#' prec_MoorePenrose_Cent = Moore_Penrose_shrinkage(X, centeredCov = TRUE)
#' prec_MoorePenrose_NoCent = Moore_Penrose_shrinkage(X, centeredCov = FALSE)
#'
#' print(LossFrobenius2(prec_MoorePenrose_Cent, Sigma))
#' print(LossFrobenius2(prec_MoorePenrose_NoCent, Sigma))
#' 
#' # Data-driven choice of the order m
#' prec_auto = Moore_Penrose_higher_order_shrinkage(X, m = "auto", m_max = 3,
#'                                                  warn_large_m = FALSE)
#' prec_auto$m
#' prec_auto$selection
#' 
#' for (m in 0:3){
#'   cat("m = ", m, "\n")
#'   precision_higher_order_shrinkage_Cent = 
#'       Moore_Penrose_higher_order_shrinkage(X, m = m, centeredCov = TRUE)
#'       
#'   precision_higher_order_shrinkage_NoCent = 
#'       Moore_Penrose_higher_order_shrinkage(X, m = m, centeredCov = FALSE)
#'       
#'   print(LossFrobenius2(precision_higher_order_shrinkage_Cent, Sigma))
#'   
#'   print(LossFrobenius2(precision_higher_order_shrinkage_NoCent, Sigma))
#' }
#' 
#' 
#' # Example for the case p < n
#' n = 10
#' p = n / 2
#' mu = rep(0, p)
#' 
#' # Generate Sigma
#' X0 <- MASS::mvrnorm(n = 10*p, mu = mu, Sigma = diag(p))
#' H <- eigen(t(X0) %*% X0)$vectors
#' Sigma = H %*% diag(seq(1, 0.02, length.out = p)) %*% t(H)
#' 
#' # Generate example dataset
#' X <- MASS::mvrnorm(n = n, mu = mu, Sigma=Sigma)
#' 
#' prec_MoorePenrose_Cent = Moore_Penrose_shrinkage(X, centeredCov = TRUE)
#' prec_MoorePenrose_NoCent = Moore_Penrose_shrinkage(X, centeredCov = FALSE)
#'
#' print(LossFrobenius2(prec_MoorePenrose_Cent, Sigma))
#' print(LossFrobenius2(prec_MoorePenrose_NoCent, Sigma))
#' 
#' for (m in 0:3){
#'   cat("m = ", m, "\n")
#'   prec_higher_order_shrinkage_Cent = 
#'       Moore_Penrose_higher_order_shrinkage(X, m = m, centeredCov = TRUE,
#'         warn_large_m = FALSE)
#'       
#'   prec_higher_order_shrinkage_NoCent = 
#'       Moore_Penrose_higher_order_shrinkage(X, m = m, centeredCov = FALSE,
#'         warn_large_m = FALSE)
#'       
#'   print(LossFrobenius2(prec_higher_order_shrinkage_Cent, Sigma))
#'   
#'   print(LossFrobenius2(prec_higher_order_shrinkage_NoCent, Sigma))
#'       
#'   print(LossInverseFrobenius2(prec_higher_order_shrinkage_Cent, Sigma))
#'   
#'   print(LossInverseFrobenius2(prec_higher_order_shrinkage_NoCent, Sigma))
#' }
#' 
#' @export
#' 
Moore_Penrose_higher_order_shrinkage <- function(
    X, m = "auto", centeredCov = TRUE, method_invM = "recursive", verbose = 0,
    mpfr = FALSE, precBits = 2^16, warn_large_m = TRUE,
    m_max = 5, epsilon = 0.01, criterion = "relative_loss_decrease")
{
  call_ = match.call()
  check_Rmpfr(mpfr)
  
  # Get sizes of X
  n = nrow(X)
  p = ncol(X)
  
  selection = NULL
  prep = NULL
  
  if (identical(m, "auto")){
    check_large_m(warn = warn_large_m, p = p, m = m_max, call = call_)
    
    prep = prepare_MoorePenrose(X = X, centeredCov = centeredCov,
                                verbose = verbose)
    path = compute_MP_hos_path(prep = prep, m_max = m_max, verbose = verbose,
                               mpfr = mpfr, precBits = precBits)
    m = select_m_from_path(path, criterion = criterion, m_max = m_max,
                           epsilon = epsilon, call = call_)
    selection = data.frame(
      m = path$m, loss_hat = path$loss_hat, rel_gain = path$rel_gain)
    
    if (verbose > 0){
      cat("*  Selected m = ", m, "\n")
    }
  } else {
    check_large_m(warn = warn_large_m, p = p, m = m, call = call_)
  }
  
  if (m == 0) { 
    return (precision_higher_order_m0(
      X = X,
      centeredCov = centeredCov,
      method = "Moore-Penrose higher-order shrinkage",
      call = call_,
      verbose = verbose,
      selection = selection
    ) ) 
  }
  
  if (is.null(prep)){
    prep = prepare_MoorePenrose(X = X, centeredCov = centeredCov,
                                verbose = verbose)
  }
  Ip = diag(nrow = p)
  iS_MP_ = prep$iS_MP_
  
  estimatedM = compute_M_MoorePenrose(
    m = m, prep = prep, method_invM = method_invM,
    verbose = verbose, mpfr = mpfr, precBits = precBits)
  
  
  alpha = estimatedM$alpha
  
  result = alpha[1] * Ip
  power_isMP = Ip
  
  for (k in 1:m){
    power_isMP = power_isMP %*% iS_MP_
    result = result + alpha[k + 1] * power_isMP
  }
  
  result = new_estimated_precision_matrix(
    estimate = result,
    n = n,
    p = p,
    centeredCov = centeredCov,
    M = estimatedM$M,
    invM = estimatedM$invM,
    hm = estimatedM$hm,
    alpha = alpha,
    v = estimatedM$v,
    method_invM = method_invM,
    method = "Moore-Penrose higher-order shrinkage",
    call = call_,
    m = m,
    selection = selection
  )
  
  return (result)
}

