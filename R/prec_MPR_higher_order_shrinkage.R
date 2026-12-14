
# Compute the matrix M for the higher-order shrinkage of the
# Moore-Penrose-Ridge estimator
# 
# @return a list with
# - a square matrix M of size (m + 1)
# - a vector hm of size (m + 1)
# - the estimator of v
compute_M_t_MPR <- function(m, c_n, S_t_inverse, q1, q2, t, method_invM,
                            verbose, mpfr, precBits)
{
  s_and_v = compute_sv_ridge(m = 2 * m, # we need additional powers compared
                                        # to the ridge
                             c_n = c_n,
                             S_t_inverse = S_t_inverse, q1 = q1, q2 = q2, t = t,
                             verbose = verbose - 1)
  s_ridge = s_and_v$s
  v = s_and_v$v
  
  # Computation of the adapted version of s  ===================================
  s = matrix(nrow = 2 * m, ncol = 2)
  for (j in 1:(2*m)){
    s[j, ] = 0
    for (k in 0:j){
      additional_term = 
        (-t)^(j - k) * choose(n = j, k = k) * s_ridge[2 * j - k, ]
      s[j, ] = s[j, ] + additional_term
    }
  }
  
  # Computation of M  ==========================================================
  s2 = c(q2, s[, 2])
  
  M <- s2[1:(m+1)]
  for (j in 2:(m+1))
  {
    M <- cbind(M, s2[j:(m+j)])
  }
  
  # Computation of hm  =========================================================
  hm = c(q1, s[1:m, 1])
  
  if (verbose > 0){
    cat("Estimation of hm:\n")
    print(hm)
    cat("\n")
  }
  
  # TODO: compute all estimators for smaller m here using submatrices
  # of this matrix
  
  if (method_invM == "solve"){
    invM = solve(M)
    
  } else if (method_invM == "ginv"){
    if (! requireNamespace("MASS", quietly = TRUE)){
      stop(UniversalShrink_error_condition_base(
        message = "MASS needs to be installed to use `method_invM == 'ginv'.`",
        subclass = "MissingPackageError") )
    }
    invM = MASS::ginv(M)
    
  } else if (method_invM == "recursive"){
    if (verbose > 0){
      cat("Using the recursive formula to compute the inverse of",
          "the matrix M...\n")
    }
    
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
  
  alpha = invM %*% hm
  
  if (verbose > 0){
    cat("Optimal alpha: \n")
    print(alpha)
  }
  
  
  return(list(M = M, invM = invM, hm = hm, v = v, alpha = alpha, s2 = s2))
}



#' Moore-Penrose-Ridge higher order shrinkage
#'
#' This function computes an estimator of the precision matrix using
#' the Moore-Penrose-ridge inverse and the polynomial
#' \deqn{
#' \hat{\mathbf{\Pi}}_{n;MPr}(m,t)
#' =\hat{\alpha}_0^\pm(m,t)\mathbf{I}_p
#' +\sum_{j=1}^m\hat{\alpha}_j^\pm(m,t)
#' (\mathbf{S}_n^\pm(t))^j,
#' }
#' where \eqn{t>0} and
#' \eqn{\hat{\boldsymbol{\alpha}}^\pm(m,t)
#' =(\hat{\alpha}_0^\pm(m,t),\hat{\alpha}_1^\pm(m,t),
#' \ldots,\hat{\alpha}_m^\pm(m,t))^\top}
#' is given by
#' \deqn{
#' \hat{\boldsymbol{\alpha}}^\pm(m,t)
#' =\widehat{\mathbf{M}}^\pm(m,t)^{-1}
#' \hat{\mathbf{m}}^\pm(m,t)
#' }
#' with
#' \deqn{
#' \hat{\mathbf{m}}^\pm(m,t)=
#' \begin{pmatrix}
#' \hat{q}_1\\
#' \hat{s}^\pm_{1,1}(t)\\
#' \vdots\\
#' \hat{s}^\pm_{m,1}(t)
#' \end{pmatrix}
#' \quad \text{and}\quad
#' \widehat{\mathbf{M}}^\pm(m,t)=
#' \begin{pmatrix}
#' \hat{q}_2 & \hat{s}^\pm_{1,2}(t) & \ldots & \hat{s}^\pm_{m,2}(t)\\
#' \hat{s}^\pm_{1,2}(t) & \hat{s}^\pm_{2,2}(t) & \ldots & \hat{s}^\pm_{m+1,2}(t)\\
#' \vdots & \vdots & \ddots & \vdots\\
#' \hat{s}^\pm_{m,2}(t) & \hat{s}^\pm_{m+1,2}(t) & \ldots & \hat{s}^\pm_{2m,2}(t)
#' \end{pmatrix},
#' }
#' where
#' \deqn{
#' \hat{s}^\pm_{j,r}(t)
#' =\sum_{k=0}^j(-t)^k\binom{j}{k}
#' \hat{s}^-_{j+k,r}(t),
#' }
#' for \eqn{j=1,\ldots,2m} and \eqn{r\in\{1,2\}}.
#' Here, \eqn{\mathbf{S}_n^\pm(t)} is the Moore-Penrose-ridge
#' inverse of the sample covariance matrix and
#' \eqn{\mathbf{I}_p} is the identity matrix of size \eqn{p}.
#' The details on the computation of the terms
#' \eqn{\hat{q}_1}, \eqn{\hat{q}_2} and
#' \eqn{\hat{s}^\pm_{j,r}(t)} are given in
#' Theorem 2.3 of Bodnar and Parolya (2026). This procedure ensures that the loss 
#'\eqn{||\widehat{\boldsymbol{\Pi}}_{MPR}\boldsymbol{\Sigma}-\mathbf{I}_p||^2_F}
#' is asymptotically minimized with probability one.
#' 
#' 
#' @references
#' Nestor Parolya & Taras Bodnar (2026).
#' Reviving pseudo-inverses: Asymptotic properties of large dimensional
#' Moore-Penrose and Ridge-type inverses with applications.
#' The Annals of Statistics, 54(2), 1053-1079.
#' \doi{10.1214/25-AOS2602}. ArXiv: \doi{10.48550/arXiv.2403.15792}.
#' 
#' @template param-X
#' 
#' @param t \code{t} is the penalization parameter. 
#' It is ignored when \code{m = 0}.
#' 
#' @inheritParams cov_with_centering
#' 
#' @param m the order of the shrinkage. It must be an integer larger or equal
#' to 0, or `"auto"` to select it from the data, jointly with `t` if it is not
#' provided, see `m_max`, `epsilon` and `criterion` below. 
#' @param warn_large_m If `TRUE`, a warning is raised when `m` (or `m_max` if
#' `m = "auto"`) is too large compared to `p`, as the asymptotic validity of the
#' estimators requires `p` to be (much) larger than `m`.
#' 
#' @template param-m-selection
#' @template param-mpfr
#' @template param-optimizationControls
#' @template param-method_invM
#' 
#' @template returns-EstimatedPrecisionMatrix
#' 
#' @details
#' When `m = "auto"`, the estimated loss \eqn{\hat{L}_2(m, t)} is computed
#' for the orders `0, ..., m_max` at once by a recursion, for each value of `t`
#' of a grid. If `t` is provided, the grid contains only this value;
#' otherwise the grid is `optimizationControls$grid` if it is provided, 
#' and the default grid of the package if not.
#' For each order `m`, the criterion uses the supremum over the grid of the
#' decrease of the estimated loss between order `m - 1` and order `m`, divided
#' by the minimum over the grid of the estimated loss of order `m - 1`.
#' Once `m` is selected, `t` is the point of the grid minimizing the estimated
#' loss of order `m`. If the estimated loss of some order is not positive,
#' then the relative decrease at the next order is negative, and the
#' criterion stops there.
#' 
#' The returned object additionally contains the selected `m` and 
#' a data frame `selection` with the columns `m`, `loss_hat` (the minimum over
#' the grid of the estimated loss), `rel_gain` (the quantity compared to
#' `epsilon`) and `t_hat` (the minimizer of the estimated loss).
#' The recursion is always computed with `method_invM = "recursive"`.
#' 
#' @examples
#' 
#' n = 50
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
#' t = 10
#' 
#' precision_MPR_Cent = MPR_shrinkage(X, centeredCov = TRUE, t = t)
#' precision_MPR_NoCent = MPR_shrinkage(X, centeredCov = FALSE, t = t)
#'
#' LossFrobenius2(precision_MPR_Cent, Sigma = Sigma)
#' LossFrobenius2(precision_MPR_NoCent, Sigma = Sigma)
#' 
#' for (m in 0:3){
#'   cat("m = ", m, "\n")
#'   prec_higher_order_shrinkage_Cent = 
#'       MPR_higher_order_shrinkage(X, m = m, centeredCov = TRUE, t = t)
#'       
#'   prec_higher_order_shrinkage_NoCent = 
#'       MPR_higher_order_shrinkage(X, m = m, centeredCov = FALSE, t = t)
#'       
#'   print(LossFrobenius2(prec_higher_order_shrinkage_Cent, Sigma = Sigma))
#'   
#'   print(LossFrobenius2(prec_higher_order_shrinkage_NoCent, Sigma = Sigma))
#' }
#' 
#' prec_higher_order_Cent2 = MPR_higher_order_shrinkage(X, m = 2, verbose = 1)
#' 
#' # Select the order m and the regularization parameter automatically
#' prec_auto = MPR_higher_order_shrinkage(X, m = "auto", m_max = 3,
#'                                        warn_large_m = FALSE)
#' prec_auto$m
#' prec_auto$selection
#' 
#' prec_higher_order_Cent1 = MPR_higher_order_shrinkage(X, m = 1, t = 100)
#' 
#' prec_identity_semioptimal_Cent = MPR_shrinkage(X, t = 100)
#'       
#' prec_general_semioptimal_Cent = MPR_shrinkage(X, t = 100, Pi0 = diag(p))
#'
#' coef(prec_higher_order_Cent1)
#' # Here in the linear shrinkage case, the coefficient beta plays
#' # actually the role of alpha_0 in the higher-order case.
#' coef(prec_identity_semioptimal_Cent)
#' coef(prec_general_semioptimal_Cent)
#' 
#' LossFrobenius2(prec_higher_order_Cent1, Sigma = Sigma)
#' LossFrobenius2(prec_identity_semioptimal_Cent, Sigma = Sigma)
#' LossFrobenius2(prec_higher_order_Cent2, Sigma = Sigma)
#' 
#' 
#' @export
#' 
MPR_higher_order_shrinkage <- function(
    X, m = 3, centeredCov = TRUE, t = NULL, optimizationControls = NULL,
    method_invM = "recursive", verbose = 0, mpfr = FALSE, precBits = 2^16, 
    warn_large_m = TRUE,
    m_max = 5, epsilon = 0.01, criterion = "relative_loss_decrease")
{
  call_ = match.call()
  
  selection = NULL
  
  if (identical(m, "auto")){
    check_large_m(warn = warn_large_m, p = ncol(X), m = m_max, call = call_)
    check_Rmpfr(mpfr)
    
    prep = prepare_ridge_type_selection(
      X = X, centeredCov = centeredCov, t = t,
      optimizationControls = optimizationControls, verbose = verbose)
    
    selected = select_m_and_t(
      path_fun = function(t_){
        compute_MPR_hos_path(prep = prep, t = t_, m_max = m_max,
                             verbose = verbose, mpfr = mpfr,
                             precBits = precBits)
      },
      grid = prep$grid, criterion = criterion, m_max = m_max,
      epsilon = epsilon, call = call_)
    
    m = selected$m
    t = selected$t
    selection = selected$selection
    
    if (verbose > 0){
      cat("*  Selected m = ", m, "\n")
    }
  } else {
    check_large_m(warn = warn_large_m, p = ncol(X), m = m, call = call_)
  }
  
  if (m == 0) {
    return (precision_higher_order_m0(
      X = X,
      centeredCov = centeredCov,
      method = "MPR_higher_order_shrinkage",
      call = call_,
      verbose = verbose,
      selection = selection
    ) )
  }
  
  if (is.null(t)){
    result = MPR_higher_order_shrinkage_optimal(
      X = X, m = m, centeredCov = centeredCov, verbose = verbose,
      optimizationControls = optimizationControls, method_invM = method_invM,
      call_ = call_,
      mpfr = mpfr, precBits = precBits, warn_large_m = warn_large_m)
    
  } else {
    result = MPR_higher_order_shrinkage_non_optimized(
      X = X, m = m, centeredCov = centeredCov, t = t, verbose = verbose, 
      method_invM = method_invM, call_ = call_,
      mpfr = mpfr, precBits = precBits, warn_large_m = warn_large_m)
  }
  
  result$selection = selection
  
  return (result)
}

# Path of the Moore-Penrose-ridge higher-order shrinkage estimators of orders
# 0, ..., m_max for a given t, see `compute_hos_path()`.
compute_MPR_hos_path <- function(prep, t, m_max, verbose = 0,
                                 mpfr = FALSE, precBits = 2^16)
{
  if (m_max == 0){
    return (compute_hos_path(
      hm = prep$q1, all_tr = numeric(0), M00 = prep$q2,
      L0 = 1 - prep$q1^2 / prep$q2, loss_direction = "decreasing"))
  }
  
  S_t_inverse = solve(prep$S + t * diag(nrow = prep$p))
  
  estimatedM = compute_M_t_MPR(
    m = m_max, c_n = prep$c_n, q1 = prep$q1, q2 = prep$q2,
    S_t_inverse = S_t_inverse, t = t, method_invM = "recursive",
    verbose = verbose - 2, mpfr = mpfr, precBits = precBits)
  
  return (hos_path_precision_from_M(
    estimatedM, verbose = verbose - 2, mpfr = mpfr, precBits = precBits))
}


MPR_higher_order_shrinkage_non_optimized <- function(
    X, m, centeredCov = TRUE, t, method_invM = "recursive", verbose = 0,
    call_ = NULL, mpfr = FALSE, precBits = 2^16, warn_large_m = TRUE)
{
  if (verbose > 0){
    cat("Starting `MPR_higher_order_shrinkage`...\n")
  }
  check_Rmpfr(mpfr)
  
  # Get sizes of X
  n = nrow(X)
  p = ncol(X)
  
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov,
                       verbose = verbose)
  
  # Sample covariance matrix
  S <- cov_with_centering(X = X, centeredCov = centeredCov)
  
  if (verbose > 0){
    cat("*  t = ", t, "\n")
    cat("*  m = ", m, "\n")
  }
  
  # Identity matrix of size p
  Ip = diag(nrow = p)
  
  # Regularized sample covariance matrix (Tikhonov regularization)
  iS_ridge <- solve(S + t * Ip)
  
  MPR_estimator <- iS_ridge - t * iS_ridge %*% iS_ridge
  
  q1 <- tr(S) / p
  q2 <- tr(S %*% S) / p - c_n * q1^2
  if (verbose > 0){
    cat("Starting values: \n")
    cat("*  q1 = ", q1, "\n")
    cat("*  q2 = ", q2, "\n\n")
  }
  
  estimatedM = compute_M_t_MPR(
    m = m, c_n = c_n, q1 = q1, q2 = q2, S_t_inverse = iS_ridge,
    t = t, method_invM = method_invM, verbose = verbose - 1,
    mpfr = mpfr, precBits = precBits)
  
  # TODO: compute all estimators for smaller m here using submatrices
  # of this matrix
  
  # TODO: loss = 1 - t(estimatedM$hm) %*% solve(estimatedM$M) %*% estimatedM$hm
  # as in ridge_higher_order_shrinkage_optimal
  
  alpha = estimatedM$alpha
  
  estimated_precision_matrix = alpha[1] * Ip
  power_MPR = Ip
  
  for (k in 1:m){
    power_MPR = power_MPR %*% MPR_estimator
    estimated_precision_matrix = estimated_precision_matrix + 
      alpha[k + 1] * power_MPR
  }
  
  result = new_estimated_precision_matrix(
    estimate = estimated_precision_matrix,
    n = n,
    p = p,
    centeredCov = centeredCov,
    method = "MPR_higher_order_shrinkage",
    method_invM = method_invM,
    M = estimatedM$M,
    invM = estimatedM$invM,
    hm = estimatedM$hm,
    alpha = alpha,
    v = estimatedM$v,
    t = t,
    m = m,
    call = call_
  )
  
  return (result)
}



MPR_higher_order_shrinkage_optimal <- function(
    X, m, centeredCov = TRUE, t, verbose = 0, optimizationControls = NULL,
    method_invM = "recursive", call_ = NULL, mpfr = FALSE, precBits = 2^16,
    warn_large_m = TRUE)
{
  if (verbose > 0){
    cat("Starting `MPR_higher_order_shrinkage_optimal` (with unknown t)...\n")
  }
  check_Rmpfr(mpfr)
  
  # Get sizes of X
  n = nrow(X)
  p = ncol(X)
  
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov,
                       verbose = verbose)
  
  if (verbose > 0){
    cat("*  m = ", m, "\n")
  }
  
  # Sample covariance matrix
  S <- cov_with_centering(X = X, centeredCov = centeredCov)
  
  # Identity matrix of size p
  Ip = diag(nrow = p)
  
  
  q1 <- tr(S) / p
  q2 <- tr(S %*% S) / p - c_n * q1^2
  
  
  estimatedLoss <- function(t){
    loss = loss_L2_MPR_higher_order_optimal(
      X = X, m = m, t = t, c_n = c_n, q1 = q1, q2 = q2, S = S, Ip = Ip,
      method_invM = method_invM, verbose = verbose - 1,
      mpfr = mpfr, precBits = precBits)
    
    return (loss)
  }
  
  if (is.null(optimizationControls)) {
    optimizationControls = list(method = "smoothed")
  }
  if (optimizationControls$method == "smoothed") {
    if (is.null(optimizationControls$grid)) {
      optimizationControls$grid <- grid_optimization_default(
        S = S, c_n = c_n, p = p, n = n, centeredCov = centeredCov,
        max_length = optimizationControls$max_length, verbose = verbose)
    }
    
    if (is.null(optimizationControls$k)) {
      optimizationControls$k <- 2 * m + 1
    }
  }
  
  result_optimization = optimization(
    FUN = estimatedLoss, optimizationControls = optimizationControls,
    maximum = FALSE, verbose = verbose)
  
  t_optimal = result_optimization$t_optimal
  
  if (verbose > 0){
    cat("*  t_optimal = ", t_optimal, "\n")
  }
  
  # ============================================================================
  # We now compute the estimator using this t_optimal that was found.
  
  
  # Regularized sample covariance matrix (Tikhonov regularization)
  iS_ridge <- solve(S + t_optimal * Ip)
  
  MPR_estimator <- iS_ridge - t_optimal * iS_ridge %*% iS_ridge
  
  estimatedM = compute_M_t_MPR(
    m = m, c_n = c_n, q1 = q1, q2 = q2, S_t_inverse = iS_ridge,
    t = t_optimal, method_invM = method_invM, verbose = verbose - 2,
    mpfr = mpfr, precBits = precBits)
  
  # TODO: compute all estimators for smaller m here using submatrices
  # of this matrix
  
  alpha = estimatedM$alpha
  
  estimated_precision_matrix = alpha[1] * Ip
  power_MPR = Ip
  
  for (k in 1:m){
    power_MPR = power_MPR %*% MPR_estimator
    estimated_precision_matrix = estimated_precision_matrix + 
      alpha[k + 1] * power_MPR
  }
  
  result = new_estimated_precision_matrix(
    estimate = estimated_precision_matrix,
    n = n,
    p = p,
    centeredCov = centeredCov,
    method = "MPR_higher_order_shrinkage",
    method_invM = method_invM,
    M = estimatedM$M,
    invM = estimatedM$invM,
    hm = estimatedM$hm,
    alpha = alpha,
    v = estimatedM$v,
    m = m,
    t_optimal = t_optimal,
    result_optimization = result_optimization,
    call = call_
  )
  
  return (result)
}


loss_L2_MPR_higher_order_optimal <- function (
    X, m, t, c_n, q1, q2, S, Ip, method_invM = "recursive", verbose, 
    mpfr, precBits)
{
  if (verbose > 0){
    cat("t = ", t)
    if (verbose > 1){
      cat("\n")
    } else {
      cat(", ")
    }
  }
  
  S_t_inverse = solve(S + t * Ip)
    
  loss = tryCatch({
    estimatedM = compute_M_t_MPR(
      m = m, c_n = c_n, q1 = q1, q2 = q2, S_t_inverse = S_t_inverse,
      t = t, method_invM = method_invM, verbose = verbose - 2,
      mpfr = mpfr, precBits = precBits)
    
    loss = 1 - t(estimatedM$hm) %*% estimatedM$alpha
  }, error = function(e){e}
  )
  
  if (inherits(loss, "error") || !is.finite(loss)){
    loss <- .Machine$double.xmax
  }
  
  if (verbose > 0){
    cat("loss = ", loss, "\n")
  }
  
  return (loss)
}

