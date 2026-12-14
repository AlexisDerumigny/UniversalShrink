
#' Ridge higher order shrinkage
#' 
#' The findings of Bodnar and Parolya (2025) yield the ridge higher-order
#' nonlinear shrinkage estimator of the precision matrix given by
#' \deqn{
#' \mathbf{S}_{HOS}^-(t^*)
#' =
#' \hat{\alpha}_0^-(t^*)\mathbf{I}_p
#' +
#' \sum_{j=1}^m
#' \hat{\alpha}_j^-(t^*)
#' (\mathbf{S}_n^-(t))^j
#' }
#' where \eqn{\mathbf{S}_n^-(t^*)=(\mathbf{S}_n+t^*\mathbf{I}_p)^{-1}} is the
#' Ridge estimator evaluated at optimal point \eqn{t^*>0} and
#' \eqn{\mathbf{S}} is the sample covariance matrix and \eqn{\mathbf{I}_p} is 
#' \eqn{p}-dimensional identity matrix. The vector \eqn{
#' \hat{\boldsymbol{\alpha}}^{-}(m,t^*)
#' =
#' (\hat{\alpha}_0^-(t^*),\hat{\alpha}_1^-(t^*),\ldots,
#' \hat{\alpha}_m^-(t^*) )^\top
#' }
#' is given by
#' \deqn{
#' \hat{\boldsymbol{\alpha}}^{-}(m,t^*)
#' =
#' \widehat{\mathbf{M}}^{-}(m,t^*)^{-1}
#' \hat{\mathbf{m}}^{-}(m,t^*)
#' .}
#' The optimal value \eqn{t^*} is obtained by minimizing over \eqn{t > 0}
#' the function
#' \deqn{
#' \hat{L}_2^{-}(m,t)
#' =
#' 1 -
#' \hat{\mathbf{m}}^{-}(m,t)^\top
#' \widehat{\mathbf{M}}^{-}(m,t)^{-1}
#' \hat{\mathbf{m}}^{-}(m,t)
#' .}
#' Here,
#' \eqn{
#' \hat{\mathbf{m}}^{-}(m,t)
#' =
#' \begin{pmatrix}
#' \hat{q}_1 \\
#' \hat{\tilde{s}}_{1,1}(t) \\
#' \vdots \\
#' \hat{\tilde{s}}_{m,1}(t)
#' \end{pmatrix}
#' }
#' and
#' \eqn{
#' \widehat{\mathbf{M}}^{-}(m,t)
#' =
#' \begin{pmatrix}
#' \hat{q}_2 & \hat{\tilde{s}}_{1,2}(t) & \ldots & \hat{\tilde{s}}_{m,2}(t) \\
#' \hat{\tilde{s}}_{1,2}(t) & \hat{\tilde{s}}_2(t) & \ldots
#' & \hat{\tilde{s}}_{m+1,2}(t) \\
#' \vdots & \vdots & \ddots & \vdots \\
#' \hat{\tilde{s}}_{m,2}(t) & \hat{\tilde{s}}_{m+1,2}(t) & \ldots
#' & \hat{\tilde{s}}_{2m,2}(t)
#' \end{pmatrix}
#' }, where
#' the quantities \eqn{\hat{\tilde{s}}_{j,l}(t)} are defined in
#' Bodnar and Parolya (2025). This procedure ensures that the loss 
#'\eqn{||\mathbf{S}_{HOS}^-(t^*)\boldsymbol{\Sigma}-\mathbf{I}_p||^2_F}
#' is asymptotically minimized with probability one.
#' 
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
#' # Fixed regularization parameter
#' 
#' for (m in 0:2){
#'   cat("m = ", m, "\n")
#'   precision_fixed_t = ridge_higher_order_shrinkage(X, m = m, t = 10)
#'       
#'   cat("loss = ", LossFrobenius2(precision_fixed_t, Sigma = Sigma), "\n")
#'   print(coef(precision_fixed_t))
#'   cat("\n")
#' }
#' 
#' # Select the order m and the regularization parameter automatically
#' 
#' precision_auto = ridge_higher_order_shrinkage(X, m = "auto", m_max = 3,
#'                                              warn_large_m = FALSE)
#' precision_auto$m
#' precision_auto$selection
#' 
#' # Select only the order m, for a fixed regularization parameter
#' 
#' precision_auto_t = ridge_higher_order_shrinkage(X, m = "auto", t = 10,
#'                                                m_max = 3, warn_large_m = FALSE)
#' precision_auto_t$m
#' 
#' # Select the regularization parameter automatically
#' 
#' for (m in 0:2){
#'   cat("m = ", m, "\n")
#'   precision_optimized_t = ridge_higher_order_shrinkage(X, m = m)
#'       
#'   cat("loss = ", LossFrobenius2(precision_optimized_t, Sigma = Sigma), "\n")
#'   
#'   if (m>0){ cat("t = ", get_t(precision_optimized_t), "\n") }
#'   print(coef(precision_optimized_t))
#'   cat("\n")
#' }
#' 
#' 
#' @export
#' 
ridge_higher_order_shrinkage <- function(
    X, m = 3, centeredCov = TRUE, t = NULL, 
    optimizationControls = NULL, verbose = 0, 
    method_invM = "recursive", mpfr = FALSE, precBits = 2^16,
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
        compute_ridge_hos_path(X = X, prep = prep, t = t_, m_max = m_max,
                               centeredCov = centeredCov, verbose = verbose,
                               mpfr = mpfr, precBits = precBits)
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
      method = "Ridge higher-order shrinkage",
      call = call_,
      verbose = verbose,
      selection = selection
    ) )
  }
  
  if (is.null(t)){
    result = ridge_higher_order_shrinkage_optimal(
      X = X, m = m, centeredCov = centeredCov, verbose = verbose,
      optimizationControls = optimizationControls,
      method_invM = method_invM, call_ = call_,
      mpfr = mpfr, precBits = precBits, warn_large_m = warn_large_m)
    
  } else {
    result = ridge_higher_order_shrinkage_non_optimized(
      X = X, m = m, centeredCov = centeredCov, t = t, verbose = verbose,
      method_invM = method_invM, call_ = call_, mpfr = mpfr, precBits = precBits, 
      warn_large_m = warn_large_m)
  }
  
  result$selection = selection
  
  return (result)
}

# Path of the ridge higher-order shrinkage estimators of orders 0, ..., m_max
# for a given t, see `compute_hos_path()`.
compute_ridge_hos_path <- function(X, prep, t, m_max, centeredCov, verbose = 0,
                                   mpfr = FALSE, precBits = 2^16)
{
  if (m_max == 0){
    return (compute_hos_path(
      hm = prep$q1, all_tr = numeric(0), M00 = prep$q2,
      L0 = 1 - prep$q1^2 / prep$q2, loss_direction = "decreasing"))
  }
  
  ridge_ = ridge(X = X, centeredCov = centeredCov, t = t,
                 verbose = verbose - 1, method_inversion = "auto")
  
  estimatedM = compute_M_t_ridge(
    m = m_max, c_n = prep$c_n, q1 = prep$q1, q2 = prep$q2,
    S_t_inverse = as.matrix(ridge_), t = t, method_invM = "recursive",
    verbose = verbose - 2, mpfr = mpfr, precBits = precBits)
  
  return (hos_path_precision_from_M(
    estimatedM, verbose = verbose - 2, mpfr = mpfr, precBits = precBits))
}


ridge_higher_order_shrinkage_non_optimized <- function(
    X, m, centeredCov, t, verbose = 0, method_invM = "recursive", call_ = NULL,
    mpfr, precBits, warn_large_m = TRUE)
{
  if (verbose > 0){
    cat("Starting `ridge_higher_order_shrinkage_non_optimized` (known t)...\n")
  }
  check_Rmpfr(mpfr)
  
  # Get sizes of Y
  n = nrow(X)
  p = ncol(X)
  
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov,
                       verbose = verbose)
  
  # Sample covariance matrix
  S <- cov_with_centering(X = X, centeredCov = centeredCov)
  
  # Identity matrix of size p
  Ip = diag(nrow = p)
  
  if (verbose > 0){
    cat("*  t = ", t, "\n")
    cat("*  m = ", m, "\n")
  }
  
  # Regularized sample covariance matrix (Tikhonov regularization)
  ridge_ = ridge(X = X, centeredCov = centeredCov, t = t, verbose = verbose - 1,
                 method_inversion = "auto")
  
  S_t_inverse <- as.matrix(ridge_)
  
  q1 <- tr(S) / p
  q2 <- tr(S %*% S) / p - c_n * q1^2
  if (verbose > 0){
    cat("Starting values: \n")
    cat("*  q1 = ", q1, "\n")
    cat("*  q2 = ", q2, "\n\n")
  }
  
  estimatedM = compute_M_t_ridge(
    m = m, c_n = c_n, q1 = q1, q2 = q2, S_t_inverse = S_t_inverse,
    t = t, method_invM = method_invM, verbose = verbose - 1,
    mpfr = mpfr, precBits = precBits)
  
  alpha = estimatedM$alpha
  
  estimated_precision_matrix = alpha[1] * Ip
  power_S_t_inverse = Ip
  
  for (k in 1:m){
    power_S_t_inverse = power_S_t_inverse %*% S_t_inverse
    estimated_precision_matrix = estimated_precision_matrix + 
      alpha[k + 1] * power_S_t_inverse
  }
  
  result = new_estimated_precision_matrix(
    estimate = estimated_precision_matrix,
    n = n,
    p = p,
    centeredCov = centeredCov,
    M = estimatedM$M,
    invM = estimatedM$invM,
    hm = estimatedM$hm,
    alpha = alpha,
    v = estimatedM$v,
    t = t,
    m = m,
    method = "Ridge higher-order shrinkage",
    method_invM = method_invM,
    method_ridge_inversion = ridge_$method_ridge_inversion,
    call = call_
  )
  
  return (result)
}




ridge_higher_order_shrinkage_optimal <- function(
    X, m, centeredCov = TRUE, verbose = 0, optimizationControls = NULL,
    method_invM = "recursive", call_ = NULL, mpfr, precBits, warn_large_m = TRUE)
{
  if (verbose > 0){
    cat("Starting `ridge_higher_order_shrinkage_optimal` (with unknown t)...\n")
  }
  check_Rmpfr(mpfr)
  
  # Get sizes of X
  n = nrow(X)
  p = ncol(X)
  
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov,
                       verbose = verbose)
  
  # Sample covariance matrix
  S <- cov_with_centering(X = X, centeredCov = centeredCov)
  
  # Identity matrix of size p
  Ip = diag(nrow = p)
  
  
  q1 <- tr(S) / p
  q2 <- tr(S %*% S) / p - c_n * q1^2
  
  
  estimatedLoss <- function (t){
    
    # Regularized sample covariance matrix (Tikhonov regularization)
    ridge_ = ridge(X = X, centeredCov = centeredCov, t = t, verbose = verbose,
                   method_inversion = "auto")
    
    S_t_inverse <- as.matrix(ridge_)
    
    loss = tryCatch({
      loss_L2_ridge_higher_order(
        t = t, m = m, c_n = c_n, q1 = q1, q2, S_t_inverse = S_t_inverse,
        verbose = verbose - 2, method_invM = method_invM,
        mpfr = mpfr, precBits = precBits)
      
    }, error = function(e){e}
    )
    
    if (inherits(loss, "error") || !is.finite(loss)){
      loss <- .Machine$double.xmax
    }
    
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
  
  
  # ============================================================================
  # We now compute the estimator using this t_optimal that was found.
  
  # Regularized sample covariance matrix (Tikhonov regularization)
  ridge_ = ridge(X = X, centeredCov = centeredCov, t = t_optimal,
                 verbose = verbose - 1, method_inversion = "auto")
  
  S_t_inverse <- as.matrix(ridge_)
  
  estimatedM = compute_M_t_ridge(
    m = m, c_n = c_n, q1 = q1, q2 = q2, S_t_inverse = S_t_inverse,
    t = t_optimal, method_invM = method_invM, verbose = verbose - 1,
    mpfr = mpfr, precBits = precBits)
  
  alpha = estimatedM$alpha
  
  estimated_precision_matrix = alpha[1] * Ip
  power_S_t_inverse = Ip
  
  for (k in 1:m){
    power_S_t_inverse = power_S_t_inverse %*% S_t_inverse
    estimated_precision_matrix = estimated_precision_matrix + 
      alpha[k + 1] * power_S_t_inverse
  }
  
  result = new_estimated_precision_matrix(
    estimate = estimated_precision_matrix,
    n = n,
    p = p,
    centeredCov = centeredCov,
    M = estimatedM$M,
    invM = estimatedM$invM,
    method_invM = method_invM,
    hm = estimatedM$hm,
    alpha = alpha,
    v = estimatedM$v,
    t = t_optimal,
    estimated_loss = if (optimizationControls$method == "optimize") {
      result_optimization$objective},
    method = "Ridge higher-order shrinkage",
    method_ridge_inversion = ridge_$method_ridge_inversion,
    result_optimization = result_optimization,
    call = call_
  )
  
  return (result)
}


#' This returns the loss (lower is better)
#' 
#' @noRd
loss_L2_ridge_higher_order <- function(t, m, c_n, q1, q2, S_t_inverse,
                                       verbose = 0, method_invM = "recursive",
                                       mpfr = FALSE, precBits = 2^16)
{
  estimatedM = compute_M_t_ridge(
    m = m, c_n = c_n, q1 = q1, q2 = q2, S_t_inverse = S_t_inverse,
    t = t, method_invM = method_invM, verbose = verbose - 1,
    mpfr = mpfr, precBits = precBits)
  
  loss = 1 - t(estimatedM$hm) %*% estimatedM$alpha
  
  return (loss)
}

#' Helper function to check the Bell polynomials and stop if any of the
#' computed values is not finite.
#' 
#' @noRd
stop_non_finite_bell_polynomials <- function(
    Bell_polynomials, m, c_n, q1, q2, v, call = sys.call(-1)
) {
  non_finite <- !is.finite(Bell_polynomials)
  
  # Return normally when there is no numerical problem.
  if (!any(non_finite)) {
    return(invisible(NULL))
  }
  
  n_Bell_polynomials <- length(Bell_polynomials)
  n_non_finite <- sum(non_finite)
  
  # For a matrix, this gives the row and column of each problematic value.
  non_finite_indices = which(non_finite, arr.ind = TRUE)
  
  message <- paste0(
    "Numerical error while computing Bell polynomials in ",
    "`compute_sv_ridge`: ",
    n_non_finite, " non-finite ",
    if (n_non_finite == 1L) "value" else "values",
    " out of ", n_Bell_polynomials, ".\n",
    "Debug information:\n",
    "m = ", m,
    "; c_n = ", c_n,
    "; q1 = ", q1,
    "; q2 = ", q2,
    "\n",
    "v = ",
    paste(utils::capture.output(dput(v)), collapse = "\n")
  )
  
  condition <- UniversalShrink_error_condition_base(
    message = message,
    subclass = c("BellPolynomialNumericalError", "NumericalError"),
    call = call,
    
    # Structured debugging information
    Bell_polynomials = Bell_polynomials,
    non_finite_indices = non_finite_indices,
    n_non_finite = n_non_finite,
    n_Bell_polynomials = n_Bell_polynomials,
    m = m,
    c_n = c_n,
    q1 = q1,
    q2 = q2,
    v = v
  )
  
  stop(condition)
}


#' Compute the vector hat s for the higher-order shrinkage of the ridge
#' estimator and also hat v
#'
#' Do we want to make it two separate functions?
#'
#' @return a list with the following components
#' \itemize{
#'    \item `s`: a matrix with 2m rows and 2 columns
#'    \item `v`: a vector of size 2m-1
#' }
#' 
#' @noRd
compute_sv_ridge <- function(m, c_n, S_t_inverse, q1, q2, t, verbose)
{
  v_0_t <- v_hat_j_of_t(t = t, j = 0, S_t_inverse_pow_jp1 = S_t_inverse,
                        c_n = c_n)
  
  v = rep(NA, 2 * m - 1)
  
  S_t_inverse_pow_jp1 = S_t_inverse
  
  for (j in 1:(2*m - 1)){
    S_t_inverse_pow_jp1 = S_t_inverse %*% S_t_inverse_pow_jp1
    v[j] <- v_hat_j_of_t(t = t, j = j,
                         S_t_inverse_pow_jp1 = S_t_inverse_pow_jp1,
                         c_n = c_n)
  }
  if (verbose > 0){
    cat("Estimation of v(t0) = ", v_0_t, "\n\n")
    cat("Estimation of the derivatives of v:\n")
    print(v)
    cat("\n")
  }
  
  Bell_polynomials = bellPolynomials(v, verbose = verbose - 1)
  # Removing the lines corresponding to n = 0 and k = 0
  Bell_polynomials = Bell_polynomials[-1, -1, drop = FALSE]
  
  # We check and stop if any value of Bell_polynomials is not finite
  stop_non_finite_bell_polynomials(Bell_polynomials = Bell_polynomials,
                                   m = m, c_n = c_n, q1 = q1, q2 = q2, v = v)
  
  h <- rep(NA, 2 * m)
  h[2] = - 1 / v[1]
  
  if (2 <= 2 * m - 1){
    for (j in 2:(2 * m - 1)){
      h[j + 1] = h_hat_jp1_t(h_hat_until_j = h[1:j],
                             v_hat_until_j = v[1:j],
                             j = j,
                             Bell_polynomials = Bell_polynomials)
    }
  }
  
  if (verbose > 0){
    cat("Estimation of h:\n")
    print(h)
    cat("\n")
  }
  
  # we use h[-1] because h[1] is always NA.
  if (any(!is.finite(h[-1]))) {
    stop(UniversalShrink_error_condition_base(
      message = "Numerical error in computing h",
      subclass = "NumericalError",
      h = h, t = t, m = m,
      c_n = c_n, v_0_t = v_0_t, v = v
    ) )
  }
  
  d <- compute_d_kl(v_0_t = v_0_t, c_n = c_n, kmax = 2 * m - 1,
                    h_hat_kmaxp1_t = h[2:(2 * m)],
                    t = t, q1 = q1)
  
  if (nrow(d) != 2 * m){
    stop(UniversalShrink_error_condition_base(
      message = "d should be of the right size.",
      subclass = "InternalError") )
  }
  
  if (verbose > 0){
    cat("Estimation of d[k,l]:\n")
    print(d)
    cat("\n")
  }
  
  s <- matrix(nrow = 2 * m, ncol = 2)
  for (index in 1:(2 * m)){
    j = index - 1
    # so that index = j + 1
    if (verbose > 1){
      cat("We are now computing s[", index, ",], corresponding to j =", j,
          "\n", sep = "")
    }
    
    # Remember that d[1,l] corresponds in the paper to d_{0,l}
    # because indexing starts at 1.
    s[index, 1] = t^(-j - 1) * d[1, 1]
    s[index, 2] = t^(-j - 1) * d[1, 2]
    
    if (verbose > 1){
      cat("d[0, 2] = ", d[1, 2], "\n")
      cat("s[", index, ", 2] =", s[index, 2], "\n", sep = "")
    }
    
    if (j >= 1){
      # Otherwise the sum is empty
      for (i in 1:j){
        for (k in 1:i){
          if (verbose > 2){
            cat("This is term i =", i, ", k =", k, "\n")
          }
          Bell_polynomial = Bell_polynomials[i, k]
            # kStatistics::e_eBellPol(i, k, c(v[1:(i - k + 1)], rep(0, k - 1)) )
          
          multiplicative_factor = t^(- (j - i) - 1) * (-1)^(i + k) * 
            factorial(k) / factorial(i) * Bell_polynomial
          
          if (verbose > 2){
            cat("Bell_polynomial = ", Bell_polynomial, "\n")
          }
          
          for (l in 1:2){
            # Remember that d[k + 1, l] corresponds in the paper to d_{k,l}
            additional_term = multiplicative_factor * d[k + 1, l]
            
            if ( (verbose > 2) && (l == 2)){
              cat("l = ", l, ", d_{k,l} = ", d[k + 1, l], "\n")
              cat("l = ", l, ", additional_term = ", additional_term, "\n")
            }
            
            s[index, l] = s[index, l] + additional_term
          }
        }
      }
    }
  }
  
  if (verbose > 0){
    cat("Estimation of s:\n")
    print(s)
    cat("\n")
  }
  
  if (any(!is.finite(s))) {
    stop(UniversalShrink_error_condition_base(
      message = "Numerical error in computing s",
      subclass = "NumericalError"
    ))
  }
  
  return (list(s = s, v = v))
}


# Compute the matrix M for the higher-order shrinkage of the ridge estimator.
# 
# @return a list with
# - a square matrix M of size (m + 1)
# - a vector hm of size (m + 1)
# - the estimator of v
compute_M_t_ridge <- function(m, c_n, S_t_inverse, q1, q2, t, method_invM,
                              verbose, mpfr, precBits)
{
  s_and_v = compute_sv_ridge(m = m, c_n = c_n,
                             S_t_inverse = S_t_inverse, q1 = q1, q2 = q2,
                             t = t, verbose = verbose - 1)
  s = s_and_v$s
  v = s_and_v$v
  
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
  
  # TODO: compute all estimators for smaller m here using submatrices of
  # this matrix
  
  if (method_invM == "solve"){
    invM = solve(M)
    
  } else if (method_invM == "ginv"){
    if (!requireNamespace("MASS", quietly = TRUE)){
      stop(UniversalShrink_error_condition_base(
        message = paste0(
          "Package `MASS` must be installed to use ",
          "`method_invM = \"ginv\"`."),
        subclass = "MissingPackageError"
      ))
    }
    
    invM = MASS::ginv(M)
    
  } else if (method_invM == "recursive"){
    if (verbose > 0){
      cat("Using the recursive formula to compute the inverse of",
          "the matrix M...\n")
    }
    
    invM = compute_M_inverse(
      m = m,
      all_tr0 = 1 / s2[1],
      all_tr = s2[-1],
      verbose = verbose - 2,
      mpfr = mpfr,
      precBits = precBits
    )
    
    if (verbose > 1){
      cat("M^{-1} = \n")
      print(invM)
    }
    
  } else {
    stop(error_invalid_method_invM(method_invM))
  }
  
  alpha = invM %*% hm
  
  if (verbose > 0){
    cat("Optimal alpha: \n")
    print(alpha)
  }
  
  return(list(M = M, invM = invM, hm = hm, v = v, alpha = alpha, s2 = s2))
}


#' @param h_hat_kmaxp1_t vector of size kmax, with the entries
#' k = 2 until k = kmax + 1
#' 
#' @noRd
compute_d_kl <- function(v_0_t, c_n, kmax, h_hat_kmaxp1_t, t, q1)
{
  if (length(h_hat_kmaxp1_t) != (kmax + 1 - 2 + 1)){
    stop(UniversalShrink_error_condition_base(
      paste0("The length of h_hat_kmaxp1_t is ", length(h_hat_kmaxp1_t),
             "but it is supposed to be: ", (kmax + 1 - 2 + 1) ,
             "because it goes from 2 to ", kmax + 1, "."),
      subclass = "InternalError") )
  }
  
  d_01 = 1 / (c_n * v_0_t) - t / c_n
  d_k1 = 1 / (c_n * v_0_t^(1 + (1:kmax)) ) - h_hat_kmaxp1_t / c_n
  
  d_02 = (q1 - d_01) / v_0_t
  
  d_k2 = rep(NA, kmax)
  for (k in 1:kmax){
    
    # Previous value of d_{k-1, 2} to be used in the recursion
    if (k == 1){
      d_km1_2 = d_02
    } else {
      d_km1_2 = d_k2[k - 1]
    }
    
    d_k2[k] <- (d_km1_2 - d_k1[k]) / v_0_t
  }
  
  result = cbind(c(d_01, d_k1), c(d_02, d_k2))
  colnames(result) <- c("l = 1", "l = 2")
  rownames(result) <- paste0("k = ", 0:(nrow(result) - 1) )
  
  return (result)
}


#' @param v_hat_until_j vector of size j with the first derivative of v until
#' the j-th derivative of v
#' 
#' @param h_hat_until_j vector of size j, with NA value at the first entry
#' and \eqn{\hat{h}_{k}} at the k-th entry
#' 
#' @param j value of j, has to be at least 2
#' 
#' @noRd
h_hat_jp1_t <- function(h_hat_until_j, v_hat_until_j, j, Bell_polynomials)
{
  if (length(h_hat_until_j) != j){
    stop(UniversalShrink_error_condition_base(
      "length(h_hat_until_j) should be equal to j",
      subclass = "InternalError") )
  }
  if (length(v_hat_until_j) != j){
    stop(UniversalShrink_error_condition_base(
      "length(v_hat_until_j) should be equal to j",
      subclass = "InternalError") )
  }
  
  ugly_sum <- 0
  
  if (j > 2){
    # This is the sum from to 2 to j-1, so if j == 2, then the sum is empty
    # so we compute the sum only if j > 2.
    for (k in 2:(j-1))
    {
      ugly_sum <- ugly_sum +
        (-1)^(k) * factorial(k) * h_hat_until_j[k+1] *
        # kStatistics::e_eBellPol(
        #   j, k, c(v_hat_until_j[1:(j - k + 1)], rep(0, k - 1)) )
        Bell_polynomials[j, k]
    }
  }
  
  numerator = v_hat_until_j[j] + v_hat_until_j[1] * ugly_sum
  
  denominator = v_hat_until_j[1]^(j + 1) * (-1)^(j + 1) * factorial(j)
  
  result = numerator / denominator
  
  return (result)
}


#' Estimation of the derivative of the function v()
#' 
#' @param S_t_inverse_pow_jp1 inverse of the regularized covariance matrix
#' to the power of j+1
#' @param t regularization parameter
#' @param c_n p/n parameter (potentially adjusted for centering)
#' @param j order of the derivative of the function \eqn{v()}
#' 
#' @noRd
v_hat_j_of_t <- function(t, j, S_t_inverse_pow_jp1, c_n)
{
  p = nrow(S_t_inverse_pow_jp1)
  
  result = (-1)^j * factorial(j) * c_n * 
    ( tr(S_t_inverse_pow_jp1) / p - (c_n - 1)/c_n * t^(-(j+1) ) )
  
  # cat("j = ", j, "; trace = ", tr(S_t_inverse_pow_jp1) / p, "\n")
  
  return(result)
}

