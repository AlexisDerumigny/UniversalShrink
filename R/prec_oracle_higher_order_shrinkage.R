#' Oracle higher order shrinkage of the precision matrix
#'
#' This function computes the oracle estimator of the precision
#' matrix using the polynomial
#' \deqn{
#' \mathbf{\Pi}_{n;HOS}^{\#,or}(m,t)
#' =\alpha_0^*(m,t)\mathbf{I}_p
#' +\sum_{j=1}^m\alpha_j^*(m,t)
#' (\mathbf{S}_n^\#(t))^j,
#' }
#' where \eqn{\boldsymbol{\alpha}^*(m,t)
#' =(\alpha_0^*(m,t),\alpha_1^*(m,t),
#' \ldots,\alpha_m^*(m,t))^\top}
#' is given by
#' \deqn{
#' \boldsymbol{\alpha}^*(m,t)
#' =\mathbf{M}^\#(m,t)^{-1}\mathbf{m}^\#(m,t)
#' }
#' with
#' \deqn{
#' \mathbf{m}^\#(m,t)=
#' \begin{pmatrix}
#' \frac{1}{p}\operatorname{tr}[\boldsymbol{\Sigma}]\\
#' \frac{1}{p}\operatorname{tr}[\mathbf{S}_n^\#(t)\boldsymbol{\Sigma}]\\
#' \vdots\\
#' \frac{1}{p}\operatorname{tr}[(\mathbf{S}_n^\#(t))^m
#' \boldsymbol{\Sigma}]
#' \end{pmatrix}
#' \quad \text{and}\quad
#' \mathbf{M}^\#(m,t)=
#' \begin{pmatrix}
#' s_0 & s_1 & \ldots & s_m\\
#' s_1 & s_2 & \ldots & s_{m+1}\\
#' \vdots & \vdots & \ddots & \vdots\\
#' s_m & s_{m+1} & \ldots & s_{2m}
#' \end{pmatrix},
#' }
#' where
#' \eqn{s_j=p^{-1}\operatorname{tr}[
#' (\mathbf{S}_n^\#(t))^j\boldsymbol{\Sigma}^2]}.
#' Here, \eqn{\mathbf{S}_n^\#(t)} denotes the baseline
#' estimator of the precision matrix, where
#' \eqn{\#\in\{+,-,\pm\}} corresponds to the Moore-Penrose,
#' ridge (Tikhonov) and Moore-Penrose-ridge estimators,
#' respectively. The baseline estimator is selected using
#' \code{nameEstimator}.
#' The parameter \eqn{t>0} is the regularization parameter
#' for the ridge and Moore-Penrose-ridge estimators. If
#' \code{t = NULL}, its value is determined by minimizing
#' \deqn{
#' L_{n;2}^\#(m,t)
#' =1-\mathbf{m}^\#(m,t)^\top
#' \mathbf{M}^\#(m,t)^{-1}\mathbf{m}^\#(m,t).
#' }
#' For the Moore-Penrose estimator, the regularization
#' parameter is not required.
#' 
#' @param nameEstimator name of the estimator of which we compute the oracle of.
#' If \code{nameEstimator = "Moore-Penrose"}, this computes the finite-sample
#' oracle of the higher-order shrinked Moore-Penrose estimator. Other
#' possibilities are \code{"ridge"} and \code{"MPR"}.
#' 
#' @param Sigma true covariance matrix
#' 
#' @param m the order of the shrinkage. It must be an integer, at least 0,
#' or `"auto"` (the default) to select it from the data, jointly with `t` if
#' it is not provided, see `m_max`, `epsilon` and `criterion` below.
#' 
#' @template param-m-selection
#' @template param-mpfr
#' 
#' @inheritParams MPR_higher_order_shrinkage
#' 
#' 
#' @template returns-EstimatedPrecisionMatrix
#' 
#' @details
#' When `m = "auto"`, the selection is based on the oracle loss, which is
#' computed with the true `Sigma`, for the orders `0, ..., m_max` at once by a
#' recursion. For the ridge and Moore-Penrose-ridge baseline estimators, 
#' `m` and `t` are selected jointly on a grid, in the same way as in
#' [ridge_higher_order_shrinkage()] and [MPR_higher_order_shrinkage()]: the
#' grid is `t` if it is provided, otherwise `optimizationControls$grid` if
#' it is provided, and the default grid of the package if not.
#' The returned object additionally contains the selected `m` and 
#' a data frame `selection` with the columns `m`, `loss_hat` (the oracle loss,
#' minimized over the grid if there is one), `rel_gain` (the quantity compared
#' to `epsilon`) and, for the ridge and Moore-Penrose-ridge estimators, `t_hat`.
#' 
#' @examples
#' 
#' n = 50
#' p = 1.2 * n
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
#' # Data-driven choice of the order m, based on the oracle loss
#' oracle_auto = prec_oracle_higher_order_shrinkage(
#'     X = X, Sigma = Sigma, nameEstimator = "Moore-Penrose", m = "auto",
#'     m_max = 3)
#' oracle_auto$m
#' oracle_auto$selection
#' 
#' for (m in 0:3){
#'   cat("\nm = ", m, "\n")
#'   cat("MP: \n")
#'   precision_higher_order_shrinkage_Cent = Moore_Penrose_higher_order_shrinkage(
#'       X, m = m, centeredCov = TRUE, verbose = 0)
#'   
#'   oracle = prec_oracle_higher_order_shrinkage(
#'       X = X, m = m, Sigma = Sigma, nameEstimator = "Moore-Penrose",
#'       centeredCov = TRUE,method_invM = "recursive", verbose = 0)
#'       
#'   print(LossInverseFrobenius2(precision_higher_order_shrinkage_Cent, Sigma))
#'   print(LossInverseFrobenius2(oracle, Sigma))
#'   
#'   cat("ridge: \n")
#'   precision_higher_order_shrinkage_Cent = ridge_higher_order_shrinkage(
#'       X, m = m, centeredCov = TRUE, verbose = 0)
#'   
#'   oracle = prec_oracle_higher_order_shrinkage(
#'       X = X, m = m, Sigma = Sigma, nameEstimator = "ridge",
#'       centeredCov = TRUE,method_invM = "recursive", verbose = 0)
#'       
#'   print(LossInverseFrobenius2(precision_higher_order_shrinkage_Cent, Sigma))
#'   print(LossInverseFrobenius2(oracle, Sigma))
#'   cat("optimal t = ", get_t(precision_higher_order_shrinkage_Cent),
#'       " (BF) ,  ", get_t(oracle), " (oracle) \n")
#'   
#'   cat("MPR: \n")
#'   precision_higher_order_shrinkage_Cent = MPR_higher_order_shrinkage(
#'       X, m = m, centeredCov = TRUE, verbose = 0)
#'   
#'   oracle = prec_oracle_higher_order_shrinkage(
#'       X = X, m = m, Sigma = Sigma, nameEstimator = "MPR",
#'       centeredCov = TRUE, method_invM = "recursive", verbose = 0)
#'       
#'   print(LossInverseFrobenius2(precision_higher_order_shrinkage_Cent, Sigma))
#'   print(LossInverseFrobenius2(oracle, Sigma))
#'   cat("optimal t = ", get_t(precision_higher_order_shrinkage_Cent),
#'       " (BF) ,  ", get_t(oracle), " (oracle) \n")
#' }
#' 
#' 
#' @export
prec_oracle_higher_order_shrinkage <- function(
    X, m = "auto", Sigma, nameEstimator, t = NULL, centeredCov = TRUE,
    method_invM = "recursive", verbose = 0, optimizationControls = NULL,
    mpfr = FALSE, precBits = 2^16,
    m_max = 5, epsilon = 0.01, criterion = "relative_loss_decrease")
{
  if (verbose > 0) {
    cat("Starting prec_oracle_higher_order_shrinkage...\n")
  }
  call_ = match.call()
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
  
  if (verbose > 0) {
    cat("nameEstimator = ", nameEstimator, "\n")
  }
  if (!is.matrix(Sigma)) {
    stop(UniversalShrink_error_condition_base(
      message = "Sigma should be a matrix.",
      subclass = "InvalidArgumentError"
    ))
  }
  if (nrow(Sigma) != p || ncol(Sigma) != p) {
    stop(UniversalShrink_error_condition_base(
      message = "Sigma should be of dimension p * p.",
      subclass = c("IncompatibleMatrixDimensionsError", "InvalidArgumentError")
    ))
  }
  
  selection = NULL
  
  if (identical(m, "auto")) {
    check_large_m(warn = FALSE, p = p, m = m_max, call = call_)
    
    selected = select_m_oracle(
      X = X, S = S, Sigma = Sigma, nameEstimator = nameEstimator, t = t,
      centeredCov = centeredCov, n = n, p = p, c_n = c_n,
      optimizationControls = optimizationControls, m_max = m_max,
      epsilon = epsilon, criterion = criterion, verbose = verbose,
      mpfr = mpfr, precBits = precBits, call = call_)
    
    m = selected$m
    selection = selected$selection
    if (nameEstimator %in% c("ridge", "MPR") && m > 0) {
      t = selected$t
    }
    
    if (verbose > 0){
      cat("*  Selected m = ", m, "\n")
    }
  }
  
  if (m == 0) {
    q1_oracle = tr(Sigma) / p
    q2_oracle = tr(Sigma %*% Sigma) / p
    alpha = q1_oracle / q2_oracle
    M = matrix(q2_oracle, nrow = 1L, ncol = 1L)
    hm = q1_oracle
    invM = matrix( 1 / q2_oracle, nrow = 1L, ncol = 1L)
    
    estimated_precision_matrix = alpha * Ip
    
    return (new_estimated_precision_matrix(
      estimate = estimated_precision_matrix,
      n = n,
      p = p,
      centeredCov = centeredCov,
      M = M,
      hm = hm,
      invM = invM,
      alpha = alpha,
      method = "Oracle higher-order shrinkage",
      nameBaselineEstimator = nameEstimator,
      call = call_,
      m = 0L,
      selection = selection
    ) )
  }
  
  if (nameEstimator == "Moore-Penrose") {
    
    # Moore-Penrose inverse of the sample covariance matrix
    iS_MP <- Moore_Penrose(X = X, centeredCov = centeredCov)
    estimated_precision_matrix <- as.matrix(iS_MP)
    
  } else if (nameEstimator %in% c("ridge", "MPR")) {
    
    if (is.null(t)) {
      do_optimization = TRUE
      
      if (nameEstimator == "ridge") {
        
        estimatedLoss <- function(t){
          loss = loss_L2_ridge_oracle_higher_order_optimal(
            S = S, t = t, Ip = Ip, p = p, m = m, Sigma = Sigma,
            method_invM = method_invM, verbose = verbose - 2,
            mpfr = mpfr, precBits = precBits)
          
          return (loss)
        }
        
      } else if (nameEstimator == "MPR") {
        
        estimatedLoss <- function(t){
          loss = loss_L2_MPR_oracle_higher_order_optimal(
            S = S, t = t, Ip = Ip, p = p, m = m, Sigma = Sigma,
            method_invM = method_invM, verbose = verbose - 2,
            mpfr = mpfr, precBits = precBits)
          
          return (loss)
        }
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
      t = t_optimal
      
    } else {
      do_optimization = FALSE
      if (verbose > 0){
        cat("*  t = ", t, "\n")
      }
    }
    
    iS_ridge <- solve(S + t * Ip)
    
    if (nameEstimator == "ridge") {
      estimated_precision_matrix = iS_ridge
      
    } else if (nameEstimator == "MPR") {
      
      MPR_estimator <- iS_ridge - t * iS_ridge %*% iS_ridge
      estimated_precision_matrix = MPR_estimator
    }
  } else {
    stop(UniversalShrink_error_condition_base(
      message = paste0(
        "nameEstimator = '", nameEstimator, "' is not valid.",
        "It should be one of the following: 'Moore-Penrose', 'ridge', 'MPR'."),
      subclass = "InvalidArgumentError") )
  }
  
  
  resultM <- compute_M_oracle(
    estimator_S = estimated_precision_matrix, Sigma = Sigma, m = m, Ip = Ip,
    p = p, method_invM = method_invM, verbose = verbose, 
    mpfr = mpfr, precBits = precBits)
  
  alpha = resultM$alpha
  
  result = alpha[1] * Ip
  power_estimated_precision = Ip
  
  for (k in 1:m){
    power_estimated_precision = 
      power_estimated_precision %*% estimated_precision_matrix
    
    result = result + alpha[k + 1] * power_estimated_precision
  }
  
  result = new_estimated_precision_matrix(
    estimate = result,
    n = n,
    p = p,
    centeredCov = centeredCov,
    
    M = resultM$M,
    hm = resultM$hm,
    invM = resultM$invM,
    
    alpha = alpha,
    t_optimal = if(nameEstimator %in% c("ridge", "MPR") && do_optimization) {
      t_optimal} ,
    t = if(nameEstimator %in% c("ridge", "MPR") && !do_optimization) {
      t} ,
    result_optimization =
      if(nameEstimator %in% c("ridge", "MPR") && do_optimization) {
        result_optimization} ,
    method = "Oracle higher-order shrinkage",
    method_invM = method_invM,
    nameBaselineEstimator = nameEstimator,
    call = call_,
    m = m,
    selection = selection
  )
  
  return (result)
}

# Selection of m (and of t for the ridge and MPR inverses) for the oracle
# higher-order shrinkage estimators, based on the oracle estimated loss.
select_m_oracle <- function(X, S, Sigma, nameEstimator, t, centeredCov, n, p,
                            c_n, optimizationControls, m_max, epsilon,
                            criterion, verbose, mpfr, precBits, call)
{
  Ip = diag(nrow = p)
  
  if (nameEstimator == "Moore-Penrose") {
    iS_MP = as.matrix(Moore_Penrose(X = X, centeredCov = centeredCov))
    
    path = compute_oracle_hos_path(
      estimator_S = iS_MP, Sigma = Sigma, m_max = m_max, verbose = verbose,
      mpfr = mpfr, precBits = precBits)
    m = select_m_from_path(path, criterion = criterion, m_max = m_max,
                           epsilon = epsilon, call = call)
    selection = data.frame(
      m = path$m, loss_hat = path$loss_hat, rel_gain = path$rel_gain)
    
    return (list(m = m, t = NULL, selection = selection))
  }
  
  if (!(nameEstimator %in% c("ridge", "MPR"))) {
    stop(UniversalShrink_error_condition_base(
      message = paste0(
        "nameEstimator = '", nameEstimator, "' is not valid.",
        "It should be one of the following: 'Moore-Penrose', 'ridge', 'MPR'."),
      subclass = "InvalidArgumentError", call = call) )
  }
  
  if (!is.null(t)){
    grid = t
  } else if (!is.null(optimizationControls$grid)){
    grid = optimizationControls$grid
  } else {
    grid = grid_optimization_default(
      S = S, c_n = c_n, p = p, n = n, centeredCov = centeredCov,
      max_length = optimizationControls$max_length, verbose = verbose)
  }
  
  path_fun = function(t_){
    iS_ridge = solve(S + t_ * Ip)
    estimator_S = if (nameEstimator == "ridge") {
      iS_ridge
    } else {
      iS_ridge - t_ * iS_ridge %*% iS_ridge
    }
    
    compute_oracle_hos_path(
      estimator_S = estimator_S, Sigma = Sigma, m_max = m_max,
      verbose = verbose, mpfr = mpfr, precBits = precBits)
  }
  
  return (select_m_and_t(
    path_fun = path_fun, grid = grid, criterion = criterion, m_max = m_max,
    epsilon = epsilon, call = call))
}


compute_M_oracle <- function(estimator_S, Sigma, m, Ip, p, method_invM, 
                             verbose, mpfr, precBits) {
  hm = rep(NA, m + 1)
  s2 = rep(NA, 2 * m + 1)
  
  power_estimator_S_Sigma = Sigma / p
  power_estimator_S_Sigma2 = Sigma %*% Sigma / p
  for (j in 1:(m + 1)){
    hm[j] = tr(power_estimator_S_Sigma)
    
    power_estimator_S_Sigma = estimator_S %*% power_estimator_S_Sigma
  }
  
  for (j in 1:(2 * m + 1)){
    s2[j] = tr(power_estimator_S_Sigma2)
    
    power_estimator_S_Sigma2 = estimator_S %*% power_estimator_S_Sigma2
  }
  
  ## Fast generation of Hankel matrices
  id <- 1:(m+1) + rep(0:m, each = m + 1)
  
  M <- matrix(s2[id], nrow = m + 1)
  
  
  if (method_invM == "solve"){
    invM = solve(M)
    
  } else if (method_invM == "ginv"){
    if (!requireNamespace("MASS", quietly = TRUE)){
      stop(UniversalShrink_error_condition_base(
        message = paste0(
          "Package `MASS` must be installed to use `method_invM = \"ginv\"`."
        ),
        subclass = "MissingPackageError"
      ))
    }
    
    invM = MASS::ginv(M)
    
  } else if (method_invM == "recursive"){
    invM = compute_M_inverse(
      m = m,
      all_tr0 = 1 / s2[1],
      all_tr = s2[-1],
      verbose = verbose - 2,
      mpfr = mpfr,
      precBits = precBits
    )
    
  } else {
    stop(error_invalid_method_invM(method_invM))
  }
  
  alpha = invM %*% hm
  
  result = list(hm = hm, M = M, invM = invM, alpha = alpha, s2 = s2)
  
  return (result)
}

# Path of the oracle higher-order shrinkage estimators of orders 0, ..., m_max
# based on the estimator `estimator_S` (Moore-Penrose, ridge or MPR inverse),
# see `compute_hos_path()`. The oracle moments are computed with the true Sigma.
compute_oracle_hos_path <- function(estimator_S, Sigma, m_max, verbose = 0,
                                    mpfr = FALSE, precBits = 2^16)
{
  p = nrow(Sigma)
  
  if (m_max == 0){
    q1 = tr(Sigma) / p
    q2 = tr(Sigma %*% Sigma) / p
    return (compute_hos_path(
      hm = q1, all_tr = numeric(0), M00 = q2, L0 = 1 - q1^2 / q2,
      loss_direction = "decreasing"))
  }
  
  resultM = compute_M_oracle(
    estimator_S = estimator_S, Sigma = Sigma, m = m_max, Ip = diag(nrow = p),
    p = p, method_invM = "recursive", verbose = verbose - 1,
    mpfr = mpfr, precBits = precBits)
  
  return (hos_path_precision_from_M(
    resultM, verbose = verbose - 1, mpfr = mpfr, precBits = precBits))
}



loss_L2_ridge_oracle_higher_order_optimal <- function (
    S, t, Ip, p, m, Sigma, method_invM, verbose, mpfr, precBits)
{
  if (verbose > 0){
    cat("t = ", t)
    if (verbose > 1){
      cat("\n")
    } else {
      cat(", ")
    }
  }
  
  iS_ridge <- solve(S + t * Ip)
  
  loss = tryCatch({
    estimatedM = compute_M_oracle(
      estimator_S = iS_ridge, Sigma = Sigma, m = m, Ip = Ip, p = p,
      method_invM = method_invM,
      verbose = verbose - 1, mpfr = mpfr, precBits = precBits)
    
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



loss_L2_MPR_oracle_higher_order_optimal <- function (
    S, t, Ip, p, m, Sigma, method_invM, verbose, mpfr, precBits)
{
  if (verbose > 0){
    cat("t = ", t)
    if (verbose > 1){
      cat("\n")
    } else {
      cat(", ")
    }
  }
  
  iS_ridge <- solve(S + t * Ip)
  
  MPR_estimator <- iS_ridge - t * iS_ridge %*% iS_ridge
  
  loss = tryCatch({
    estimatedM = compute_M_oracle(
      estimator_S = MPR_estimator, Sigma = Sigma, m = m, Ip = Ip, p = p,
      method_invM = method_invM,
      verbose = verbose - 1, mpfr = mpfr, precBits = precBits)
    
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

