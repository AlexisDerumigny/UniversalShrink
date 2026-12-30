


#' Computing the inverse of the matrix M
#' 
#' @param all_tr they should be computed differently for covariance matrix
#' estimation and for precision matrix estimation.
#' It is a vector of size at least 2m
#' @param return_path if `FALSE` (default), only the inverse of M(m) is
#' returned. If `TRUE`, a list is returned, containing in addition the
#' intermediate quantities of the recursion, for k = 1, ..., m:
#' `xi[k]` (the Schur complement xi_k = |M(k)| / |M(k-1)|) and
#' `corr[[k]]` (the vector M(k-1)^{-1} tilde(m)(k-1), of size k).
#' These are returned as plain numeric objects, even if `mpfr = TRUE`.
#' 
#' @noRd
compute_M_inverse <- function(m, all_tr0, all_tr, verbose = 0, mpfr, precBits,
                              return_path = FALSE){
  
  if (mpfr) {
    all_tr0 = Rmpfr::mpfr(all_tr0, precBits = precBits)
    all_tr  = Rmpfr::mpfr(all_tr , precBits = precBits)
    old_invM = methods::new("mpfrMatrix", all_tr0, Dim = c(1L, 1L))
    
    zero = Rmpfr::mpfr(0, precBits = precBits)
  } else {
    old_invM = matrix(all_tr0, ncol = 1, nrow = 1)
  }
  xi_path = rep(NA_real_, m)
  corr_path = vector("list", m)
  
  for (m_ in 1:m){
    if (mpfr) {
      invM = methods::new("mpfrMatrix",
                          rep(zero, (m_ + 1)^2), Dim = c(m_ + 1L, m_ + 1L))
      
      m_tilde = methods::new("mpfrMatrix",
                             all_tr[m_:(2 * m_ - 1)], Dim = c(m_, 1L))
    } else {
      
      invM = matrix(ncol = m_ + 1, nrow = m_ + 1)
      
      m_tilde = matrix(all_tr[m_:(2 * m_ - 1)], ncol = 1)
    }
    
    # Transposed version:
    m_tilde_t = t(m_tilde)
    
    vector_correction_term = old_invM %*% m_tilde
    
    xi_n_m = all_tr[2 * m_] - m_tilde_t %*% vector_correction_term
    xi_n_m = as.numeric(xi_n_m)
    
    if (return_path){
      xi_path[m_] = xi_n_m
      corr_path[[m_]] = as.numeric(vector_correction_term)
    }
    
    corr_term = vector_correction_term %*% t(vector_correction_term) / xi_n_m
    
    invM[1:m_, 1:m_] = old_invM + corr_term
    invM[1:m_, m_+1] = - vector_correction_term / xi_n_m
    invM[m_+1, 1:m_] = - t(vector_correction_term) / xi_n_m
    invM[m_+1, m_+1] = 1 / xi_n_m
    
    old_invM = invM
    if (verbose > 0){
      cat("m =", m_, "M^{-1} =\n")
      print(invM)
    }
  }
  
  if (return_path){
    return (list(invM = invM, xi = xi_path, corr = corr_path))
  }
  
  return (invM)
}


check_large_m <- function(warn, p, m, call = NULL)
{
  if (length(m) != 1 || !is.finite(m) || m < 0 || (m != round(m))) {
    stop(UniversalShrink_error_condition_base(
      message = paste0("m must be a non-negative integer, but we see: m = ", 
                       utils::capture.output(dput(m))),
      subclass = "InvalidArgumentError",
      call = call
    ) )
  }
  
  if (!warn){
    return (invisible(NULL))
  }
  
  if (m >= p / 2){
    warning(UniversalShrink_warning_condition_base(
      message = paste0(
        "m is too large compared to p. Therefore the mathematical (asymptotic) ",
        "validity of the estimator may not hold. Here we see m = ", m,
        ", p = ", p),
      subclass = "TooLarge_m_Warning",
      call = call
    ) )
  }
  
  return (invisible(NULL))
}


error_invalid_method_invM <- function(
    method_invM,
    call = sys.call(-1) )
{
  choices = c("recursive", "solve", "ginv")
  
  return ( UniversalShrink_error_condition_base(
    message = paste0(
      "`method_invM` must be one of ", 
      paste0("'", choices, "'", collapse = ", "),
      ". Received: '", method_invM, "'."
    ),
    subclass = "InvalidArgumentError",
    call = call,
    argument = "method_invM",
    value = method_invM,
    choices = choices
  ) )
}


# Helper for computation of the higher-order shrinkage estimator
# of the precision matrix. This is the same for Moore-Penrose, ridge,
# and Moore-Penrose-Ridge (MPR).
precision_higher_order_m0 <- function(X, centeredCov, method, call, 
                                      verbose = 0, ...)
{
  n = nrow(X)
  p = ncol(X)
  
  c_n = concentr_ratio(n = n, p = p, 
                       centeredCov = centeredCov, verbose = verbose)
  
  S = cov_with_centering(X = X, centeredCov = centeredCov)
  
  q1 = tr(S) / p
  q2 = tr(S %*% S) / p - c_n * q1^2
  
  alpha = q1 / q2
  
  M = matrix(q2, nrow = 1L, ncol = 1L)
  invM = matrix(1 / q2, nrow = 1L, ncol = 1L)
  hm = q1
  
  estimated_precision_matrix = alpha * diag(nrow = p)
  
  result = new_estimated_precision_matrix(
    estimate = estimated_precision_matrix,
    n = n,
    p = p,
    centeredCov = centeredCov,
    method = method,
    call = call,
    M = M,
    invM = invM,
    hm = hm,
    alpha = alpha,
    m = 0L,
    ...
  )
  
  return (result)
}


