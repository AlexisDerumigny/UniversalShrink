
#' Nonlinear shrinkage of the covariance matrix based on the QuEST function
#'
#' This function estimates the covariance matrix from a given data set using
#' the nonlinear shrinkage estimator of Ledoit and Wolf (2015), which is based
#' on the numerical inversion of the QuEST function. It works both in the case
#' \eqn{p < n} and in the case \eqn{p > n}.
#'
#' The estimator is of the form
#' \deqn{\hat{\boldsymbol{\Sigma}} = \sum_{i=1}^p \hat{d}_i
#' \mathbf{u}_i \mathbf{u}_i^\top,}
#' where \eqn{\mathbf{u}_1, \dots, \mathbf{u}_p} are the eigenvectors of the
#' sample covariance matrix \eqn{\mathbf{S}_n}, associated with the sample
#' eigenvalues \eqn{\lambda_1 \leq \dots \leq \lambda_p}, and
#' \deqn{\hat{d}_i = \left\{
#' \begin{array}{ll}
#' \dfrac{\lambda_i}{\left|1 - \frac{p}{n} - \frac{p}{n} \lambda_i
#' \breve{m}_{n,p}^{\hat{\tau}_n}(\lambda_i)\right|^2},
#' & \text{if } \lambda_i > 0, \\
#' \dfrac{1}{\left(\frac{p}{n} - 1\right)
#' \hat{\breve{m}}_{\underline{F}}(0)},
#' & \text{if } \lambda_i = 0.
#' \end{array}\right.}
#' Here, \eqn{\breve{m}_{n,p}^{\hat{\tau}_n}} is the Stieltjes transform of
#' the limiting distribution of the sample eigenvalues corresponding to the
#' estimated population eigenvalues \eqn{\hat{\tau}_n}, extended to the real
#' line, and \eqn{\hat{\breve{m}}_{\underline{F}}(0)} is the unique positive
#' solution \eqn{m} of
#' \deqn{m = \left[\frac{1}{n} \sum_{i=1}^p
#' \frac{\hat{\tau}_{n,i}}{1 + \hat{\tau}_{n,i} m}\right]^{-1}.}
#'
#' The population eigenvalues are estimated by
#' \deqn{\hat{\tau}_n = \arg\min_{\mathbf{t} \in [0, \infty)^p}
#' \frac{1}{p} \sum_{i=1}^p \left(q_{n,p}^i(\mathbf{t}) - \lambda_i\right)^2,}
#' where \eqn{Q_{n,p} = (q_{n,p}^1, \dots, q_{n,p}^p)} is the QuEST function
#' (see [QuEST()]). This minimization is performed by
#' \code{stats::\link[stats]{optim}} with the method \code{"L-BFGS-B"}, using
#' the analytical Jacobian of the QuEST function derived by Ledoit and Wolf
#' (2017).
#'
#' When \code{centeredCov = TRUE}, the effective sample size \eqn{n - 1} is
#' used instead of \eqn{n}.
#'
#' @template param-X
#'
#' @inheritParams cov_with_centering
#'
#' @param quest_method numerical method used to compute the QuEST function
#' during the estimation of the population eigenvalues: either
#' \code{"LW2017"} (default), the discretization of Ledoit and Wolf (2017),
#' or \code{"exact"}, which is more accurate but slower. See [QuEST()].
#'
#' @param bounds constraints on the estimated population eigenvalues
#' \eqn{\hat{\tau}_n}:
#' - \code{"none"} (default): they are only constrained to be positive, as
#'   in Ledoit and Wolf (2015).
#' - \code{"sample"}: they are constrained to lie between the smallest
#'   positive sample eigenvalue and the largest sample eigenvalue. This is an
#'   additional regularization, which is not part of the estimator of Ledoit
#'   and Wolf (2015), and which stabilizes the estimation of the smallest
#'   population eigenvalues.
#'
#' @param optim_control a list of control parameters passed to
#' \code{stats::\link[stats]{optim}} for the estimation of the population
#' eigenvalues. By default, \code{maxit = 1000}.
#'
#' @template returns-EstimatedCovarianceMatrix
#'
#' @details
#' The returned object also contains the components \code{tau} (the estimated
#' population eigenvalues \eqn{\hat{\tau}_n}, in increasing order),
#' \code{d} (the shrunk eigenvalues \eqn{\hat{d}_i}, corresponding to the
#' sample eigenvalues in increasing order) and \code{optimization} (details
#' about the convergence of the estimation of the population eigenvalues).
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
#' @seealso [QuEST()] for the QuEST function,
#' [cov_NLQuEST_oracle_LW_2015()] for the corresponding oracle estimator,
#' [cov_analytical_NL_shrinkage()] for the analytical nonlinear shrinkage
#' estimator of Ledoit and Wolf (2020).
#'
#' @examples
#' p = 50
#' Sigma = diag(seq(1, 10, length.out = p))
#' X <- MASS::mvrnorm(n = 100, mu = rep(0, p), Sigma = Sigma)
#' estimatedCov_sample = cov(X)
#' estimatedCov_QuEST = cov_NLQuEST_LW_2015(X)
#'
#' # We now compare the distance between the true covariance matrix and both
#' # estimators
#' LossFrobenius2(estimatedCov_sample, Sigma, type = "covariance")
#' LossFrobenius2(estimatedCov_QuEST, Sigma)
#'
#' # Estimated population eigenvalues
#' plot(estimatedCov_QuEST$tau, diag(Sigma),
#'      xlab = "Estimated eigenvalues", ylab = "True eigenvalues")
#' abline(a = 0, b = 1)
#'
#' @export
cov_NLQuEST_LW_2015 <- function(X, centeredCov = TRUE,
                                quest_method = c("LW2017", "exact"),
                                bounds = c("none", "sample"),
                                optim_control = list(), verbose = 0)
{
  call_ = match.call()
  quest_method = match.arg(quest_method)
  bounds = match.arg(bounds)
  n = nrow(X)
  p = ncol(X)
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov,
                       verbose = verbose)
  n_eff = p / c_n

  sample_eigen = quest_sample_eigen(X = X, centeredCov = centeredCov,
                                    n_eff = n_eff)

  estimation = estimate_eigenvalues_QuEST(
    lambda = sample_eigen$lambda, n = n_eff, quest_method = quest_method,
    bounds = bounds, optim_control = optim_control, verbose = verbose)

  d = quest_nonlinear_shrinkage(lambda = sample_eigen$lambda,
                                t = estimation$tau, n = n_eff)

  U = sample_eigen$vectors
  estimatedSigma = U %*% (d * t(U))

  result = new_estimated_covariance_matrix(
    estimate = estimatedSigma,
    n = n,
    p = p,
    centeredCov = centeredCov,
    method = "Nonlinear shrinkage based on the QuEST function (LW 2015)",
    call = call_,
    tau = estimation$tau,
    d = d,
    quest_method = quest_method,
    bounds = bounds,
    optimization = estimation[c("initial_value", "objective", "convergence",
                                "message", "counts")]
  )

  return (result)
}


#' Eigendecomposition of the sample covariance matrix for QuEST
#'
#' The eigenvalues are sorted in increasing order. When p > n_eff, the
#' p - n_eff smallest eigenvalues are set to exactly zero.
#'
#' @return a list with components `lambda` (sample eigenvalues in increasing
#' order) and `vectors` (the corresponding eigenvectors, in columns).
#'
#' @noRd
quest_sample_eigen <- function(X, centeredCov, n_eff)
{
  p = ncol(X)
  S = cov_with_centering(X = X, centeredCov = centeredCov)
  eig = eigen(S, symmetric = TRUE)

  lambda = rev(eig$values)
  vectors = eig$vectors[, p:1, drop = FALSE]

  n_zero = max(0, p - round(n_eff))
  lambda[seq_len(n_zero)] = 0

  return (list(lambda = lambda, vectors = vectors))
}


#' Oracle nonlinear shrinkage of the covariance matrix based on the QuEST
#' function
#'
#' This function computes the (infeasible) oracle nonlinear shrinkage
#' estimator of the covariance matrix of Ledoit and Wolf (2015, Eq. (3.7)),
#' which uses the true population eigenvalues instead of their estimates.
#'
#' The estimator is of the form
#' \deqn{\mathbf{S}^{or}_n = \sum_{i=1}^p d^{or}_i
#' \mathbf{u}_i \mathbf{u}_i^\top,}
#' where \eqn{\mathbf{u}_1, \dots, \mathbf{u}_p} are the eigenvectors of the
#' sample covariance matrix \eqn{\mathbf{S}_n}, associated with the sample
#' eigenvalues \eqn{\lambda_1 \leq \dots \leq \lambda_p}, and
#' \deqn{d^{or}_i = \left\{
#' \begin{array}{ll}
#' \dfrac{\lambda_i}{\left|1 - c - c \lambda_i
#' \breve{m}_{F}(\lambda_i)\right|^2},
#' & \text{if } \lambda_i > 0, \\
#' \dfrac{1}{(c - 1) \breve{m}_{\underline{F}}(0)},
#' & \text{if } \lambda_i = 0 \text{ and } c > 1,
#' \end{array}\right.}
#' with \eqn{c = p/n}. Here, \eqn{\breve{m}_{F}} is the Stieltjes transform
#' (extended to the real line) of the limiting distribution \eqn{F} of the
#' sample eigenvalues, computed from the eigenvalues of the true covariance
#' matrix \eqn{\boldsymbol{\Sigma}} by the numerical method of Ledoit and Wolf
#' (2017).
#'
#' This oracle is an asymptotic approximation of the finite-sample optimal
#' estimator \eqn{\sum_{i=1}^p (\mathbf{u}_i^\top \boldsymbol{\Sigma}
#' \mathbf{u}_i) \mathbf{u}_i \mathbf{u}_i^\top}, which is computed by
#' [cov_NL_oracle()].
#'
#' @template param-X
#' @param Sigma true covariance matrix.
#'
#' @inheritParams cov_with_centering
#'
#' @template returns-EstimatedCovarianceMatrix
#'
#' @details
#' The returned object also contains the components \code{tau} (the eigenvalues of
#' \code{Sigma}, in increasing order) and \code{d} (the shrunk eigenvalues
#' \eqn{d^{or}_i}, corresponding to the sample eigenvalues in increasing
#' order).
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
#' @seealso [cov_NLQuEST_LW_2015()] for the corresponding bona fide
#' estimator, [cov_NL_oracle()] for the finite-sample oracle estimator.
#'
#' @examples
#' p = 50
#' Sigma = diag(seq(1, 10, length.out = p))
#' X <- MASS::mvrnorm(n = 100, mu = rep(0, p), Sigma = Sigma)
#' estimatedCov_oracle = cov_NLQuEST_oracle_LW_2015(X, Sigma = Sigma)
#' estimatedCov_QuEST = cov_NLQuEST_LW_2015(X)
#'
#' LossFrobenius2(estimatedCov_oracle, Sigma)
#' LossFrobenius2(estimatedCov_QuEST, Sigma)
#'
#' @export
cov_NLQuEST_oracle_LW_2015 <- function(X, Sigma, centeredCov = TRUE,
                                       verbose = 0)
{
  call_ = match.call()
  n = nrow(X)
  p = ncol(X)
  
  if (!is.matrix(Sigma) || !all(dim(Sigma) == c(p, p))) {
    stop(UniversalShrink_error_condition_base(
      message = paste0("`Sigma` must be a matrix of size p * p, where p = ",
                       p, " is the number of columns of `X`."),
      subclass = "InvalidArgumentError",
      argument = "Sigma"))
  }
  
  c_n = concentr_ratio(n = n, p = p, centeredCov = centeredCov,
                       verbose = verbose)
  n_eff = p / c_n
  
  sample_eigen = quest_sample_eigen(X = X, centeredCov = centeredCov,
                                    n_eff = n_eff)
  
  tau = sort(eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values)
  
  d = quest_nonlinear_shrinkage(lambda = sample_eigen$lambda, t = tau,
                                n = n_eff)
  
  U = sample_eigen$vectors
  estimatedSigma = U %*% (d * t(U))
  
  result = new_estimated_covariance_matrix(
    estimate = estimatedSigma,
    n = n,
    p = p,
    centeredCov = centeredCov,
    method = "Oracle nonlinear shrinkage based on the QuEST function (LW 2015)",
    call = call_,
    tau = tau,
    d = d
  )
  
  return (result)
}
