
#' Nonlinear shrinkage of the precision matrix for the Inverse Quadratic loss
#'
#' This function estimates the precision matrix from a given data set using
#' the nonlinear shrinkage estimator of Ledoit and Wolf (2021) that is
#' asymptotically optimal with respect to the Inverse Quadratic loss
#' \deqn{\mathcal{L}^{QINV}(\hat{\boldsymbol{\Omega}}, \boldsymbol{\Sigma}) =
#' \frac{1}{p} \left\| \hat{\boldsymbol{\Omega}} \boldsymbol{\Sigma}
#' - \mathbf{I}_p \right\|_F^2,}
#' which can be computed with [LossInverseFrobenius2()]. It works both in the
#' case \eqn{p < n} and in the case \eqn{p > n}.
#'
#' The estimator is of the form
#' \deqn{\hat{\boldsymbol{\Omega}} = \sum_{i=1}^p
#' \frac{1}{\hat{\varphi}(\lambda_i)} \mathbf{u}_i \mathbf{u}_i^\top,
#' \quad
#' \hat{\varphi}(\lambda_i) = \frac{\sum_{j=1}^p \hat{\tau}_j^2 \,
#' \hat{\theta}(\lambda_i, \hat{\tau}_j)}{\sum_{j=1}^p \hat{\tau}_j \,
#' \hat{\theta}(\lambda_i, \hat{\tau}_j)},}
#' where \eqn{\mathbf{u}_1, \dots, \mathbf{u}_p} are the eigenvectors of the
#' sample covariance matrix \eqn{\mathbf{S}_n}, associated with the sample
#' eigenvalues \eqn{\lambda_1 \leq \dots \leq \lambda_p}, and
#' \eqn{\hat{\tau}_1, \dots, \hat{\tau}_p} are the population eigenvalues
#' estimated by numerical inversion of the QuEST function (see [QuEST()] and
#' [cov_NLQuEST_LW_2015()]). This is the finite-sample optimal formula
#' \eqn{\mathbf{u}_i^\top \boldsymbol{\Sigma}^2 \mathbf{u}_i /
#' \mathbf{u}_i^\top \boldsymbol{\Sigma} \mathbf{u}_i} (Table 3 of Ledoit
#' and Wolf, 2021), in which the squared dot products
#' \eqn{p (\mathbf{u}_i^\top \mathbf{v}_j)^2} between sample and population
#' eigenvectors are replaced by their estimator
#' \deqn{\hat{\theta}(\lambda_i, \hat{\tau}_j) =
#' \frac{\frac{p}{n} \lambda_i \hat{\tau}_j}{\left|\hat{\tau}_j
#' \left[1 - \frac{p}{n} - \frac{p}{n} \lambda_i
#' \breve{m}_{n,p}^{\hat{\tau}}(\lambda_i)\right] - \lambda_i\right|^2}}
#' if \eqn{\lambda_i > 0}, and
#' \deqn{\hat{\theta}(0, \hat{\tau}_j) = \frac{1}{\left(1 - \frac{n}{p}\right)
#' \left[1 + \hat{\breve{m}}_{\underline{F}}(0) \hat{\tau}_j\right]}}
#' for the \eqn{p - n} null sample eigenvalues when \eqn{p > n}.
#' Here, \eqn{\breve{m}_{n,p}^{\hat{\tau}}} is the Stieltjes transform of
#' the limiting distribution of the sample eigenvalues corresponding to
#' \eqn{\hat{\tau}}, extended to the real line, and
#' \eqn{\hat{\breve{m}}_{\underline{F}}(0)} is defined in
#' [cov_NLQuEST_LW_2015()].
#'
#' When \code{centeredCov = TRUE}, the effective sample size \eqn{n - 1} is
#' used instead of \eqn{n}.
#'
#' @template param-X
#'
#' @inheritParams cov_NLQuEST_LW_2015
#'
#' @template returns-EstimatedPrecisionMatrix
#'
#' @details
#' The returned object also contains the components \code{quest_method} and
#' \code{bounds}, \code{tau} (the
#' estimated population eigenvalues \eqn{\hat{\tau}}, in increasing order),
#' \code{d} (the eigenvalues \eqn{1 / \hat{\varphi}(\lambda_i)} of the
#' estimated precision matrix, corresponding to the sample eigenvalues in
#' increasing order) and \code{optimization} (details about the convergence
#' of the estimation of the population eigenvalues).
#'
#' @references
#' Ledoit, O., & Wolf, M. (2021).
#' Shrinkage estimation of large covariance matrices: Keep it simple,
#' statistician?
#' Journal of Multivariate Analysis, 186, 104796.
#' \doi{10.1016/j.jmva.2021.104796}
#'
#' Ledoit, O., & Wolf, M. (2015).
#' Spectrum estimation: A unified framework for covariance matrix estimation
#' and PCA in large dimensions.
#' Journal of Multivariate Analysis, 139, 360-384.
#' \doi{10.1016/j.jmva.2015.04.006}
#'
#' @seealso [prec_invQuad_oracle_LW2021()] for the corresponding oracle
#' estimator, [cov_NLQuEST_LW_2015()] for the nonlinear shrinkage estimator
#' of the covariance matrix with respect to the Frobenius loss.
#'
#' @examples
#' p = 50
#' Sigma = diag(seq(1, 10, length.out = p))
#' X <- MASS::mvrnorm(n = 100, mu = rep(0, p), Sigma = Sigma)
#' estimatedPrec_sample = solve(cov(X))
#' estimatedPrec_invQuad = prec_invQuad_LW2021(X)
#'
#' # We now compare the Inverse Quadratic loss of both estimators
#' LossInverseFrobenius2(estimatedPrec_sample, Sigma)
#' LossInverseFrobenius2(estimatedPrec_invQuad, Sigma)
#'
#' @export
prec_invQuad_LW2021 <- function(X, centeredCov = TRUE,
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

  phi = quest_shrinkage_LW2021(lambda = sample_eigen$lambda,
                               t = estimation$tau, n = n_eff,
                               type = "invQuad")
  d = 1 / phi

  U = sample_eigen$vectors
  estimatedPrecision = U %*% (d * t(U))

  result = new_estimated_precision_matrix(
    estimate = estimatedPrecision,
    n = n,
    p = p,
    centeredCov = centeredCov,
    method = "Nonlinear shrinkage for the Inverse Quadratic loss (LW 2021)",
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


#' Oracle nonlinear shrinkage of the precision matrix for the Inverse
#' Quadratic loss
#'
#' This function computes the (infeasible) oracle version of
#' [prec_invQuad_LW2021()], in which the estimated population eigenvalues
#' \eqn{\hat{\tau}} are replaced by the true eigenvalues of \code{Sigma}:
#' \deqn{\boldsymbol{\Omega}^{or} = \sum_{i=1}^p
#' \frac{\sum_{j=1}^p \tau_j \, \hat{\theta}(\lambda_i, \tau_j)}
#' {\sum_{j=1}^p \tau_j^2 \, \hat{\theta}(\lambda_i, \tau_j)}
#' \mathbf{u}_i \mathbf{u}_i^\top,}
#' where \eqn{\hat{\theta}} is the estimator of the squared dot product of
#' sample and population eigenvectors given in [prec_invQuad_LW2021()].
#'
#' This oracle is an asymptotic approximation of the finite-sample optimal
#' estimator \eqn{\sum_{i=1}^p (\mathbf{u}_i^\top \boldsymbol{\Sigma}
#' \mathbf{u}_i / \mathbf{u}_i^\top \boldsymbol{\Sigma}^2 \mathbf{u}_i)
#' \mathbf{u}_i \mathbf{u}_i^\top} for the Inverse Quadratic loss.
#'
#' @template param-X
#' @param Sigma true covariance matrix.
#'
#' @inheritParams cov_with_centering
#'
#' @template returns-EstimatedPrecisionMatrix
#'
#' @details
#' The returned object also contains the components \code{tau} (the
#' eigenvalues of \code{Sigma}, in increasing order) and \code{d} (the
#' eigenvalues of the oracle precision matrix, corresponding to the sample
#' eigenvalues in increasing order).
#'
#' @references
#' Ledoit, O., & Wolf, M. (2021).
#' Shrinkage estimation of large covariance matrices: Keep it simple,
#' statistician?
#' Journal of Multivariate Analysis, 186, 104796.
#' \doi{10.1016/j.jmva.2021.104796}
#'
#' @seealso [prec_invQuad_LW2021()] for the corresponding bona fide
#' estimator.
#'
#' @examples
#' p = 50
#' Sigma = diag(seq(1, 10, length.out = p))
#' X <- MASS::mvrnorm(n = 100, mu = rep(0, p), Sigma = Sigma)
#' estimatedPrec_oracle = prec_invQuad_oracle_LW2021(X, Sigma = Sigma)
#' estimatedPrec_invQuad = prec_invQuad_LW2021(X)
#'
#' LossInverseFrobenius2(estimatedPrec_oracle, Sigma)
#' LossInverseFrobenius2(estimatedPrec_invQuad, Sigma)
#'
#' @export
prec_invQuad_oracle_LW2021 <- function(X, Sigma, centeredCov = TRUE,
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
  
  phi = quest_shrinkage_LW2021(lambda = sample_eigen$lambda, t = tau,
                               n = n_eff, type = "invQuad")
  d = 1 / phi
  
  U = sample_eigen$vectors
  estimatedPrecision = U %*% (d * t(U))
  
  result = new_estimated_precision_matrix(
    estimate = estimatedPrecision,
    n = n,
    p = p,
    centeredCov = centeredCov,
    method = paste0("Oracle nonlinear shrinkage for the Inverse Quadratic ",
                    "loss (LW 2021)"),
    call = call_,
    tau = tau,
    d = d
  )
  
  return (result)
}
