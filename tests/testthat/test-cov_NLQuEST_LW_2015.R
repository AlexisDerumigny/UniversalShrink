
make_QuEST_example <- function(p, n, seed = 1)
{
  set.seed(seed)
  # Design of Ledoit and Wolf (2015), Section 5.2
  Sigma = diag(rep(c(1, 3, 10), times = p * c(0.2, 0.4, 0.4)))
  X = matrix(rnorm(n * p), nrow = n, ncol = p) %*% sqrt(Sigma)
  return (list(X = X, Sigma = Sigma))
}


test_that("cov_NLQuEST_LW_2015 works better than the sample covariance", {
  for (config in list(c(p = 50, n = 100), c(p = 50, n = 25))) {
    ex = make_QuEST_example(p = config[["p"]], n = config[["n"]])

    estimate = cov_NLQuEST_LW_2015(ex$X)

    expect_s3_class(estimate, "EstimatedCovarianceMatrix")
    expect_equal(dim(as.matrix(estimate)), c(50, 50))
    expect_equal(as.matrix(estimate), t(as.matrix(estimate)))
    expect_true(all(estimate$d > 0))
    expect_length(estimate$tau, 50)
    expect_true(estimate$optimization$convergence %in% c(0, 52))

    loss_sample = LossFrobenius2(cov(ex$X), ex$Sigma, type = "covariance")
    loss_QuEST = LossFrobenius2(estimate, ex$Sigma)
    expect_lt(loss_QuEST, loss_sample / 2)

    loss_sampleE = LossEuclideanEigenvalues2(cov(ex$X), ex$Sigma,
                                             type = "covariance")
    loss_QuESTE = LossEuclideanEigenvalues2(estimate, ex$Sigma)
    expect_lt(loss_QuESTE, loss_sampleE)
  }
})


test_that("cov_NLQuEST_LW_2015 is rotation-equivariant and scale-equivariant", {
  ex = make_QuEST_example(p = 20, n = 40)
  estimate = cov_NLQuEST_LW_2015(ex$X)

  set.seed(2)
  W = qr.Q(qr(matrix(rnorm(20 * 20), 20, 20)))
  estimate_rotated = cov_NLQuEST_LW_2015(ex$X %*% W)
  # Up to the precision of the numerical optimization
  expect_equal(as.matrix(estimate_rotated),
               t(W) %*% as.matrix(estimate) %*% W, tolerance = 1e-2)

  estimate_scaled = cov_NLQuEST_LW_2015(3 * ex$X)
  expect_equal(as.matrix(estimate_scaled), 9 * as.matrix(estimate),
               tolerance = 1e-2)
})


test_that("cov_NLQuEST_LW_2015 uses the effective sample size", {
  ex = make_QuEST_example(p = 20, n = 30)

  centered = cov_NLQuEST_LW_2015(ex$X, centeredCov = TRUE)
  noncentered = cov_NLQuEST_LW_2015(ex$X, centeredCov = FALSE)

  expect_true(centered$centeredCov)
  expect_false(noncentered$centeredCov)
  expect_false(isTRUE(all.equal(as.matrix(centered), as.matrix(noncentered))))
})
