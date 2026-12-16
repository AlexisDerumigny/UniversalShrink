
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
  set.seed(2)
  W = qr.Q(qr(matrix(rnorm(20 * 20), 20, 20)))
  
  # The oracle estimator is a deterministic function of the data and of Sigma,
  # so that equivariance holds up to rounding errors.
  oracle = cov_NLQuEST_oracle_LW_2015(ex$X, Sigma = ex$Sigma)
  oracle_rotated = cov_NLQuEST_oracle_LW_2015(
    ex$X %*% W, Sigma = t(W) %*% ex$Sigma %*% W)
  expect_equal(as.matrix(oracle_rotated), t(W) %*% as.matrix(oracle) %*% W,
               tolerance = 1e-8)
  oracle_scaled = cov_NLQuEST_oracle_LW_2015(3 * ex$X, Sigma = 9 * ex$Sigma)
  expect_equal(as.matrix(oracle_scaled), 9 * as.matrix(oracle),
               tolerance = 1e-8)
  
  # The bona fide estimator relies on a numerical optimization, whose path
  # depends on rounding errors (and therefore on the platform). For such a
  # small p, it may stop at a slightly different near-optimum.
  estimate = cov_NLQuEST_LW_2015(ex$X)
  estimate_rotated = cov_NLQuEST_LW_2015(ex$X %*% W)
  expect_equal(as.matrix(estimate_rotated),
               t(W) %*% as.matrix(estimate) %*% W, tolerance = 0.1)
  estimate_scaled = cov_NLQuEST_LW_2015(3 * ex$X)
  expect_equal(as.matrix(estimate_scaled), 9 * as.matrix(estimate),
               tolerance = 0.1)
})


test_that("cov_NLQuEST_LW_2015 uses the effective sample size", {
  ex = make_QuEST_example(p = 20, n = 30)

  centered = cov_NLQuEST_LW_2015(ex$X, centeredCov = TRUE)
  noncentered = cov_NLQuEST_LW_2015(ex$X, centeredCov = FALSE)

  expect_true(centered$centeredCov)
  expect_false(noncentered$centeredCov)
  expect_false(isTRUE(all.equal(as.matrix(centered), as.matrix(noncentered))))
})


test_that("cov_NLQuEST_oracle_LW_2015 is close to the finite-sample oracle", {
  for (config in list(c(p = 100, n = 200), c(p = 100, n = 50))) {
    ex = make_QuEST_example(p = config[["p"]], n = config[["n"]])
    
    oracle = cov_NLQuEST_oracle_LW_2015(ex$X, Sigma = ex$Sigma)
    
    expect_s3_class(oracle, "EstimatedCovarianceMatrix")
    expect_equal(oracle$tau, sort(diag(ex$Sigma)))
    expect_true(all(oracle$d > 0))
    
    loss_sample = LossFrobenius2(cov(ex$X), ex$Sigma, type = "covariance")
    loss_oracle = LossFrobenius2(oracle, ex$Sigma)
    loss_finite = LossFrobenius2(cov_NL_oracle(ex$X, Sigma = ex$Sigma),
                                 ex$Sigma)
    
    expect_lt(loss_oracle, loss_sample / 2)
    expect_lt(loss_oracle, 1.2 * loss_finite)
  }
})


test_that("cov_NLQuEST_oracle_LW_2015 does not shrink when Sigma = identity", {
  set.seed(1)
  p = 50
  X = matrix(rnorm(100 * p), nrow = 100, ncol = p)
  
  oracle = cov_NLQuEST_oracle_LW_2015(X, Sigma = diag(p))
  
  # The sample eigenvalues lie close to the Marchenko-Pastur support, where
  # the oracle shrinkage is equal to 1
  expect_equal(oracle$d, rep(1, p), tolerance = 0.1)
  
  expect_error(cov_NLQuEST_oracle_LW_2015(X, Sigma = diag(p + 1)),
               class = "InvalidArgumentError")
})


test_that("cov_NLQuEST_LW_2015 works with quest_method = 'exact'", {
  for (config in list(c(p = 50, n = 100), c(p = 50, n = 25))) {
    ex = make_QuEST_example(p = config[["p"]], n = config[["n"]])
    
    exact = cov_NLQuEST_LW_2015(ex$X, quest_method = "exact")
    LW2017 = cov_NLQuEST_LW_2015(ex$X)
    
    expect_equal(exact$quest_method, "exact")
    expect_equal(LW2017$quest_method, "LW2017")
    expect_true(exact$optimization$convergence %in% c(0, 52))
    
    loss_sample = LossFrobenius2(cov(ex$X), ex$Sigma, type = "covariance")
    loss_exact = LossFrobenius2(exact, ex$Sigma)
    loss_LW2017 = LossFrobenius2(LW2017, ex$Sigma)
    expect_lt(loss_exact, loss_sample / 2)
    expect_equal(loss_exact, loss_LW2017, tolerance = 0.1)
  }
})


test_that("cov_NLQuEST_LW_2015(bounds = 'sample') keeps tau between the sample eigenvalues", {
  for (config in list(c(p = 50, n = 100), c(p = 50, n = 25))) {
    ex = make_QuEST_example(p = config[["p"]], n = config[["n"]])
    lambda = eigen(cov(ex$X), symmetric = TRUE, only.values = TRUE)$values
    lambda_min = min(lambda[seq_len(min(config[["p"]], config[["n"]] - 1))])
    
    estimate = cov_NLQuEST_LW_2015(ex$X, bounds = "sample")
    
    expect_equal(estimate$bounds, "sample")
    expect_true(all(estimate$tau >= lambda_min * (1 - 1e-10)))
    expect_true(all(estimate$tau <= max(lambda) * (1 + 1e-10)))
    
    loss_sample = LossFrobenius2(cov(ex$X), ex$Sigma, type = "covariance")
    expect_lt(LossFrobenius2(estimate, ex$Sigma), loss_sample / 2)
  }
  
  expect_equal(cov_NLQuEST_LW_2015(ex$X)$bounds, "none")
})
