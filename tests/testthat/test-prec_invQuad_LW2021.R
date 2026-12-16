
make_invQuad_example <- function(p, n, seed = 1)
{
  set.seed(seed)
  # Design of Ledoit and Wolf (2015), Section 5.2
  Sigma = diag(rep(c(1, 3, 10), times = p * c(0.2, 0.4, 0.4)))
  X = matrix(rnorm(n * p), nrow = n, ncol = p) %*% sqrt(Sigma)
  return (list(X = X, Sigma = Sigma))
}


# Finite-sample optimal estimator for the Inverse Quadratic loss
# (Table 3 of Ledoit and Wolf (2021)): u_i' Sigma u_i / u_i' Sigma^2 u_i
prec_invQuad_finite_sample_oracle <- function(X, Sigma)
{
  U = eigen(cov(X), symmetric = TRUE)$vectors
  d = colSums(U * (Sigma %*% U)) / colSums(U * (Sigma %*% Sigma %*% U))
  return (U %*% (d * t(U)))
}


test_that("prec_invQuad_LW2021 is close to the finite-sample oracle", {
  for (config in list(c(p = 50, n = 100), c(p = 50, n = 25))) {
    p = config[["p"]]
    n = config[["n"]]
    ex = make_invQuad_example(p = p, n = n)

    estimate = prec_invQuad_LW2021(ex$X)

    expect_s3_class(estimate, "EstimatedPrecisionMatrix")
    expect_equal(dim(as.matrix(estimate)), c(p, p))
    expect_equal(as.matrix(estimate), t(as.matrix(estimate)))
    expect_true(all(estimate$d > 0))
    expect_length(estimate$tau, p)
    expect_true(estimate$optimization$convergence %in% c(0, 52))

    loss_invQuad = LossInverseFrobenius2(estimate, ex$Sigma)
    loss_oracle = LossInverseFrobenius2(
      prec_invQuad_finite_sample_oracle(ex$X, ex$Sigma), ex$Sigma)
    loss_inverse_NL = LossInverseFrobenius2(
      solve(as.matrix(cov_NLQuEST_LW_2015(ex$X))), ex$Sigma)

    expect_lt(loss_invQuad, 1.1 * loss_oracle)
    expect_lt(loss_invQuad, loss_inverse_NL)

    if (p < n) {
      loss_sample = LossInverseFrobenius2(solve(cov(ex$X)), ex$Sigma)
      expect_lt(loss_invQuad, loss_sample / 10)
    }
  }
})


test_that("prec_invQuad_LW2021 is rotation-equivariant and scale-equivariant", {
  ex = make_invQuad_example(p = 20, n = 40)
  set.seed(2)
  W = qr.Q(qr(matrix(rnorm(20 * 20), 20, 20)))
  
  # The oracle estimator is a deterministic function of the data and of Sigma,
  # so that equivariance holds up to rounding errors.
  oracle = prec_invQuad_oracle_LW2021(ex$X, Sigma = ex$Sigma)
  oracle_rotated = prec_invQuad_oracle_LW2021(
    ex$X %*% W, Sigma = t(W) %*% ex$Sigma %*% W)
  expect_equal(as.matrix(oracle_rotated), t(W) %*% as.matrix(oracle) %*% W,
               tolerance = 1e-8)
  oracle_scaled = prec_invQuad_oracle_LW2021(3 * ex$X, Sigma = 9 * ex$Sigma)
  expect_equal(as.matrix(oracle_scaled), as.matrix(oracle) / 9,
               tolerance = 1e-8)
  
  # The bona fide estimator relies on a numerical optimization, whose path
  # depends on rounding errors (and therefore on the platform). For such a
  # small p, it may stop at a slightly different near-optimum.
  estimate = prec_invQuad_LW2021(ex$X)
  estimate_scaled = prec_invQuad_LW2021(3 * ex$X)
  expect_equal(as.matrix(estimate_scaled), as.matrix(estimate) / 9,
               tolerance = 0.1)
})


test_that("prec_invQuad_LW2021 almost does not shrink when Sigma = identity", {
  set.seed(1)
  p = 50
  X = matrix(rnorm(100 * p), nrow = 100, ncol = p)

  estimate = prec_invQuad_LW2021(X)
  expect_equal(estimate$d, rep(1, p), tolerance = 0.1)
})


test_that("prec_invQuad_oracle_LW2021 is close to the finite-sample oracle", {
  for (config in list(c(p = 100, n = 200), c(p = 100, n = 50))) {
    ex = make_invQuad_example(p = config[["p"]], n = config[["n"]])
    
    oracle = prec_invQuad_oracle_LW2021(ex$X, Sigma = ex$Sigma)
    
    expect_s3_class(oracle, "EstimatedPrecisionMatrix")
    expect_equal(oracle$tau, sort(diag(ex$Sigma)))
    expect_true(all(oracle$d > 0))
    
    loss_oracle = LossInverseFrobenius2(oracle, ex$Sigma)
    loss_finite = LossInverseFrobenius2(
      prec_invQuad_finite_sample_oracle(ex$X, ex$Sigma), ex$Sigma)
    loss_bona_fide = LossInverseFrobenius2(prec_invQuad_LW2021(ex$X),
                                           ex$Sigma)
    
    expect_lt(loss_oracle, 1.05 * loss_finite)
    expect_lt(loss_oracle, 1.05 * loss_bona_fide)
  }
})


test_that("prec_invQuad_oracle_LW2021 does not shrink when Sigma = identity", {
  set.seed(1)
  p = 50
  X = matrix(rnorm(100 * p), nrow = 100, ncol = p)
  
  oracle = prec_invQuad_oracle_LW2021(X, Sigma = diag(p))
  expect_equal(oracle$d, rep(1, p))
  
  expect_error(prec_invQuad_oracle_LW2021(X, Sigma = diag(p + 1)),
               class = "InvalidArgumentError")
})


test_that("prec_invQuad_LW2021 works with quest_method = 'exact' and bounds = 'sample'", {
  ex = make_invQuad_example(p = 50, n = 100)
  lambda = eigen(cov(ex$X), symmetric = TRUE, only.values = TRUE)$values
  loss_oracle = LossInverseFrobenius2(
    prec_invQuad_finite_sample_oracle(ex$X, ex$Sigma), ex$Sigma)
  
  exact = prec_invQuad_LW2021(ex$X, quest_method = "exact")
  expect_equal(exact$quest_method, "exact")
  expect_lt(LossInverseFrobenius2(exact, ex$Sigma), 1.1 * loss_oracle)
  
  bounded = prec_invQuad_LW2021(ex$X, bounds = "sample")
  expect_equal(bounded$bounds, "sample")
  expect_true(all(bounded$tau >= min(lambda) * (1 - 1e-10)))
  expect_true(all(bounded$tau <= max(lambda) * (1 + 1e-10)))
  expect_lt(LossInverseFrobenius2(bounded, ex$Sigma), 1.1 * loss_oracle)
})
