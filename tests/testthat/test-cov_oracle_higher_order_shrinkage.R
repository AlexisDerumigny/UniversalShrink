make_cov_oracle_example <- function()
{
  set.seed(1)
  p = 60
  n = 30
  Sigma = diag(seq(1, 0.02, length.out = p))
  X = matrix(rnorm(n * p), nrow = n, ncol = p) %*% sqrt(Sigma)
  list(X = X, Sigma = Sigma)
}


test_that("compute_cov_oracle_hos_path agrees with the fixed-m oracle estimators", {
  ex = make_cov_oracle_example()
  path = compute_cov_oracle_hos_path(S = cov(ex$X), Sigma = ex$Sigma, m_max = 4)
  
  expect_equal(path$m_max_valid, 4L)
  expect_true(all(diff(path$loss_hat) >= 0))
  
  for (m in 0:4){
    fixed = cov_oracle_higher_order_shrinkage(
      ex$X, m = m, Sigma = ex$Sigma, warn_large_m = FALSE)
    expect_equal(path$alpha[[m + 1]], as.numeric(fixed$alpha),
                 tolerance = 1e-6, info = paste("m =", m))
    # Mathematically equal, but not computed in the same way
    expect_equal(path$loss_hat[m + 1], sum(fixed$hm * fixed$alpha),
                 tolerance = 1e-6, info = paste("m =", m))
  }
})


test_that("cov_oracle_higher_order_shrinkage(m = 'auto') selects m", {
  ex = make_cov_oracle_example()
  
  auto = cov_oracle_higher_order_shrinkage(
    ex$X, Sigma = ex$Sigma, m = "auto", m_max = 4, epsilon = 0.001,
    warn_large_m = FALSE)
  
  expect_equal(auto$selection$m, 0:4)
  first_below = which(auto$selection$rel_gain < 0.001)[1]
  expect_equal(auto$m, first_below - 2L)
  
  fixed = cov_oracle_higher_order_shrinkage(
    ex$X, m = auto$m, Sigma = ex$Sigma, warn_large_m = FALSE)
  expect_equal(as.matrix(auto), as.matrix(fixed))
  
  # m = 'auto' is the default
  default = suppressWarnings(cov_oracle_higher_order_shrinkage(
    ex$X, Sigma = ex$Sigma, warn_large_m = FALSE))
  expect_equal(max(default$selection$m), 5)
})


test_that("cov_oracle_higher_order_shrinkage(m = 'auto') can select m = 0 or reach m_max", {
  ex = make_cov_oracle_example()
  
  res0 = cov_oracle_higher_order_shrinkage(
    ex$X, Sigma = ex$Sigma, epsilon = 100, warn_large_m = FALSE)
  expect_equal(res0$m, 0L)
  expect_equal(as.matrix(res0),
               as.matrix(cov_oracle_higher_order_shrinkage(
                 ex$X, m = 0, Sigma = ex$Sigma)))
  
  expect_warning(
    resmax <- cov_oracle_higher_order_shrinkage(
      ex$X, Sigma = ex$Sigma, m_max = 2, epsilon = 1e-12,
      warn_large_m = FALSE),
    class = "MaxOrderReached_Warning")
  expect_equal(resmax$m, 2L)
})
