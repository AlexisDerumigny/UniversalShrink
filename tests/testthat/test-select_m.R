make_path_example <- function(n = 30, p = 60, m_max = 4, seed = 1)
{
  set.seed(seed)
  X = matrix(rnorm(n * p), nrow = n, ncol = p)
  c_n = concentr_ratio(n = n, p = p, centeredCov = TRUE, verbose = 0)
  list(X = X, path = compute_cov_hos_path(S = cov(X), c_n = c_n, m_max = m_max))
}


test_that("compute_cov_hos_path agrees with the direct computation for each m", {
  ex = make_path_example(m_max = 4)
  path = ex$path
  
  expect_equal(path$m, 0:4)
  expect_equal(path$m_max_valid, 4L)
  
  for (m in 0:4){
    direct = cov_higher_order_shrinkage(ex$X, m = m, warn_large_m = FALSE)
    expect_equal(path$alpha[[m + 1]], as.numeric(direct$alpha),
                 tolerance = 1e-6)
  }
})


test_that("compute_cov_hos_path: estimated loss is nondecreasing and consistent", {
  path = make_path_example(m_max = 4)$path
  
  expect_true(all(diff(path$loss_hat) >= 0))
  expect_equal(path$rel_gain[-1],
               diff(path$loss_hat) / path$loss_hat[-length(path$loss_hat)])
  expect_true(is.na(path$rel_gain[1]))
  expect_equal(path$loss_hat[-1] - path$loss_hat[-5],
               (path$psi^2 * path$xi)[-1])
})


test_that("compute_cov_hos_path handles m_max = 0", {
  path = make_path_example(m_max = 0)$path
  
  expect_equal(path$m, 0L)
  expect_length(path$alpha, 1)
})


test_that("compute_cov_hos_path truncates at the first invalid xi", {
  # Few variables and large m_max: M_n(m) is singular / not positive definite
  path = make_path_example(n = 8, p = 4, m_max = 6)$path
  
  expect_lt(path$m_max_valid, 6L)
  expect_length(path$alpha, path$m_max_valid + 1)
  expect_true(all(path$xi[-1] > 0))
})
