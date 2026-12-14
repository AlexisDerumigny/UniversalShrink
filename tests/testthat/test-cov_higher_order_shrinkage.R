make_X <- function(n = 30, p = 60, seed = 1)
{
  set.seed(seed)
  matrix(rnorm(n * p), nrow = n, ncol = p)
}


test_that("cov_higher_order_shrinkage with a fixed m stores m and no selection", {
  X = make_X()
  res = cov_higher_order_shrinkage(X, m = 2, warn_large_m = FALSE)
  
  expect_equal(res$m, 2)
  expect_null(res$selection)
  expect_length(coef(res), 3)
})


test_that("m = 'auto' returns the same estimator as the selected fixed m", {
  X = make_X()
  
  auto = cov_higher_order_shrinkage(X, m = "auto", epsilon = 5e-4,
                                    warn_large_m = FALSE)
  
  expect_equal(auto$m, 1L)
  expect_s3_class(auto$selection, "data.frame")
  expect_equal(nrow(auto$selection), 6)
  expect_equal(auto$selection$m, 0:5)
  
  fixed = cov_higher_order_shrinkage(X, m = auto$m, warn_large_m = FALSE)
  expect_equal(as.matrix(auto), as.matrix(fixed), tolerance = 1e-8)
  expect_equal(as.numeric(auto$alpha), as.numeric(fixed$alpha),
               tolerance = 1e-8)
})


test_that("m = 'auto' is the default and uses m_max = 5", {
  X = make_X()
  
  res = suppressWarnings(cov_higher_order_shrinkage(X, warn_large_m = FALSE))
  expect_equal(max(res$selection$m), 5)
})


test_that("m = 'auto' with a large epsilon selects m = 0, a tiny one m_max", {
  X = make_X()
  
  res0 = cov_higher_order_shrinkage(X, epsilon = 1, warn_large_m = FALSE)
  expect_equal(res0$m, 0L)
  expect_equal(as.matrix(res0), 
               cov_higher_order_shrinkage(X, m = 0)$matrix)
  
  expect_warning(
    resmax <- cov_higher_order_shrinkage(X, epsilon = 1e-12, m_max = 3,
                                         warn_large_m = FALSE),
    class = "MaxOrderReached_Warning")
  expect_equal(resmax$m, 3L)
})


test_that("m = 'auto' validates its arguments", {
  X = make_X()
  
  expect_error(cov_higher_order_shrinkage(X, epsilon = 0),
               class = "InvalidArgumentError")
  expect_error(cov_higher_order_shrinkage(X, m_max = -1),
               class = "InvalidArgumentError")
  # (other warnings, e.g. numerical instability, may also be raised here)
  suppressWarnings(
    expect_warning(cov_higher_order_shrinkage(X, m_max = 40, epsilon = 1),
                   class = "TooLarge_m_Warning") )
})
