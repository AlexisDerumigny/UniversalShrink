make_X_MPR_auto <- function()
{
  set.seed(1)
  matrix(rnorm(20 * 60), nrow = 20, ncol = 60)
}


test_that("compute_MPR_hos_path agrees with the fixed-(m, t) estimators", {
  X = make_X_MPR_auto()
  prep = prepare_ridge_type_selection(X, centeredCov = TRUE, t = 1,
                                      optimizationControls = NULL)
  
  path = compute_MPR_hos_path(prep, t = 1, m_max = 3)
  expect_equal(path$m_max_valid, 3L)
  
  for (m in 0:3){
    fixed = MPR_higher_order_shrinkage(X, m = m, t = 1, warn_large_m = FALSE)
    expect_equal(path$alpha[[m + 1]], as.numeric(fixed$alpha),
                 tolerance = 1e-6, info = paste("m =", m))
    # Mathematically equal, but not computed in the same way
    expect_equal(path$loss_hat[m + 1], 1 - sum(fixed$hm * fixed$alpha),
                 tolerance = 1e-6, info = paste("m =", m))
  }
})


test_that("MPR_higher_order_shrinkage(m = 'auto') selects (m, t) on a grid", {
  X = make_X_MPR_auto()
  grid = c(0.1, 0.5, 1, 2, 5)
  
  auto = MPR_higher_order_shrinkage(
    X, m = "auto", m_max = 3, epsilon = 0.05,
    optimizationControls = list(grid = grid), warn_large_m = FALSE)
  
  expect_s3_class(auto$selection, "data.frame")
  expect_equal(names(auto$selection), c("m", "loss_hat", "rel_gain", "t_hat"))
  expect_equal(auto$selection$m, 0:3)
  
  # m is the first order whose next step brings less than epsilon
  first_below = which(auto$selection$rel_gain < 0.05)[1]
  expect_equal(auto$m, first_below - 2L)
  
  if (auto$m > 0){
    expect_true(get_t(auto) %in% grid)
    expect_equal(get_t(auto), auto$selection$t_hat[auto$m + 1])
  }
  
  fixed = MPR_higher_order_shrinkage(X, m = auto$m, t = auto$selection$t_hat[auto$m + 1],
                                     warn_large_m = FALSE)
  expect_equal(as.matrix(auto), as.matrix(fixed))
})


test_that("MPR_higher_order_shrinkage(m = 'auto') with a known t selects m only", {
  X = make_X_MPR_auto()
  
  auto = MPR_higher_order_shrinkage(X, m = "auto", t = 1, m_max = 3,
                                    epsilon = 0.05, warn_large_m = FALSE)
  
  expect_equal(auto$selection$m, 0:3)
  expect_true(all(auto$selection$t_hat[-1] == 1))
})


test_that("MPR_higher_order_shrinkage(m = 'auto') can select m = 0", {
  X = make_X_MPR_auto()
  
  res = MPR_higher_order_shrinkage(
    X, m = "auto", epsilon = 100, optimizationControls = list(grid = c(1, 2)),
    warn_large_m = FALSE)
  
  expect_equal(res$m, 0L)
  expect_s3_class(res$selection, "data.frame")
  expect_equal(as.matrix(res),
               as.matrix(MPR_higher_order_shrinkage(X, m = 0)))
})


test_that("MPR_higher_order_shrinkage with a fixed m has no selection", {
  X = make_X_MPR_auto()
  res = MPR_higher_order_shrinkage(X, m = 1, t = 1, warn_large_m = FALSE)
  
  expect_null(res$selection)
})
