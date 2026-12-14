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


test_that("relative_loss_decrease selects m = k - 1 for the first k below epsilon", {
  path = make_path_example(m_max = 4)$path
  # rel_gain is NA, 6.6e-4, 4.0e-4, 3.3e-3, 1.6e-2 for orders 0, ..., 4
  
  # Huge epsilon: the gain from order 0 to 1 is already below, so m = 0.
  expect_equal(select_m_from_path(path, epsilon = 1), 0L)
  # k = 1 is the first below 1e-3, so m = 0
  expect_equal(select_m_from_path(path, epsilon = 1e-3), 0L)
  # k = 1 is above 5e-4, k = 2 is below: m = 1
  expect_equal(select_m_from_path(path, epsilon = 5e-4 ), 1L)
  # k = 1, 2 above 3e-4... none below: m_max reached
  expect_warning(m <- select_m_from_path(path, epsilon = 1e-5),
                 class = "MaxOrderReached_Warning")
  expect_equal(m, 4L)
})


test_that("select_m_from_path accepts a custom criterion function", {
  path = make_path_example(m_max = 4)$path
  
  expect_equal(select_m_from_path(path, criterion = function(path) 2L), 2L)
  expect_warning(
    m <- select_m_from_path(path, criterion = function(path) NA_integer_),
    class = "MaxOrderReached_Warning")
  expect_equal(m, 4L)
  
  expect_error(select_m_from_path(path, criterion = 3),
               class = "InvalidArgumentError")
  expect_error(select_m_from_path(path, criterion = "nope"))
  expect_error(select_m_from_path(path, epsilon = -1),
               class = "InvalidArgumentError")
})


test_that("select_m_from_path warns when the path was truncated", {
  path = make_path_example(n = 8, p = 4, m_max = 6)$path
  
  expect_warning(
    select_m_from_path(path, criterion = function(path) NA_integer_,
                       m_max = 6L),
    class = "NumericalInstability_Warning")
})


test_that("compute_hos_path with a decreasing loss subtracts the gains", {
  all_tr = c(2.1, 5.3, 14.2, 41.9, 130.5, 420.2) / 3
  hm = c(1.1, 0.9, 0.7)
  
  path = compute_hos_path(hm = hm, all_tr = all_tr, M00 = 1.5, L0 = 2,
                          loss_direction = "decreasing")
  
  expect_equal(path$m, 0:2)
  expect_equal(path$alpha[[1]], hm[1] / 1.5)
  expect_equal(path$loss_hat[-1], 2 - cumsum(path$gain[-1]))
  expect_equal(path$rel_gain[-1], path$gain[-1] / path$loss_hat[-3])
  
  # The coefficients solve the normal equations M(k) alpha = hm(k)
  h = c(1.5, all_tr)
  for (k in 0:2){
    M_k = outer(0:k, 0:k, function(i, j) h[i + j + 1])
    expect_equal(drop(M_k %*% path$alpha[[k + 1]]), hm[1:(k + 1)])
  }
})


# The path of the precision estimators relies on the fact that hm(m) and M(m)
# are the leading blocks of hm(m_max) and M(m_max).
test_that("hm and M of the precision estimators are nested in m", {
  set.seed(1)
  X_plarge = matrix(rnorm(20 * 60), nrow = 20, ncol = 60)
  X_psmall = matrix(rnorm(60 * 20), nrow = 60, ncol = 20)
  
  estimators = list(
    MP_plarge = function(m) Moore_Penrose_higher_order_shrinkage(
      X_plarge, m = m, method_invM = "solve", warn_large_m = FALSE),
    MP_psmall = function(m) Moore_Penrose_higher_order_shrinkage(
      X_psmall, m = m, method_invM = "solve", warn_large_m = FALSE),
    ridge = function(m) ridge_higher_order_shrinkage(
      X_plarge, m = m, t = 1, method_invM = "solve", warn_large_m = FALSE),
    MPR = function(m) MPR_higher_order_shrinkage(
      X_plarge, m = m, t = 1, method_invM = "solve", warn_large_m = FALSE)
  )
  
  for (name in names(estimators)){
    small = estimators[[name]](2)
    large = estimators[[name]](4)
    
    expect_equal(small$hm, large$hm[1:3], info = name)
    expect_equal(small$M, large$M[1:3, 1:3], info = name)
  }
})


test_that("select_m_from_path does not warn if the criterion is met before the instability", {
  path = make_path_example(n = 8, p = 4, m_max = 6)$path
  stopifnot(path$m_max_valid < 6L)
  
  expect_no_warning(
    m <- select_m_from_path(path, criterion = function(path) 0L, m_max = 6L))
  expect_equal(m, 0L)
})
