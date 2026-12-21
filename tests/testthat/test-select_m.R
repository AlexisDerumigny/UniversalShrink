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


# Moments of the uniform distribution on {1, ..., 6}: the Hankel matrices M(k)
# are positive definite for k <= 5.
fake_moments <- sapply(1:6, function(j) mean((1:6)^j))

make_fake_path_fun <- function(m_max = 3)
{
  # A path depending on t, built from the generic recursion
  function(t){
    hm = c(1.1, 0.9, 0.7 + t / 10, 0.5 - t / 20)[1:(m_max + 1)]
    compute_hos_path(hm = hm, all_tr = fake_moments[1:(2 * m_max)], M00 = 1,
                     L0 = 2, loss_direction = "decreasing")
  }
}


test_that("compute_joint_hos_path with a single t reproduces the path", {
  path_fun = make_fake_path_fun()
  joint = compute_joint_hos_path(path_fun, grid = 0.5)
  path = path_fun(0.5)
  
  expect_equal(path$m_max_valid, 3L)
  expect_equal(joint$m, path$m)
  expect_equal(joint$loss_hat, path$loss_hat)
  expect_equal(joint$gain, path$gain)
  expect_equal(joint$rel_gain[-1], path$rel_gain[-1])
  expect_equal(joint$t_hat, rep(0.5, 4))
})


test_that("compute_joint_hos_path takes the minimum of the loss and the sup of the gain", {
  path_fun = make_fake_path_fun()
  grid = c(0.1, 0.5, 1, 2)
  joint = compute_joint_hos_path(path_fun, grid = grid)
  paths = lapply(grid, path_fun)
  
  loss = sapply(paths, function(path) path$loss_hat)
  gain = sapply(paths, function(path) path$gain)
  
  expect_equal(joint$loss_hat, apply(loss, 1, min))
  expect_equal(joint$t_hat, grid[apply(loss, 1, which.min)])
  expect_equal(joint$gain[-1], apply(gain, 1, max)[-1])
  expect_equal(joint$rel_gain[-1], joint$gain[-1] / joint$loss_hat[-4])
  expect_equal(dim(joint$loss_matrix), c(4, 4))
  
  # The aggregated path can be used with the selection criteria
  expect_equal(select_m_from_path(joint, epsilon = 1e30), 0L)
})


test_that("compute_joint_hos_path ignores failing or shorter grid points", {
  good = make_fake_path_fun(m_max = 3)
  short = make_fake_path_fun(m_max = 2)
  path_fun = function(t){
    if (t == 1) stop("failure")
    if (t == 2) return (short(t)) # only orders 0, 1, 2
    good(t)
  }
  
  joint = compute_joint_hos_path(path_fun, grid = c(0.1, 1, 2))
  expect_equal(joint$m_max_valid, 3L)
  expect_false(any(is.na(joint$loss_hat)))
  expect_true(all(is.na(joint$loss_matrix[, 2])))
  expect_true(is.na(joint$loss_matrix[4, 3]))
  # Order 3 is only valid for the first grid point
  expect_equal(joint$t_hat[4], 0.1)
  
  expect_error(compute_joint_hos_path(function(t) stop("failure"), grid = 1),
               class = "GridFailureError")
  expect_error(compute_joint_hos_path(path_fun, grid = c(-1, 1)),
               class = "InvalidArgumentError")
})
