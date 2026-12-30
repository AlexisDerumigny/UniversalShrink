
test_that("non-finite Bell polynomials produce a structured error", {
  Bell_polynomials <- matrix(
    c(1, 2, NA, 4, Inf, 6),
    nrow = 2,
    ncol = 3
  )
  
  condition <- tryCatch(
    {
      stop_non_finite_bell_polynomials(
        Bell_polynomials = Bell_polynomials,
        m = 2,
        c_n = 1.5,
        q1 = 0.1,
        q2 = 0.2,
        v = c(1, 2, 3)
      )
    },
    error = function(cnd) cnd
  )
  
  # Check that an error was actually raised and caught.
  expect_s3_class(condition, "error")
  
  # Check the package-specific error classes.
  expect_s3_class(condition, "BellPolynomialNumericalError")
  expect_s3_class(condition, "NumericalError")
  expect_s3_class(condition, "UniversalShrinkError")
  
  # Check that the complete matrix is stored in the condition.
  expect_identical(condition$Bell_polynomials, Bell_polynomials)
  
  # Check the number of non-finite indices
  expect_identical(condition$n_non_finite, 2L)
})


test_that(
  "ridge higher-order shrinkage with m = 1 equals linear ridge shrinkage",
{
  set.seed(123)
  
  n <- 12
  p <- 4
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  
  t_value <- 0.8
  identity <- diag(p)
  
  ridge_matrix <- as.matrix( ridge(X, centeredCov = TRUE, t = t_value) )
  
  higher_order <- ridge_higher_order_shrinkage(
    X, m = 1, centeredCov = TRUE, t = t_value)
  
  higher_order_coefficients <- coef(higher_order)
  
  expected_higher_order <-
    higher_order_coefficients["alpha_0"] * identity +
    higher_order_coefficients["alpha_1"] * ridge_matrix
  
  expect_s3_class(higher_order, "EstimatedPrecisionMatrix")
  expect_named(higher_order_coefficients, c("alpha_0", "alpha_1") )
  
  expect_equal(as.matrix(higher_order), expected_higher_order,
               tolerance = 1e-10)
  
  linear_shrinkage <- ridge_shrinkage(X, centeredCov = TRUE,
                                      t = t_value)
  
  linear_shrinkage_coefficients <- coef(linear_shrinkage)
  
  expected_linear_shrinkage <-
    linear_shrinkage_coefficients["alpha"] * ridge_matrix +
    linear_shrinkage_coefficients["beta"] * identity
  
  expect_s3_class(linear_shrinkage, "EstimatedPrecisionMatrix")
  expect_named(linear_shrinkage_coefficients, c("alpha", "beta") )
  
  expect_equal(as.matrix(linear_shrinkage), expected_linear_shrinkage,
               tolerance = 1e-10)
  
  expect_equal(unname(higher_order_coefficients["alpha_0"]),
                      unname(linear_shrinkage_coefficients["beta"]),
               tolerance = 1e-10)
  
  expect_equal(unname(higher_order_coefficients["alpha_1"]),
                      unname(linear_shrinkage_coefficients["alpha"]),
               tolerance = 1e-10)
  
  expect_equal(as.matrix(higher_order), as.matrix(linear_shrinkage),
               tolerance = 1e-10)
} )


make_X_ridge_auto <- function()
{
  set.seed(1)
  matrix(rnorm(20 * 60), nrow = 20, ncol = 60)
}


test_that("compute_ridge_hos_path agrees with the fixed-(m, t) estimators", {
  X = make_X_ridge_auto()
  prep = prepare_ridge_type_selection(X, centeredCov = TRUE, t = 1,
                                      optimizationControls = NULL)
  expect_equal(prep$grid, 1)
  
  path = compute_ridge_hos_path(X, prep, t = 1, m_max = 3, centeredCov = TRUE)
  expect_equal(path$m_max_valid, 3L)
  
  for (m in 0:3){
    fixed = ridge_higher_order_shrinkage(X, m = m, t = 1,
                                         warn_large_m = FALSE)
    expect_equal(path$alpha[[m + 1]], as.numeric(fixed$alpha),
                 tolerance = 1e-6, info = paste("m =", m))
    # Mathematically equal, but not computed in the same way
    expect_equal(path$loss_hat[m + 1], 1 - sum(fixed$hm * fixed$alpha),
                 tolerance = 1e-6, info = paste("m =", m))
  }
})


test_that("ridge_higher_order_shrinkage(m = 'auto') selects (m, t) on a grid", {
  X = make_X_ridge_auto()
  grid = c(0.1, 0.5, 1, 2, 5)
  
  auto = ridge_higher_order_shrinkage(
    X, m = "auto", m_max = 3, epsilon = 0.05,
    optimizationControls = list(grid = grid), warn_large_m = FALSE)
  
  expect_s3_class(auto$selection, "data.frame")
  expect_equal(names(auto$selection), c("m", "loss_hat", "rel_gain", "t_hat"))
  expect_equal(auto$selection$m, 0:3)
  expect_true(auto$m %in% 0:3)
  
  # m is the first order whose next step brings less than epsilon
  first_below = which(auto$selection$rel_gain < 0.05)[1]
  expect_equal(auto$m, first_below - 2L)
  
  # t is the minimizer over the grid of the estimated loss of order m
  expect_true(get_t(auto) %in% grid)
  expect_equal(get_t(auto), auto$selection$t_hat[auto$m + 1])
  
  fixed = ridge_higher_order_shrinkage(X, m = auto$m, t = get_t(auto),
                                       warn_large_m = FALSE)
  expect_equal(as.matrix(auto), as.matrix(fixed))
})


test_that("ridge_higher_order_shrinkage(m = 'auto') with a known t selects m only", {
  X = make_X_ridge_auto()
  
  auto = ridge_higher_order_shrinkage(X, m = "auto", t = 1, m_max = 3,
                                      epsilon = 0.05, warn_large_m = FALSE)
  
  expect_equal(auto$selection$m, 0:3)
  expect_true(all(auto$selection$t_hat[-1] == 1))
  
  if (auto$m > 0){
    expect_equal(get_t(auto), 1)
  }
})


test_that("ridge_higher_order_shrinkage(m = 'auto') can select m = 0", {
  X = make_X_ridge_auto()
  
  res = ridge_higher_order_shrinkage(
    X, m = "auto", epsilon = 100, optimizationControls = list(grid = c(1, 2)),
    warn_large_m = FALSE)
  
  expect_equal(res$m, 0L)
  expect_s3_class(res$selection, "data.frame")
  expect_equal(as.matrix(res),
               as.matrix(ridge_higher_order_shrinkage(X, m = 0)))
})


test_that("ridge_higher_order_shrinkage with a fixed m has no selection", {
  X = make_X_ridge_auto()
  res = ridge_higher_order_shrinkage(X, m = 1, t = 1, warn_large_m = FALSE)
  
  expect_null(res$selection)
})
