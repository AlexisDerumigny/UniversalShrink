test_that("m = 0 oracle uses the true covariance moments", {
  set.seed(4)
  
  X = matrix(rnorm(60), nrow = 12, ncol = 5)
  Sigma = diag(c(1, 2, 3, 4, 5))
  
  q1 = tr(Sigma) / ncol(X)
  q2 = tr(Sigma %*% Sigma) / ncol(X)
  expected = (q1 / q2) * diag(ncol(X))
  
  for (name in c("Moore-Penrose", "ridge", "MPR")) {
    result = prec_oracle_higher_order_shrinkage(
      X = X,
      m = 0,
      Sigma = Sigma,
      nameEstimator = name
    )
    
    expect_equal(as.matrix(result), expected)
    expect_equal(as.numeric(coef(result)), q1 / q2)
  }
})



make_oracle_example <- function()
{
  set.seed(1)
  p = 60
  n = 20
  Sigma = diag(seq(1, 0.02, length.out = p))
  X = matrix(rnorm(n * p), nrow = n, ncol = p) %*% sqrt(Sigma)
  list(X = X, Sigma = Sigma, S = cov(X))
}


test_that("compute_oracle_hos_path agrees with the fixed-m oracle estimators", {
  ex = make_oracle_example()
  p = ncol(ex$X)
  Ip = diag(nrow = p)
  t = 1
  iS_ridge = solve(ex$S + t * Ip)
  
  estimators = list(
    "Moore-Penrose" = as.matrix(Moore_Penrose(ex$X)),
    "ridge" = iS_ridge,
    "MPR" = iS_ridge - t * iS_ridge %*% iS_ridge
  )
  
  for (name in names(estimators)){
    path = compute_oracle_hos_path(estimators[[name]], ex$Sigma, m_max = 3)
    expect_equal(path$m_max_valid, 3L, info = name)
    
    for (m in 0:3){
      fixed = prec_oracle_higher_order_shrinkage(
        ex$X, m = m, Sigma = ex$Sigma, nameEstimator = name, t = t)
      
      expect_equal(path$alpha[[m + 1]], as.numeric(fixed$alpha),
                   tolerance = 1e-6, info = paste(name, "m =", m))
      # Mathematically equal, but not computed in the same way
      expect_equal(path$loss_hat[m + 1], 1 - sum(fixed$hm * fixed$alpha),
                   tolerance = 1e-6, info = paste(name, "m =", m))
    }
  }
})


test_that("prec_oracle_higher_order_shrinkage(m = 'auto') selects m for Moore-Penrose", {
  ex = make_oracle_example()
  
  auto = prec_oracle_higher_order_shrinkage(
    ex$X, Sigma = ex$Sigma, nameEstimator = "Moore-Penrose",
    m = "auto", m_max = 3, epsilon = 0.05)
  
  expect_equal(auto$selection$m, 0:3)
  first_below = which(auto$selection$rel_gain < 0.05)[1]
  expect_equal(auto$m, first_below - 2L)
  
  fixed = prec_oracle_higher_order_shrinkage(
    ex$X, m = auto$m, Sigma = ex$Sigma, nameEstimator = "Moore-Penrose")
  expect_equal(as.matrix(auto), as.matrix(fixed))
})


test_that("prec_oracle_higher_order_shrinkage(m = 'auto') selects (m, t) for ridge and MPR", {
  ex = make_oracle_example()
  grid = c(0.1, 0.5, 1, 2, 5)
  
  for (name in c("ridge", "MPR")){
    auto = prec_oracle_higher_order_shrinkage(
      ex$X, Sigma = ex$Sigma, nameEstimator = name, m = "auto", m_max = 3,
      epsilon = 0.05, optimizationControls = list(grid = grid))
    
    expect_equal(names(auto$selection), c("m", "loss_hat", "rel_gain", "t_hat"),
                 info = name)
    first_below = which(auto$selection$rel_gain < 0.05)[1]
    expect_equal(auto$m, first_below - 2L, info = name)
    
    if (auto$m > 0){
      t_hat = auto$selection$t_hat[auto$m + 1]
      expect_true(t_hat %in% grid, info = name)
      expect_equal(get_t(auto), t_hat, info = name)
      
      fixed = prec_oracle_higher_order_shrinkage(
        ex$X, m = auto$m, Sigma = ex$Sigma, nameEstimator = name, t = t_hat)
      expect_equal(as.matrix(auto), as.matrix(fixed), info = name)
    }
  }
})


test_that("prec_oracle_higher_order_shrinkage(m = 'auto') can select m = 0 and rejects bad names", {
  ex = make_oracle_example()
  
  res = prec_oracle_higher_order_shrinkage(
    ex$X, Sigma = ex$Sigma, nameEstimator = "ridge", m = "auto",
    epsilon = 100, optimizationControls = list(grid = c(1, 2)))
  expect_equal(res$m, 0L)
  expect_s3_class(res$selection, "data.frame")
  
  expect_error(
    prec_oracle_higher_order_shrinkage(
      ex$X, Sigma = ex$Sigma, nameEstimator = "nope", m = "auto"),
    class = "InvalidArgumentError")
})
