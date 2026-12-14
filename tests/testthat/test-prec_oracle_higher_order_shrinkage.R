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
