test_that("Both method_invM = 'solve' and 'recursive' give the same result for small m", {
  
  n = 10
  
  for (p in c(n / 2, 2 * n)) {
    for (m in 1:2){
      # Remark: we start to observe differences for m = 5
      
      mu = rep(0, p)
      
      # Generate Sigma
      X0 <- MASS::mvrnorm(n = 10*p, mu = mu, Sigma = diag(p))
      H <- eigen(t(X0) %*% X0)$vectors
      Sigma = H %*% diag(seq(1, 0.02, length.out = p)) %*% t(H)
      
      # Generate example dataset
      X <- MASS::mvrnorm(n = n, mu = mu, Sigma=Sigma)
      
      precision_solve = Moore_Penrose_higher_order_shrinkage(
        X, m = m, centeredCov = TRUE, method_invM = "solve")
      
      precision_recursive = Moore_Penrose_higher_order_shrinkage(
        X, m = m, centeredCov = TRUE, method_invM = "recursive")
      
      expect_equal(precision_solve$invM, precision_recursive$invM)
  
    }
  }
})


make_X_MP <- function(case)
{
  set.seed(1)
  if (case == "p > n") {
    return (matrix(rnorm(20 * 60), nrow = 20, ncol = 60))
  }
  matrix(rnorm(60 * 20), nrow = 60, ncol = 20)
}


test_that("compute_MP_hos_path agrees with the fixed-m estimators", {
  for (case in c("p > n", "p < n")){
    X = make_X_MP(case)
    prep = prepare_MoorePenrose(X, centeredCov = TRUE)
    path = compute_MP_hos_path(prep, m_max = 3)
    
    expect_equal(path$m_max_valid, 3L, info = case)
    
    for (m in 0:3){
      fixed = Moore_Penrose_higher_order_shrinkage(X, m = m,
                                                   warn_large_m = FALSE)
      expect_equal(path$alpha[[m + 1]], as.numeric(fixed$alpha),
                   tolerance = 1e-6, info = paste(case, "m =", m))
      
      # The recursive estimated loss is mathematically equal to 
      # 1 - hm' alpha, but they are not computed in the same way.
      expect_equal(path$loss_hat[m + 1],
                   1 - sum(fixed$hm * fixed$alpha),
                   tolerance = 1e-6, info = paste(case, "m =", m))
    }
  }
})


test_that("Moore_Penrose_higher_order_shrinkage(m = 'auto') selects m", {
  for (case in c("p > n", "p < n")){
    X = make_X_MP(case)
    
    auto = Moore_Penrose_higher_order_shrinkage(
      X, m = "auto", m_max = 3, epsilon = 0.05, warn_large_m = FALSE)
    
    expect_s3_class(auto$selection, "data.frame")
    expect_equal(auto$selection$m, 0:3, info = case)
    expect_true(auto$m %in% 0:3)
    
    # m is the first order whose next step brings less than epsilon
    first_below = which(auto$selection$rel_gain < 0.05)[1]
    expect_equal(auto$m, first_below - 2L, info = case)
    
    fixed = Moore_Penrose_higher_order_shrinkage(X, m = auto$m,
                                                 warn_large_m = FALSE)
    expect_equal(as.matrix(auto), as.matrix(fixed), info = case)
  }
})


test_that("Moore_Penrose_higher_order_shrinkage(m = 'auto') can select m = 0", {
  X = make_X_MP("p > n")
  
  res = Moore_Penrose_higher_order_shrinkage(X, epsilon = 100,
                                             warn_large_m = FALSE)
  
  expect_equal(res$m, 0L)
  expect_s3_class(res$selection, "data.frame")
  expect_equal(as.matrix(res),
               as.matrix(Moore_Penrose_higher_order_shrinkage(X, m = 0)))
})


test_that("Moore_Penrose_higher_order_shrinkage(m = 'auto') warns if m_max reached", {
  X = make_X_MP("p > n")
  
  expect_warning(
    res <- Moore_Penrose_higher_order_shrinkage(
      X, m_max = 2, epsilon = 1e-12, warn_large_m = FALSE),
    class = "MaxOrderReached_Warning")
  expect_equal(res$m, 2L)
})
