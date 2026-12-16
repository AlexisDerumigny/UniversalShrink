
test_that("quest_group_eigenvalues groups the distinct non-zero values", {
  g = quest_group_eigenvalues(c(3, 0, 1, 3, 0, 2))

  expect_equal(g$s, c(1, 2, 3))
  expect_equal(g$w, c(1, 1, 2) / 6)
  expect_equal(g$p0, 2)
  expect_equal(g$p, 6)

  # Distinct values that have the same character representation
  g = quest_group_eigenvalues(c(1, 1 + 1e-16 * 4, 2))
  expect_equal(g$w, c(1, 1, 1) / 3)
})


test_that("quest_support recovers the Marchenko-Pastur support", {
  g = quest_group_eigenvalues(rep(1, 100))

  for (c in c(0.3, 0.5, 2, 5)) {
    support = quest_support(g$s, g$w, c = c, p = 100)

    # In u-space, the support is [1 - sqrt(c), 1 + sqrt(c)]
    expect_equal(support$u_lower, 1 - sqrt(c), tolerance = 1e-12)
    expect_equal(support$u_upper, 1 + sqrt(c), tolerance = 1e-12)
    expect_equal(support$n_eigen, 100)
  }
})


test_that("quest_support detects spectral separation", {
  t = c(rep(1, 50), rep(10, 30), rep(20, 20))
  g = quest_group_eigenvalues(t)

  # Small concentration: three separated intervals
  support = quest_support(g$s, g$w, c = 0.01, p = 100)
  expect_length(support$u_lower, 3)
  expect_equal(support$n_eigen, c(50, 30, 20))

  endpoints = c(support$u_lower, support$u_upper)
  phi_endpoints = sapply(endpoints, quest_phi, s = g$s, w = g$w)
  expect_equal(phi_endpoints, rep(1 / 0.01, 6), tolerance = 1e-10)

  # Each population eigenvalue lies inside its interval
  expect_true(all(support$u_lower < g$s & g$s < support$u_upper))

  # Large concentration: no separation
  support = quest_support(g$s, g$w, c = 2, p = 100)
  expect_length(support$u_lower, 1)
  expect_equal(support$n_eigen, 100)
})


test_that("quest_grid covers each interval of the support", {
  support = list(u_lower = c(0, 5), u_upper = c(1, 6), n_eigen = c(3, 10))
  grid = quest_grid(support)

  expect_equal(nrow(grid), (3 + 2) + (10 + 2))
  expect_equal(grid$xi[grid$interval == 1 & grid$j == 0], 0)
  expect_equal(grid$xi[grid$interval == 1 & grid$j == 4], 1)
  expect_equal(grid$xi[grid$interval == 2 & grid$j == 11], 6)
  expect_true(all(diff(grid$xi) > 0))

  grid2 = quest_grid(support, grid_factor = 2)
  expect_equal(nrow(grid2), (6 + 2) + (20 + 2))
})


test_that("quest_solve_y solves the fundamental equation in u-space", {
  t = c(rep(1, 40), rep(3, 30), rep(10, 30))
  g = quest_group_eigenvalues(t)

  for (c in c(0.1, 0.5, 2)) {
    support = quest_support(g$s, g$w, c = c, p = 100)
    grid = quest_grid(support)
    is_endpoint = grid$weight %in% c(0, 1)
    y = quest_solve_y(grid$xi, g$s, g$w, c = c, is_endpoint = is_endpoint)

    expect_true(all(y[is_endpoint] == 0))
    expect_true(all(y[!is_endpoint] > 0))

    # Im(Delta(xi + i y)) = 0 is equivalent to Gamma(y) = 0
    gamma = sapply(seq_along(y), function(j) {
      sum(g$w * g$s^2 / ((g$s - grid$xi[j])^2 + y[j]^2)) - 1 / c
    })
    expect_equal(gamma[!is_endpoint], rep(0, sum(!is_endpoint)),
                 tolerance = 1e-10)
  }
})


test_that("quest_solve_y agrees with the Marchenko-Pastur case", {
  # When all population eigenvalues are 1, the solution satisfies
  # |1 - (xi + i y)|^2 = c
  g = quest_group_eigenvalues(rep(1, 50))
  c = 0.5
  xi = seq(1 - sqrt(c), 1 + sqrt(c), length.out = 20)[2:19]
  y = quest_solve_y(xi, g$s, g$w, c = c)

  expect_equal((1 - xi)^2 + y^2, rep(c, length(xi)), tolerance = 1e-12)
})


# Density of the Marchenko-Pastur distribution (continuous part)
density_MP <- function(x, c)
{
  a = (1 - sqrt(c))^2
  b = (1 + sqrt(c))^2
  result = numeric(length(x))
  inside = x > a & x < b
  result[inside] = sqrt((b - x[inside]) * (x[inside] - a)) /
    (2 * pi * c * x[inside])
  return (result)
}


test_that("QuEST recovers the Marchenko-Pastur distribution", {
  p = 100
  for (c in c(0.5, 2)) {
    result = QuEST(t = rep(1, p), n = p / c)
    
    expect_equal(result$support$x_lower, (1 - sqrt(c))^2, tolerance = 1e-10)
    expect_equal(result$support$x_upper, (1 + sqrt(c))^2, tolerance = 1e-10)
    expect_equal(result$grid$f, density_MP(result$grid$x, c),
                 tolerance = 1e-6)
    expect_equal(result$F0, max(0, 1 - 1 / c))
    
    # Quantiles agree with a much finer grid
    result_fine = QuEST(t = rep(1, p), n = p / c, grid_factor = 50)
    expect_equal(result$q, result_fine$q, tolerance = 1e-3)
  }
})


test_that("QuEST returns sorted eigenvalues with the right trace and zeros", {
  t = rep(c(1, 3, 10), times = c(40, 30, 30))
  
  for (n in c(1000, 150, 50)) {
    result = QuEST(t = t, n = n)
    
    expect_length(result$q, 100)
    expect_true(all(diff(result$q) >= 0))
    expect_equal(sum(result$q), sum(t), tolerance = 5e-3)
    
    n_zero = max(0, 100 - n)
    expect_equal(result$q[seq_len(n_zero)], rep(0, n_zero))
    expect_true(all(result$q[(n_zero + 1):100] > 0))
    
    # The grid points are mapped into the support
    expect_true(all(diff(result$grid$x) >= 0))
    expect_true(all(diff(result$grid$F) >= 0))
    expect_equal(result$grid$F[nrow(result$grid)], 1)
  }
  
  # Spectral separation: the number of eigenvalues in each cluster is exact
  result = QuEST(t = t, n = 10000)
  expect_equal(result$support$n_eigen, c(40, 30, 30))
  expect_true(all(result$q[1:40] < result$support$x_upper[1]))
  expect_true(all(result$q[41:70] > result$support$x_lower[2] &
                    result$q[41:70] < result$support$x_upper[2]))
})


test_that("QuEST is scale-equivariant and permutation-invariant", {
  t = seq(1, 10, length.out = 50)
  result = QuEST(t = t, n = 80)
  
  expect_equal(QuEST(t = 3 * t, n = 80)$q, 3 * result$q)
  expect_equal(QuEST(t = rev(t), n = 80)$q, result$q)
})


test_that("QuEST handles zero population eigenvalues", {
  t = c(rep(0, 10), seq(1, 5, length.out = 40))
  result = QuEST(t = t, n = 100)
  
  expect_equal(result$F0, 10 / 50)
  expect_equal(result$q[1:10], rep(0, 10))
  expect_true(all(result$q[11:50] > 0))
  expect_equal(sum(result$q), sum(t), tolerance = 5e-3)
})


test_that("QuEST checks its arguments", {
  expect_error(QuEST(t = c(1, -1), n = 10), class = "InvalidArgumentError")
  expect_error(QuEST(t = c(0, 0), n = 10), class = "InvalidArgumentError")
  expect_error(QuEST(t = c(1, NA), n = 10), class = "InvalidArgumentError")
  expect_error(QuEST(t = c(1, 2), n = 0), class = "InvalidArgumentError")
})


# Jacobian of the QuEST function by central finite differences
jacobian_QuEST_finite_differences <- function(t, n, h = 1e-6)
{
  sapply(seq_along(t), function(k) {
    t_plus = t_minus = t
    t_plus[k] = t[k] + h
    t_minus[k] = t[k] - h
    (QuEST(t_plus, n)$q - QuEST(t_minus, n)$q) / (2 * h)
  })
}


test_that("the Jacobian of QuEST agrees with finite differences", {
  set.seed(1)
  configurations = list(
    list(t = runif(25, 1, 10), n = 50),                  # p < n
    list(t = runif(25, 1, 10), n = 15),                  # p > n
    list(t = c(rep(1, 8), rep(5, 8), 20 + 1:9), n = 3000), # separation
    list(t = rep(c(1, 2), each = 12), n = 40)            # ties
  )
  
  for (config in configurations) {
    result = QuEST(config$t, config$n, jacobian = TRUE)
    J_fd = jacobian_QuEST_finite_differences(config$t, config$n)
    
    expect_equal(dim(result$jacobian), c(length(config$t), length(config$t)))
    expect_equal(result$jacobian, J_fd, tolerance = 1e-5)
  }
})


test_that("the Jacobian of QuEST satisfies Euler's identity", {
  # QuEST is homogeneous of degree 1, so that J %*% t = q
  set.seed(2)
  t = runif(40, 1, 5)
  result = QuEST(t, n = 60, jacobian = TRUE)
  
  expect_equal(as.vector(result$jacobian %*% t), result$q, tolerance = 1e-8)
  expect_null(QuEST(t, n = 60)$jacobian)
})


test_that("estimate_eigenvalues_QuEST inverts the QuEST function", {
  tau = rep(c(1, 3, 10), times = c(20, 15, 15))
  lambda = QuEST(tau, n = 100)$q
  
  estimate = estimate_eigenvalues_QuEST(lambda, n = 100)
  
  expect_equal(estimate$convergence, 0)
  expect_equal(QuEST(estimate$tau, n = 100)$q, lambda, tolerance = 1e-3)
  expect_lt(sqrt(mean((estimate$tau - tau)^2)), 0.1)
  
  # Scale equivariance
  estimate_scaled = estimate_eigenvalues_QuEST(5 * lambda, n = 100)
  expect_equal(estimate_scaled$tau, 5 * estimate$tau, tolerance = 1e-6)
})


test_that("estimate_eigenvalues_QuEST improves over the sample eigenvalues", {
  set.seed(1)
  
  for (config in list(c(p = 60, n = 120), c(p = 60, n = 30))) {
    p = config[["p"]]
    n = config[["n"]]
    tau = 1 + 10 * stats::qbeta(((1:p) - 0.5) / p, 1, 10)
    X = matrix(rnorm(n * p), nrow = n, ncol = p) %*% diag(sqrt(tau))
    lambda = sort(eigen(crossprod(X) / n, symmetric = TRUE,
                        only.values = TRUE)$values)
    lambda[seq_len(max(0, p - n))] = 0
    
    estimate = estimate_eigenvalues_QuEST(lambda, n = n)
    
    expect_length(estimate$tau, p)
    expect_true(all(estimate$tau > 0))
    expect_lt(mean((estimate$tau - tau)^2), mean((lambda - tau)^2) / 2)
  }
})


test_that("quest_u_at solves the Marchenko-Pastur equation", {
  t = rep(c(1, 3, 10), times = c(40, 30, 30))
  n = 1000
  c = 100 / n
  result = QuEST(t, n = n)
  
  # Points below, inside, in the gaps and above the support
  x = c(0.1, result$support$x_lower[1] + 0.01, 1.7, 5, 6, 20, 1, 3.5, 10)
  u = quest_u_at(x, t = t, n = n)
  m = - 1 / u
  
  # Eq. (2.10) of Ledoit and Wolf (2015) at the limit z -> x
  residual = m + 1 / (x - c * sapply(m, function(m) mean(t / (1 + t * m))))
  expect_equal(Mod(residual), rep(0, length(x)), tolerance = 1e-10)
  
  # Inside the support, the imaginary part gives the density
  inside = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)
  expect_true(all(Im(u[inside]) > 0))
  expect_true(all(Im(u[!inside]) == 0))
  
  # On the grid, the solution of Step 3 is recovered
  u_grid = quest_u_at(result$grid$x[c(3, 50, 80)], t = t, n = n)
  expect_equal(Re(u_grid), result$grid$u[c(3, 50, 80)], tolerance = 1e-10)
  expect_equal(Im(u_grid), result$grid$y[c(3, 50, 80)], tolerance = 1e-8)
})


test_that("quest_u0 solves Eq. (3.10) of Ledoit and Wolf (2015)", {
  t = seq(1, 10, length.out = 100)
  n = 40
  u0 = quest_u0(t, n = n)
  m0 = - 1 / u0
  
  expect_gt(m0, 0)
  expect_equal(m0, 1 / mean(100 / n * t / (1 + t * m0)), tolerance = 1e-12)
  
  expect_error(quest_u0(t, n = 200), class = "InvalidArgumentError")
})


test_that("quest_nonlinear_shrinkage does not shrink when Sigma = identity", {
  # In the Marchenko-Pastur case, the oracle shrinkage is 1 on the support
  for (c in c(0.5, 2)) {
    x = seq((1 - sqrt(c))^2, (1 + sqrt(c))^2, length.out = 30)
    d = quest_nonlinear_shrinkage(x, t = rep(1, 100), n = 100 / c)
    expect_equal(d, rep(1, 30), tolerance = 1e-6)
    if (c > 1) {
      d0 = quest_nonlinear_shrinkage(0, t = rep(1, 100), n = 100 / c)
      expect_equal(d0, 1, tolerance = 1e-10)
    }
  }
})


# Exact c.d.f. of the Marchenko-Pastur distribution, computed after the change
# of variable x = a + (b - a) sin^2(phi), which makes the integrand smooth
cdf_MP <- function(x, c)
{
  a = (1 - sqrt(c))^2
  b = (1 + sqrt(c))^2
  sapply(x, function(x) {
    phi = asin(sqrt(min(1, max(0, (x - a) / (b - a)))))
    integrand = function(phi) {
      density_MP(a + (b - a) * sin(phi)^2, c) * (b - a) * sin(2 * phi)
    }
    max(0, 1 - 1 / c) + stats::integrate(integrand, 0, phi,
                                         rel.tol = 1e-12)$value
  })
}


test_that("quest_curve gives the exact Marchenko-Pastur c.d.f.", {
  g = quest_group_eigenvalues(rep(1, 100))
  theta = c(0, 0.1, 0.5, 1, 1.5, pi / 2)
  
  for (c in c(0.5, 2)) {
    support = quest_support(g$s, g$w, c = c, p = 100)
    curve = quest_curve(theta, support$u_lower, support$u_upper,
                        s = g$s, w = g$w, w0 = 0, c = c,
                        F_start = max(0, 1 - 1 / c))
    
    expect_equal(curve$xi[c(1, 6)], (1 + c(-1, 1) * sqrt(c))^2,
                 tolerance = 1e-12)
    expect_equal(curve$F, cdf_MP(curve$xi, c), tolerance = 1e-10)
    expect_equal(curve$f[2:5], density_MP(curve$xi[2:5], c), tolerance = 1e-10)
  }
})


test_that("quest_curve gives the exact mass of each interval of the support", {
  configurations = list(
    list(t = rep(c(1, 3, 10), times = c(40, 30, 30)), n = 10000), # separation
    list(t = rep(c(1, 3, 10), times = c(40, 30, 30)), n = 50),    # p > n
    list(t = c(rep(0, 10), seq(1, 5, length.out = 40)), n = 100)  # zeros
  )
  
  for (config in configurations) {
    t = config$t
    p = length(t)
    c = p / config$n
    g = quest_group_eigenvalues(t)
    support = quest_support(g$s, g$w, c = c, p = p)
    F_end = (g$p0 + cumsum(support$n_eigen)) / p
    F_start = c(max(0, 1 - config$n / p, g$p0 / p), F_end[-length(F_end)])
    
    for (i in seq_along(F_end)) {
      curve = quest_curve(c(0, pi / 2), support$u_lower[i], support$u_upper[i],
                          s = g$s, w = g$w, w0 = g$p0 / p, c = c,
                          F_start = F_start[i], derivatives = FALSE)
      expect_equal(curve$F, c(F_start[i], F_end[i]), tolerance = 1e-12)
    }
  }
})


test_that("quest_curve computes the derivatives with respect to theta", {
  t = rep(c(1, 3, 10), times = c(20, 15, 15))
  g = quest_group_eigenvalues(t)
  c = 0.4
  support = quest_support(g$s, g$w, c = c, p = 50)
  theta = c(0.1, 0.5, 1, 1.5)
  h = 1e-6
  
  curve = function(theta) {
    quest_curve(theta, support$u_lower[1], support$u_upper[1], s = g$s,
                w = g$w, w0 = 0, c = c, F_start = 0)
  }
  center = curve(theta)
  plus = curve(theta + h)
  minus = curve(theta - h)
  
  expect_equal(center$dxi_dtheta, (plus$xi - minus$xi) / (2 * h),
               tolerance = 1e-7)
  expect_equal(center$dF_dtheta, (plus$F - minus$F) / (2 * h),
               tolerance = 1e-7)
})


# Smoothed quantiles q_i = p * int_{(i-1)/p}^{i/p} F^{-1} of the
# Marchenko-Pastur distribution, by numerical integration in the variable phi
# with x = a + (b - a) sin^2(phi)
quantiles_MP <- function(p, n)
{
  c = p / n
  a = (1 - sqrt(c))^2
  b = (1 + sqrt(c))^2
  density_phi = function(phi) {
    density_MP(a + (b - a) * sin(phi)^2, c) * (b - a) * sin(2 * phi)
  }
  F_phi = function(phi) {
    stats::integrate(density_phi, 0, phi, rel.tol = 1e-13)$value
  }
  n_zero = round(p * max(0, 1 - 1 / c))
  m = p - n_zero
  edges = c(0, sapply(seq_len(m - 1), function(k) {
    stats::uniroot(function(phi) F_phi(phi) - k / p, c(0, pi / 2),
                   tol = 1e-15)$root
  }), pi / 2)
  q = sapply(seq_len(m), function(k) {
    p * stats::integrate(function(phi) (a + (b - a) * sin(phi)^2) *
                           density_phi(phi),
                         edges[k], edges[k + 1], rel.tol = 1e-13)$value
  })
  return (c(rep(0, n_zero), q))
}


test_that("QuEST(method = 'exact') gives the exact Marchenko-Pastur quantiles", {
  for (config in list(c(p = 30, n = 90), c(p = 30, n = 15))) {
    p = config[["p"]]
    n = config[["n"]]
    result = QuEST(rep(1, p), n = n, method = "exact")
    
    expect_equal(result$method, "exact")
    expect_equal(result$q, quantiles_MP(p, n), tolerance = 1e-10)
    expect_equal(result$support$x_lower, (1 - sqrt(p / n))^2, tolerance = 1e-12)
    expect_equal(result$support$x_upper, (1 + sqrt(p / n))^2, tolerance = 1e-12)
  }
})


test_that("QuEST(method = 'exact') agrees with method = 'LW2017' on a fine grid", {
  t = rep(c(1, 3, 10), times = c(20, 15, 15))
  
  for (n in c(1000, 100, 30)) {
    exact = QuEST(t, n = n, method = "exact")
    LW2017 = QuEST(t, n = n, method = "LW2017", grid_factor = 100)
    
    expect_equal(exact$support, LW2017$support, tolerance = 1e-10)
    expect_equal(exact$q, LW2017$q, tolerance = 1e-4)
  }
})


test_that("QuEST(method = 'exact') has the exact trace and the right zeros", {
  t = rep(c(1, 3, 10), times = c(40, 30, 30))
  
  for (n in c(10000, 150, 50)) {
    result = QuEST(t, n = n, method = "exact")
    
    expect_equal(sum(result$q), sum(t), tolerance = 1e-12)
    expect_true(all(diff(result$q) >= 0))
    n_zero = max(0, 100 - n)
    expect_equal(result$q[seq_len(n_zero)], rep(0, n_zero))
    expect_true(all(result$q[(n_zero + 1):100] > 0))
  }
  
  # Zero population eigenvalues
  t = c(rep(0, 10), seq(1, 5, length.out = 40))
  result = QuEST(t, n = 100, method = "exact")
  expect_equal(result$q[1:10], rep(0, 10))
  expect_equal(sum(result$q), sum(t), tolerance = 1e-12)
  
  # Scale equivariance and permutation invariance
  t = seq(1, 10, length.out = 50)
  result = QuEST(t, n = 80, method = "exact")
  expect_equal(QuEST(3 * t, n = 80, method = "exact")$q, 3 * result$q)
  expect_equal(QuEST(rev(t), n = 80, method = "exact")$q, result$q)
})


test_that("QuEST(method = 'exact') is continuous when intervals of the support merge", {
  # Find, by bisection on n, the concentration at which the two intervals of
  # the support merge
  t = rep(c(1, 4), each = 20)
  n_intervals = function(n) nrow(QuEST(t, n = n, method = "exact")$support)
  lower = 50
  upper = 5000
  expect_equal(c(n_intervals(lower), n_intervals(upper)), c(1, 2))
  for (iter in 1:60) {
    middle = (lower + upper) / 2
    if (n_intervals(middle) == 1) { lower = middle } else { upper = middle }
  }
  
  exact_lower = QuEST(t, n = lower, method = "exact")$q
  exact_upper = QuEST(t, n = upper, method = "exact")$q
  expect_equal(exact_lower, exact_upper, tolerance = 1e-6)
  
  # By contrast, the discretization of Ledoit and Wolf (2017) jumps
  LW2017_lower = QuEST(t, n = lower, method = "LW2017")$q
  LW2017_upper = QuEST(t, n = upper, method = "LW2017")$q
  expect_gt(max(abs(LW2017_lower - LW2017_upper)), 1e-4)
})


test_that("the Jacobian of QuEST(method = 'exact') agrees with finite differences", {
  finite_differences = function(t, n, h = 1e-6) {
    sapply(seq_along(t), function(k) {
      t_plus = t_minus = t
      t_plus[k] = t[k] + h
      t_minus[k] = t[k] - h
      (QuEST(t_plus, n, method = "exact")$q -
         QuEST(t_minus, n, method = "exact")$q) / (2 * h)
    })
  }
  
  set.seed(1)
  configurations = list(
    list(t = runif(25, 1, 10), n = 50),                    # p < n
    list(t = runif(25, 1, 10), n = 15),                    # p > n
    list(t = c(rep(1, 8), rep(5, 8), 20 + 1:9), n = 3000), # separation
    list(t = rep(c(1, 2), each = 12), n = 40)              # ties
  )
  
  for (config in configurations) {
    result = QuEST(config$t, config$n, jacobian = TRUE, method = "exact")
    J_fd = finite_differences(config$t, config$n)
    
    expect_equal(dim(result$jacobian), c(length(config$t), length(config$t)))
    expect_equal(result$jacobian, J_fd, tolerance = 1e-6)
  }
})


test_that("the Jacobian of QuEST(method = 'exact') satisfies Euler's identity", {
  set.seed(2)
  for (t in list(runif(40, 1, 5), c(rep(0, 5), runif(35, 1, 5)))) {
    for (n in c(60, 20)) {
      result = QuEST(t, n = n, jacobian = TRUE, method = "exact")
      expect_equal(as.vector(result$jacobian %*% t), result$q,
                   tolerance = 1e-10)
    }
  }
  expect_null(QuEST(t, n = 60, method = "exact")$jacobian)
})


test_that("quest_squared_dot_product agrees with Eqs. (8) and (27) of LW 2021", {
  t = rep(c(1, 3, 10), times = c(20, 15, 15))
  
  for (n in c(100, 30)) {
    c = 50 / n
    result = QuEST(t, n = n)
    lambda = result$q
    theta = quest_squared_dot_product(lambda, t = t, n = n)
    
    expect_equal(dim(theta), c(50, 50))
    expect_true(all(theta > 0))
    
    # Eq. (8), with m_F computed from m_{\underline F} = -1 / u
    positive = lambda > 0
    m_lower = - 1 / quest_u_at(lambda[positive], t = t, n = n)
    m_F = (1 - c) / (c * lambda[positive]) + m_lower / c
    theta_8 = c * outer(lambda[positive], t) /
      Mod(outer(1 - c - c * lambda[positive] * m_F, t) - lambda[positive])^2
    expect_equal(theta[positive, ], theta_8, tolerance = 1e-10)
    
    # Inside the support, theta is a density with respect to H: its rows
    # average to 1. This is also true in the null space, by Eq. (25).
    expect_equal(rowMeans(theta), rep(1, 50), tolerance = 1e-6)
    
    if (n < 50) {
      # Eq. (27)
      m0 = 1 / mean(50 / n * t / (1 + t * (- 1 / quest_u0(t, n))))
      expect_equal(theta[1, ], 1 / ((1 - 1 / c) * (1 + m0 * t)),
                   tolerance = 1e-10)
    }
  }
})


test_that("quest_shrinkage_LW2021 does not shrink when Sigma = identity", {
  for (c in c(0.5, 2)) {
    x = seq((1 - sqrt(c))^2, (1 + sqrt(c))^2, length.out = 30)
    if (c > 1) { x = c(0, x) }
    phi = quest_shrinkage_LW2021(x, t = rep(1, 100), n = 100 / c,
                                 type = "invQuad")
    expect_equal(phi, rep(1, length(x)))
  }
})


test_that("quest_shrinkage_LW2021(type = 'invQuad') is between the Frobenius shrinkage and the largest eigenvalue", {
  # By the Cauchy-Schwarz inequality, u' Sigma^2 u / u' Sigma u >= u' Sigma u
  # (Proposition 1 of Ledoit and Wolf (2021)), and the same holds for the
  # estimated versions.
  t = seq(1, 10, length.out = 60)
  for (n in c(120, 40)) {
    lambda = QuEST(t, n = n)$q
    phi = quest_shrinkage_LW2021(lambda, t = t, n = n, type = "invQuad")
    d_frobenius = quest_nonlinear_shrinkage(lambda, t = t, n = n)
    
    expect_true(all(phi >= d_frobenius * (1 - 1e-6)))
    expect_true(all(phi <= max(t)))
    expect_true(all(diff(phi[lambda > 0]) > 0))
  }
})
