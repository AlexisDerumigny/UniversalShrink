
test_that("quest_group_eigenvalues groups the distinct non-zero values", {
  g = quest_group_eigenvalues(c(3, 0, 1, 3, 0, 2))

  expect_equal(g$s, c(1, 2, 3))
  expect_equal(g$w, c(1, 1, 2) / 6)
  expect_equal(g$p0, 2)
  expect_equal(g$p, 6)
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
