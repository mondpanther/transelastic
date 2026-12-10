test_that("technology constructors impose homogeneity", {
  tl <- translog_tech_ces(rho_ces = -0.3, A_override = list(LE = -0.01))
  expect_equal(sum(tl$alpha), 1)
  expect_lt(max(abs(rowSums(tl$A))), 1e-12)
  expect_equal(tl$A["L", "E"], -0.01)
})

test_that("the solver satisfies the share identity", {
  tl <- center_tech(translog_tech_ces())
  s <- solve_firm(w = c(0, 0, 0, log(0.12)), mu = 1.3, omega = 0, tl = tl, free = 1:4)
  expect_true(s$ok)
  expect_lt(max(abs(s$S - s$dq[1:4] / 1.3)), 1e-8)
})

test_that("the estimator recovers the curvature on a simulated panel", {
  tl <- translog_tech_ces(rho_ces = -0.3, A_override = list(LE = -0.01))
  p <- simulate_translog_panel(N = 120, years = 2015:2020, tl = tl, seed = 3)
  fit <- translog_gmm(p, norm = c("E", "M", "L"))
  expect_s3_class(fit, "translog_fit")
  expect_lt(max(abs(fit$A[1:3, 1:3] - attr(p, "tl")$A[1:3, 1:3])), 0.01)
  expect_gt(cor(fit$data$rho_LE_hat, fit$data$rho_LE), 0.99)
  expect_gt(cor(fit$data$mu_over_gamma_hat, fit$data$mu), 0.99)
  pr <- predict_firm(fit, p)
  expect_equal(nrow(pr), nrow(p))
})
