test_that("technology constructors impose homogeneity", {
  tl <- translog_tech_ces(rho_ces = -0.3, A_override = list(LE = -0.01))
  expect_equal(sum(tl$alpha), 1)
  expect_lt(max(abs(rowSums(tl$A))), 1e-12)
  expect_equal(tl$A["L", "E"], -0.01)
  expect_equal(tl$inputs, c("L", "E", "M")); expect_equal(tl$fixed, "K")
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
  fit <- translog_gmm(p)
  expect_s3_class(fit, "translog_fit")
  expect_lt(max(abs(fit$A[1:3, 1:3] - attr(p, "tl")$A[1:3, 1:3])), 0.01)
  expect_gt(cor(fit$data$rho_LE_hat, fit$data$rho_LE), 0.99)
  expect_gt(cor(fit$data$mu_over_gamma_hat, fit$data$mu), 0.99)
  pr <- predict_firm(fit, p)
  expect_equal(nrow(pr), nrow(p))
  expect_true(all(c("rho_LL_hat", "rho_LE_hat", "rho_ME_hat") %in% names(pr)))
})

test_that("any number of variable inputs and any labels work", {
  tl <- translog_tech_ces(c(Lab = .25, Ene = .05, Mat = .35, Srv = .15, Cap = .2), rho_ces = -0.3,
                          A_override = list(Lab_Ene = -0.01))
  expect_equal(tl$A["Lab", "Ene"], -0.01)
  expect_equal(tl$inputs, c("Lab", "Ene", "Mat", "Srv"))
  p <- simulate_translog_panel(N = 120, years = 2015:2020, tl = tl, sd_w_fe = c(Ene = 1), seed = 3)
  expect_true(all(c("lab", "ene", "srv", "cap", "labe", "SSrv", "rho_Lab_Ene", "rho_Srv_Srv") %in% names(p)))
  fit <- translog_gmm(p, inputs = tl$inputs, fixed = "Cap")
  expect_equal(dim(fit$A), c(5, 5))
  expect_lt(max(abs(fit$A[1:4, 1:4] - attr(p, "tl")$A[1:4, 1:4])), 0.01)
  expect_gt(cor(fit$data$rho_Lab_Ene_hat, fit$data$rho_Lab_Ene), 0.99)
  expect_true("a_Lab_Ene" %in% names(fit$theta))
  # explicit column mapping
  q <- p; names(q)[names(q) == "lab"] <- "log_labour"; names(q)[names(q) == "labe"] <- "wagebill"
  fit2 <- translog_gmm(q, inputs = tl$inputs, fixed = "Cap", x = c(Lab = "log_labour"), bill = c(Lab = "wagebill"))
  expect_equal(fit2$A, fit$A)
})

test_that("two variable inputs work", {
  tl <- translog_tech_ces(c(L = .4, E = .1, K = .5), rho_ces = -0.3)
  p <- simulate_translog_panel(N = 120, years = 2015:2020, tl = tl, seed = 4)
  fit <- translog_gmm(p, inputs = c("L", "E"))
  expect_equal(dim(fit$A), c(3, 3))
  expect_lt(max(abs(fit$A[1:2, 1:2] - attr(p, "tl")$A[1:2, 1:2])), 0.01)
})
