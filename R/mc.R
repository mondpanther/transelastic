#' Monte Carlo check of the estimator on simulated panels
#'
#' Simulates \code{n_mc} panels from a known technology, estimates each with
#' \code{\link{translog_gmm}} and compares the estimates with the truth: the six curvature terms,
#' the persistence of productivity, and the firm-level labour-energy and own-price elasticities
#' (compared firm-year by firm-year with the true ones from the solver).
#'
#' @param n_mc number of replications.
#' @param N firms per panel.
#' @param years years of the panel.
#' @param tl the technology.
#' @param norm,lasso,... passed to \code{\link{translog_gmm}}.
#' @param sim_args a list of further arguments for \code{\link{simulate_translog_panel}}.
#' @param seed0 the seed of the first replication (replication \code{j} uses \code{seed0 + j}).
#' @param progress a function called with the replication number (e.g. for a progress bar).
#' @return A list with \code{estimates} (one row per replication: the six curvature terms,
#'   \code{phi_w}, mean estimated and true \eqn{\rho_{LE}} and \eqn{\rho_{LL}}, the correlation of
#'   the firm-level estimates with the truth, and the markup correlation), \code{truth}, and
#'   \code{summary} (bias, s.d. and RMSE of each parameter).
#' @examples
#' \donttest{
#' tl <- translog_tech_ces(rho_ces = -0.3, A_override = list(LE = -0.01))
#' mc <- mc_translog(n_mc = 3, N = 150, years = 2015:2021, tl = tl)
#' mc$summary
#' }
#' @export
mc_translog <- function(n_mc = 10, N = 300, years = 2015:2022, tl = translog_tech_ces(), norm = c("E", "M", "L"),
                        lasso = "off", sim_args = list(), seed0 = 100, progress = NULL, ...) {
  curv <- c("a_LL", "a_LE", "a_EE", "a_LM", "a_EM", "a_MM")
  truth <- c(a_LL = tl$A[1, 1], a_LE = tl$A[1, 2], a_EE = tl$A[2, 2], a_LM = tl$A[1, 3], a_EM = tl$A[2, 3], a_MM = tl$A[3, 3],
             phi_w = if (is.null(sim_args$phi_omega)) 0.8 else sim_args$phi_omega)
  rows <- vector("list", n_mc)
  for (j in seq_len(n_mc)) {
    if (!is.null(progress)) progress(j)
    p <- do.call(simulate_translog_panel, c(list(N = N, years = years, tl = tl, seed = seed0 + j), sim_args))
    fit <- tryCatch(translog_gmm(p, norm = norm, lasso = lasso, ...), error = function(e) NULL)
    if (is.null(fit)) { rows[[j]] <- data.frame(rep = j, failed = TRUE); next }
    d <- fit$data
    rows[[j]] <- data.frame(rep = j, failed = FALSE,
      as.list(fit$theta[curv]), phi_w = fit$phi_w, n_curv = fit$n_curv,
      rho_LE_hat = mean(d$rho_LE_hat, na.rm = TRUE), rho_LE_true = mean(d$rho_LE),
      rho_LL_hat = mean(d$rho_LL_hat, na.rm = TRUE), rho_LL_true = mean(d$rho_LL),
      cor_rho_LE = suppressWarnings(stats::cor(d$rho_LE_hat, d$rho_LE, use = "complete.obs")),
      cor_rho_LL = suppressWarnings(stats::cor(d$rho_LL_hat, d$rho_LL, use = "complete.obs")),
      cor_mu = suppressWarnings(stats::cor(d$mu_over_gamma_hat, d$mu, use = "complete.obs")),
      n_obs = fit$n_obs, J = fit$J)
  }
  est <- do.call(rbind, lapply(rows, function(r) { if (isTRUE(r$failed)) NULL else r }))
  summ <- NULL
  if (!is.null(est) && nrow(est)) {
    pars <- c(curv, "phi_w")
    summ <- data.frame(parameter = pars, truth = unname(truth[pars]),
                       mean = sapply(pars, function(p) mean(est[[p]])),
                       bias = sapply(pars, function(p) mean(est[[p]]) - truth[[p]]),
                       sd = sapply(pars, function(p) stats::sd(est[[p]])),
                       rmse = sapply(pars, function(p) sqrt(mean((est[[p]] - truth[[p]])^2))), row.names = NULL)
    summ <- rbind(summ, data.frame(parameter = c("mean rho_LE", "mean rho_LL"),
                                   truth = c(mean(est$rho_LE_true), mean(est$rho_LL_true)),
                                   mean = c(mean(est$rho_LE_hat), mean(est$rho_LL_hat)),
                                   bias = c(mean(est$rho_LE_hat - est$rho_LE_true), mean(est$rho_LL_hat - est$rho_LL_true)),
                                   sd = c(stats::sd(est$rho_LE_hat), stats::sd(est$rho_LL_hat)),
                                   rmse = c(sqrt(mean((est$rho_LE_hat - est$rho_LE_true)^2)), sqrt(mean((est$rho_LL_hat - est$rho_LL_true)^2)))))
  }
  list(estimates = est, truth = truth, summary = summ, n_failed = sum(sapply(rows, function(r) isTRUE(r$failed))))
}
