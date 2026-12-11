#' Monte Carlo check of the estimator on simulated panels
#'
#' Simulates \code{n_mc} panels from a known technology, estimates each with
#' \code{\link{translog_gmm}} and compares the estimates with the truth: the curvature terms, the
#' persistence of productivity, and selected firm-level elasticities (compared firm-year by firm-year
#' with the true ones from the solver).
#'
#' @param n_mc number of replications.
#' @param N firms per panel.
#' @param years years of the panel.
#' @param tl the technology; its labels are passed on to the estimator.
#' @param norm,lasso,... passed to \code{\link{translog_gmm}}.
#' @param pairs elasticities to report, as pair names (e.g. \code{c("LE", "LL")}); by default the
#'   cross-price elasticity of the first two variable inputs and the own-price elasticity of the first.
#' @param sim_args a list of further arguments for \code{\link{simulate_translog_panel}}.
#' @param seed0 the seed of the first replication (replication \code{j} uses \code{seed0 + j}).
#' @param progress a function called with the replication number (e.g. for a progress bar).
#' @return A list with \code{estimates} (one row per replication: the curvature terms, \code{phi_w},
#'   mean estimated and true elasticities for each pair, their firm-level correlation with the truth,
#'   and the markup correlation), \code{truth}, \code{pairs}, and \code{summary} (bias, s.d. and RMSE).
#' @examples
#' \donttest{
#' tl <- translog_tech_ces(rho_ces = -0.3, A_override = list(LE = -0.01))
#' mc <- mc_translog(n_mc = 3, N = 150, years = 2015:2021, tl = tl)
#' mc$summary
#' }
#' @export
mc_translog <- function(n_mc = 10, N = 300, years = 2015:2022, tl = translog_tech_ces(), norm = tl$inputs,
                        lasso = "off", pairs = NULL, sim_args = list(), seed0 = 100, progress = NULL, ...) {
  fac <- c(tl$inputs, tl$fixed); lay <- par_layout(fac); nV <- lay$nV
  curv <- lay$curv
  truth <- stats::setNames(sapply(curv, function(nm) { p <- split_pair(sub("^a_", "", nm), fac); tl$A[p[1], p[2]] }), curv)
  truth <- c(truth, phi_w = if (is.null(sim_args$phi_omega)) 0.8 else sim_args$phi_omega)
  if (is.null(pairs)) pairs <- c(pname(tl$inputs[1], tl$inputs[2], fac), pname(tl$inputs[1], tl$inputs[1], fac))
  pairs <- sapply(pairs, function(nm) { p <- split_pair(nm, tl$inputs); pname(p[1], p[2], fac) })
  rows <- vector("list", n_mc)
  for (j in seq_len(n_mc)) {
    if (!is.null(progress)) progress(j)
    p <- do.call(simulate_translog_panel, c(list(N = N, years = years, tl = tl, seed = seed0 + j), sim_args))
    fit <- tryCatch(translog_gmm(p, inputs = tl$inputs, fixed = tl$fixed, norm = norm, lasso = lasso, ...), error = function(e) NULL)
    if (is.null(fit)) { rows[[j]] <- data.frame(rep = j, failed = TRUE); next }
    d <- fit$data
    row <- data.frame(rep = j, failed = FALSE, as.list(fit$theta[curv]), phi_w = fit$phi_w, n_curv = fit$n_curv)
    for (pr in pairs) {
      h <- d[[paste0("rho_", pr, "_hat")]]; tr <- d[[paste0("rho_", pr)]]
      row[[paste0("rho_", pr, "_hat")]] <- mean(h, na.rm = TRUE); row[[paste0("rho_", pr, "_true")]] <- mean(tr)
      row[[paste0("cor_rho_", pr)]] <- suppressWarnings(stats::cor(h, tr, use = "complete.obs"))
    }
    row$cor_mu <- suppressWarnings(stats::cor(d$mu_over_gamma_hat, d$mu, use = "complete.obs"))
    row$n_obs <- fit$n_obs; row$J <- fit$J
    rows[[j]] <- row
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
    for (pr in pairs) {
      h <- est[[paste0("rho_", pr, "_hat")]]; tr <- est[[paste0("rho_", pr, "_true")]]
      summ <- rbind(summ, data.frame(parameter = paste0("mean rho_", pr), truth = mean(tr), mean = mean(h),
                                     bias = mean(h - tr), sd = stats::sd(h), rmse = sqrt(mean((h - tr)^2))))
    }
  }
  list(estimates = est, truth = truth, pairs = unname(pairs), summary = summ,
       n_failed = sum(sapply(rows, function(r) isTRUE(r$failed))))
}
