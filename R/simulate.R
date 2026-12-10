#' Simulate a firm panel from a translog technology
#'
#' Firms differ in their markup \eqn{\mu_i}, productivity \eqn{\omega_{it}} (an AR(1)), and input
#' prices (an aggregate path, a firm component and an idiosyncratic AR(1)). Capital is chosen one
#' period ahead: \eqn{k_{it}} is the long-run optimum at last year's state (time to build), so that it
#' is predetermined; the variable inputs are then chosen given \eqn{k_{it}} and this year's state.
#' Revenue shares therefore satisfy the share identity \eqn{S_z = (\partial q/\partial x_z)/\mu_i}
#' exactly, and the firm-level price elasticities are known, which is what makes the panel useful for
#' checking the estimator.
#'
#' @param N number of firms.
#' @param years the years of the panel.
#' @param tl a technology from \code{\link{translog_tech}} or \code{\link{translog_tech_ces}}; it is
#'   centred with \code{\link{center_tech}} if its centre is zero.
#' @param mu_mean,mu_sd,mu_range markups are \eqn{1 + \exp(N(\mu_{mean}, \mu_{sd}))}, clipped to
#'   \code{mu_range}.
#' @param phi_omega,sd_omega persistence and innovation s.d. of log productivity.
#' @param w_bar aggregate log input prices (L, E, M, K).
#' @param sd_w_fe s.d. of the firm-specific relative price levels.
#' @param phi_w,sd_w persistence and innovation s.d. of the idiosyncratic price components.
#' @param e_shock a named vector of common log energy-price jumps by year, e.g. \code{c("2022" = 1)}.
#' @param sd_r_target s.d. of target log revenue across firms (firm size).
#' @param kappa speed of capital adjustment (1 = capital is last year's long-run optimum).
#' @param seed random seed.
#' @return A data frame with one row per firm-year: \code{id}, \code{year}, the true \code{mu} and
#'   \code{omega}, log inputs \code{l, e, m, k}, log revenue \code{r}, log prices \code{wl, we, wm, wk},
#'   the wage, energy and materials bills \code{le, ee, me}, revenue shares \code{SL, SE, SM} and the
#'   true elasticities \code{rho_LL, rho_LE, rho_LM, rho_EE, rho_ME}. The technology is attached as
#'   \code{attr(, "tl")}.
#' @examples
#' tl <- translog_tech_ces(rho_ces = -0.3)
#' p <- simulate_translog_panel(N = 50, years = 2015:2020, tl = tl)
#' head(p)
#' @export
simulate_translog_panel <- function(N = 400, years = 2015:2023, tl = translog_tech_ces(),
                                    mu_mean = log(0.35), mu_sd = 0.35, mu_range = c(1.12, 2.0),
                                    phi_omega = 0.8, sd_omega = 0.15,
                                    w_bar = c(L = 0, E = 0, M = 0, K = log(0.12)),
                                    sd_w_fe = c(L = 0.4, E = 1.0, M = 0.4, K = 0.4),
                                    phi_w = 0.6, sd_w = c(L = 0.08, E = 0.20, M = 0.08, K = 0.05),
                                    e_shock = NULL, sd_r_target = 1, kappa = 1, seed = 1) {
  if (!is.null(seed)) set.seed(seed)
  if (all(tl$center == 0)) tl <- center_tech(tl, w_bar = w_bar)
  Tn <- length(years)
  mu_i <- pmin(pmax(1 + exp(stats::rnorm(N, mu_mean, mu_sd)), mu_range[1]), mu_range[2])
  w_fe <- sapply(sd_w_fe, function(s) stats::rnorm(N, 0, s))
  al <- tl$alpha; r_target <- stats::rnorm(N, 0, sd_r_target)
  base <- sapply(mu_i, function(m) sum((al / m) * (log(al) - log(m) - w_bar - tl$center)))
  delta <- -(r_target * (1 - tl$gamma / mu_i) - base) * mu_i / tl$gamma
  w_fe <- w_fe + delta
  om <- matrix(NA_real_, N, Tn); w <- array(NA_real_, c(N, Tn, 4))
  om[, 1] <- stats::rnorm(N, 0, sd_omega / sqrt(1 - phi_omega^2))
  w[, 1, ] <- w_fe + sapply(sd_w, function(s) stats::rnorm(N, 0, s / sqrt(1 - phi_w^2)))
  for (t in seq_len(Tn)[-1]) {
    om[, t] <- phi_omega * om[, t - 1] + stats::rnorm(N, 0, sd_omega)
    w[, t, ] <- (1 - phi_w) * w_fe + phi_w * w[, t - 1, ] + sapply(sd_w, function(s) stats::rnorm(N, 0, s))
  }
  for (t in seq_along(years)) {
    w[, t, ] <- sweep(w[, t, , drop = FALSE], 3, w_bar, "+")[, 1, ]
    ys <- as.character(years[t])
    if (!is.null(e_shock) && ys %in% names(e_shock)) w[, t, 2] <- w[, t, 2] + e_shock[[ys]]
  }
  rows <- vector("list", N * Tn); ii <- 0; nfail <- 0
  for (i in seq_len(N)) {
    k_prev <- NA
    for (t in seq_len(Tn)) {
      lr <- solve_firm(w[i, max(t - 1, 1), ], mu_i[i], om[i, max(t - 1, 1)], tl, free = 1:4)
      k_t <- if (t == 1 || is.na(k_prev)) lr$x[4] else kappa * lr$x[4] + (1 - kappa) * k_prev
      if (!lr$ok || !is.finite(k_t)) { nfail <- nfail + 1; next }
      sr <- solve_firm(w[i, t, ], mu_i[i], om[i, t], tl, k = k_t, free = 1:3)
      if (!sr$ok) nfail <- nfail + 1
      ii <- ii + 1
      rows[[ii]] <- data.frame(
        id = i, year = years[t], mu = mu_i[i], omega = om[i, t],
        l = sr$x[1], e = sr$x[2], m = sr$x[3], k = sr$x[4], r = sr$r,
        wl = w[i, t, 1], we = w[i, t, 2], wm = w[i, t, 3], wk = w[i, t, 4],
        SL = sr$S[1], SE = sr$S[2], SM = sr$S[3],
        rho_LL = sr$rho[1, 1], rho_LE = sr$rho[1, 2], rho_LM = sr$rho[1, 3],
        rho_EE = sr$rho[2, 2], rho_ME = sr$rho[3, 2], ok = sr$ok, soc = sr$soc)
      k_prev <- k_t
    }
  }
  df <- do.call(rbind, rows[seq_len(ii)])
  df <- df[df$ok & df$soc, , drop = FALSE]
  df$le <- exp(df$wl + df$l); df$ee <- exp(df$we + df$e); df$me <- exp(df$wm + df$m)
  df$R <- exp(df$r); df$K <- exp(df$k)
  rownames(df) <- NULL
  attr(df, "tl") <- tl; attr(df, "nfail") <- nfail
  df
}
