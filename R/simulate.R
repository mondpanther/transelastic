#' Simulate a firm panel from a translog technology
#'
#' Firms differ in their markup \eqn{\mu_i}, productivity \eqn{\omega_{it}} (an AR(1)), and input
#' prices (an aggregate path, a firm component and an idiosyncratic AR(1)). The quasi-fixed input is
#' chosen one period ahead: \eqn{k_{it}} is the long-run optimum at last year's state (time to
#' build), so that it is predetermined; the variable inputs are then chosen given \eqn{k_{it}} and
#' this year's state. Revenue shares therefore satisfy the share identity
#' \eqn{S_z = (\partial q/\partial x_z)/\mu_i} exactly, and the firm-level price elasticities are
#' known, which is what makes the panel useful for checking the estimator.
#'
#' Column names follow the technology's labels (see \code{\link{translog_tech}}): for an input with
#' label \code{Z} the log quantity is \code{tolower("Z")}, the log price \code{"w"} followed by it,
#' the bill (price times quantity) is the lower-case label followed by \code{"e"}, and the revenue
#' share \code{"S"} followed by the label; elasticities are \code{rho_zo} (\code{rho_z_o} for
#' multi-letter labels). With the default labels this gives \code{l, e, m, k}, \code{wl, we, wm, wk},
#' \code{le, ee, me}, \code{SL, SE, SM} and \code{rho_LL, rho_LE, ...}.
#'
#' @param N number of firms.
#' @param years the years of the panel.
#' @param tl a technology from \code{\link{translog_tech}} or \code{\link{translog_tech_ces}}; it is
#'   centred with \code{\link{center_tech}} if its centre is zero.
#' @param mu_mean,mu_sd,mu_range markups are \eqn{1 + \exp(N(\mu_{mean}, \mu_{sd}))}, clipped to
#'   \code{mu_range}.
#' @param phi_omega,sd_omega persistence and innovation s.d. of log productivity.
#' @param w_bar aggregate log input prices: one value, one per input, or a named vector; inputs not
#'   named get 0 (the quasi-fixed input \code{log(0.12)}).
#' @param sd_w_fe s.d. of the firm-specific relative price levels: one value, one per input, or a
#'   named vector (inputs not named get 0.4). The default gives an input labelled \code{E} a s.d. of 1.
#' @param phi_w,sd_w persistence and innovation s.d. of the idiosyncratic price components; \code{sd_w}
#'   as \code{sd_w_fe} (inputs not named get 0.08; the default gives \code{E} 0.2 and \code{K} 0.05).
#' @param w_shock common log price jumps by input and year, a named list of named vectors, e.g.
#'   \code{list(E = c("2022" = 1))}.
#' @param sd_r_target s.d. of target log revenue across firms (firm size).
#' @param kappa speed of adjustment of the quasi-fixed input (1 = last year's long-run optimum).
#' @param seed random seed.
#' @return A data frame with one row per firm-year: \code{id}, \code{year}, the true \code{mu} and
#'   \code{omega}, log inputs, log revenue \code{r}, log prices, bills, revenue shares and the true
#'   elasticity matrix of the variable inputs, named as described above. The technology is attached
#'   as \code{attr(, "tl")}.
#' @examples
#' tl <- translog_tech_ces(rho_ces = -0.3)
#' p <- simulate_translog_panel(N = 50, years = 2015:2020, tl = tl)
#' head(p)
#' @export
simulate_translog_panel <- function(N = 400, years = 2015:2023, tl = translog_tech_ces(),
                                    mu_mean = log(0.35), mu_sd = 0.35, mu_range = c(1.12, 2.0),
                                    phi_omega = 0.8, sd_omega = 0.15,
                                    w_bar = NULL, sd_w_fe = c(E = 1.0),
                                    phi_w = 0.6, sd_w = c(E = 0.20, K = 0.05),
                                    w_shock = NULL, sd_r_target = 1, kappa = 1, seed = 1) {
  if (!is.null(seed)) set.seed(seed)
  fac <- c(tl$inputs, tl$fixed); nF <- length(fac); nV <- nF - 1; lo <- tolower(fac)
  w0 <- default_w_bar(tl)
  w_bar <- if (is.null(w_bar)) w0 else { w <- fill_by_label(w_bar, fac, NA, "w_bar"); w[is.na(w)] <- w0[is.na(w)]; w }
  sd_w_fe <- fill_by_label(sd_w_fe, fac, 0.4, "sd_w_fe", strict = !missing(sd_w_fe))
  sd_w <- fill_by_label(sd_w, fac, 0.08, "sd_w", strict = !missing(sd_w))
  if (all(tl$center == 0)) tl <- center_tech(tl, w_bar = w_bar)
  Tn <- length(years)
  mu_i <- pmin(pmax(1 + exp(stats::rnorm(N, mu_mean, mu_sd)), mu_range[1]), mu_range[2])
  w_fe <- sapply(sd_w_fe, function(s) stats::rnorm(N, 0, s))
  al <- tl$alpha; r_target <- stats::rnorm(N, 0, sd_r_target)
  base <- sapply(mu_i, function(m) sum((al / m) * (log(al) - log(m) - w_bar - tl$center)))
  delta <- -(r_target * (1 - tl$gamma / mu_i) - base) * mu_i / tl$gamma
  w_fe <- w_fe + delta
  om <- matrix(NA_real_, N, Tn); w <- array(NA_real_, c(N, Tn, nF))
  om[, 1] <- stats::rnorm(N, 0, sd_omega / sqrt(1 - phi_omega^2))
  w[, 1, ] <- w_fe + sapply(sd_w, function(s) stats::rnorm(N, 0, s / sqrt(1 - phi_w^2)))
  for (t in seq_len(Tn)[-1]) {
    om[, t] <- phi_omega * om[, t - 1] + stats::rnorm(N, 0, sd_omega)
    w[, t, ] <- (1 - phi_w) * w_fe + phi_w * w[, t - 1, ] + sapply(sd_w, function(s) stats::rnorm(N, 0, s))
  }
  for (t in seq_along(years)) {
    w[, t, ] <- sweep(w[, t, , drop = FALSE], 3, w_bar, "+")[, 1, ]
    ys <- as.character(years[t])
    for (z in names(w_shock)) {
      j <- match(z, fac); if (is.na(j)) stop("w_shock: unknown input label ", z)
      if (ys %in% names(w_shock[[z]])) w[, t, j] <- w[, t, j] + w_shock[[z]][[ys]]
    }
  }
  rho_names <- as.vector(t(outer(tl$inputs, tl$inputs, function(z, o) paste0("rho_", pname(z, o, fac)))))
  rows <- vector("list", N * Tn); ii <- 0; nfail <- 0
  for (i in seq_len(N)) {
    k_prev <- NA
    for (t in seq_len(Tn)) {
      lr <- solve_firm(w[i, max(t - 1, 1), ], mu_i[i], om[i, max(t - 1, 1)], tl, free = seq_len(nF))
      k_t <- if (t == 1 || is.na(k_prev)) lr$x[nF] else kappa * lr$x[nF] + (1 - kappa) * k_prev
      if (!lr$ok || !is.finite(k_t)) { nfail <- nfail + 1; next }
      sr <- solve_firm(w[i, t, ], mu_i[i], om[i, t], tl, k = k_t, free = seq_len(nV))
      if (!sr$ok) nfail <- nfail + 1
      ii <- ii + 1
      row <- c(id = i, year = years[t], mu = mu_i[i], omega = om[i, t],
               stats::setNames(sr$x, lo), r = sr$r,
               stats::setNames(w[i, t, ], paste0("w", lo)),
               stats::setNames(sr$S, paste0("S", tl$inputs)),
               stats::setNames(as.vector(t(sr$rho)), rho_names),
               ok = sr$ok, soc = sr$soc)
      rows[[ii]] <- row
      k_prev <- k_t
    }
  }
  df <- as.data.frame(do.call(rbind, rows[seq_len(ii)]))
  df$ok <- df$ok > 0; df$soc <- df$soc > 0
  df <- df[df$ok & df$soc, , drop = FALSE]
  for (j in seq_len(nV)) df[[paste0(lo[j], "e")]] <- exp(df[[paste0("w", lo[j])]] + df[[lo[j]]])
  df$R <- exp(df$r); if (fac[nF] != lo[nF]) df[[fac[nF]]] <- exp(df[[lo[nF]]])
  rownames(df) <- NULL
  attr(df, "tl") <- tl; attr(df, "nfail") <- nfail
  df
}
