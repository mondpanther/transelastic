# ---- internal helpers ---------------------------------------------------------------------------

# Moore-Penrose inverse (as MASS::ginv), so that the package depends on base R only
ginv_ <- function(X, tol = sqrt(.Machine$double.eps)) {
  s <- svd(X); pos <- s$d > max(tol * s$d[1], 0)
  if (!any(pos)) return(array(0, dim(X)[2:1]))
  s$v[, pos, drop = FALSE] %*% ((1 / s$d[pos]) * t(s$u[, pos, drop = FALSE]))
}

.fac <- c("L", "E", "M", "K")
.pairs <- t(utils::combn(4, 2))
.pair_names <- paste0("a_", .fac[.pairs[, 1]], .fac[.pairs[, 2]])
.par_names_full <- c("a_n", paste0("a_", .fac, .fac), .pair_names)   # 1 + 4 + 6 = 11

# lag within a (sorted) group
lag_within <- function(x, g, n = 1) {
  out <- c(rep(NA, n), x[seq_len(length(x) - n)])
  gl <- c(rep(NA, n), g[seq_len(length(g) - n)])
  out[is.na(gl) | gl != g] <- NA
  out
}

# design matrix for one normaliser: columns a_n, a_zz (4), a_zo (6)
design_full <- function(X, lhs, n, xbar = rep(0, 4)) {
  N <- nrow(X); Z <- matrix(0, N, 11, dimnames = list(NULL, .par_names_full))
  Xc <- sweep(X, 2, xbar)
  Z[, "a_n"] <- lhs
  for (z in 1:4) Z[, paste0("a_", .fac[z], .fac[z])] <- 0.5 * X[, z]^2 + (z == n) * lhs * Xc[, z]
  for (p in seq_len(nrow(.pairs))) {
    z <- .pairs[p, 1]; o <- .pairs[p, 2]
    Z[, .pair_names[p]] <- X[, z] * X[, o] + (z == n) * lhs * Xc[, o] + (o == n) * lhs * Xc[, z]
  }
  Z
}

par_names_sys <- function(norm) c(paste0("a_", norm), .par_names_full[-1])

# homogeneity: rows of A sum to zero; free parameters a_n (one per equation) and the six V-block terms
homog_map <- function(norm) {
  full <- par_names_sys(norm); free <- c(paste0("a_", norm), "a_LL", "a_LE", "a_LM", "a_EE", "a_EM", "a_MM")
  H <- matrix(0, length(full), length(free), dimnames = list(full, free))
  for (f in free) H[f, f] <- 1
  H["a_LK", c("a_LL", "a_LE", "a_LM")] <- -1
  H["a_EK", c("a_LE", "a_EE", "a_EM")] <- -1
  H["a_MK", c("a_LM", "a_EM", "a_MM")] <- -1
  H["a_KK", ] <- -(H["a_LK", ] + H["a_EK", ] + H["a_MK", ])
  H
}

A_from_theta <- function(theta) {
  A <- matrix(0, 4, 4, dimnames = list(.fac, .fac))
  for (z in 1:4) A[z, z] <- theta[paste0("a_", .fac[z], .fac[z])]
  for (p in seq_len(nrow(.pairs))) A[.pairs[p, 1], .pairs[p, 2]] <- A[.pairs[p, 2], .pairs[p, 1]] <- theta[.pair_names[p]]
  A
}

# firm-level elasticity matrix from shares and alpha/mu
rho_from_shares <- function(S, AoverMu) {
  Phi <- outer(1:3, 1:3, function(z, o) S[o]) + AoverMu / S - diag(3)
  tryCatch(solve(Phi), error = function(e) matrix(NA_real_, 3, 3))
}

# ---- the estimator ------------------------------------------------------------------------------

#' Translog GMM with first-order conditions substituted in
#'
#' Estimates the curvature of a homogeneous translog revenue function and the persistence of
#' productivity from a firm panel, without estimating output elasticities or a markup: the
#' first-order conditions for the variable inputs replace the first-order coefficients by observed
#' revenue shares and, applied once more, remove the firm-specific markup. What remains is a
#' regression of log capital on observed transformations of revenue, shares and log inputs,
#' \deqn{\Gamma^n_{it}\Big(\tfrac{\alpha_n}{\gamma}+\sum_o\tfrac{\alpha_{no}}{\gamma}x_{o,it}\Big)
#'   = k_{it} - \tfrac12\sum_z\tfrac{\alpha_{zz}}{\gamma}x_{z,it}^2 - \sum_{z<o}\tfrac{\alpha_{zo}}{\gamma}x_{z,it}x_{o,it} + \tfrac{\omega_{it}}{\gamma},}
#' with \eqn{\Gamma^n_{it} = [r_{it} - \sum_{z\in V} S_{z,it}(x_{z,it}-k_{it})]/S_{n,it}} for a
#' normalising variable input \eqn{n}. Productivity is AR(1), \eqn{\omega_{it}=\varphi\omega_{it-1}+\xi_{it}},
#' and after quasi-differencing the lagged right-hand-side variables and pre-determined capital are
#' the instruments. The parameters are linear for given \eqn{\varphi}, which is found by a
#' one-dimensional search; two-step GMM with standard errors clustered by firm. Each normaliser in
#' \code{norm} gives one equation; several are stacked into one system sharing the curvature.
#' Optionally a lasso-type penalty (Caner 2009) on the six curvature terms, with the penalty chosen
#' by a GMM-BIC (Andrews and Lu 2001), decides which terms the data support; the rest are refit by
#' plain GMM (post-lasso).
#'
#' Afterwards the same first-order conditions give each firm-year's markup over marginal cost
#' (up to returns to scale), \eqn{\mu_{it}/\gamma = (\partial q/\partial x_n)/(\gamma S_{n,it})}, and
#' the firm-year's matrix of own- and cross-price elasticities of the variable inputs,
#' \eqn{\rho_{it} = \Phi_{it}^{-1}} with \eqn{\Phi_{zo} = S_o + \alpha_{zo}/(\mu S_z) - 1[z=o]}; \eqn{\gamma}
#' cancels in \eqn{\alpha_{zo}/\mu}, so the elasticities do not depend on returns to scale.
#'
#' @param df a data frame with one row per firm-year and columns \code{id}, \code{year}, log revenue
#'   \code{r}, log inputs \code{l, e, m, k} (labour, energy, materials, capital) and the wage, energy
#'   and materials bills \code{le, ee, me} in the same money units as revenue.
#' @param norm normalising input(s): any of \code{"L", "E", "M"}; several are stacked.
#' @param homog impose homogeneity (rows of the curvature matrix sum to zero).
#' @param year_fe year dummies in each equation.
#' @param phi_range search range for the persistence of productivity; the upper bound stays below 1,
#'   where a degenerate solution (all curvature zero) fits exactly when capital is smooth within firms.
#' @param max_gap longest gap, in years, between a firm-year and its previous observation (rows with a
#'   gap of \code{s} years use \eqn{\varphi^s}).
#' @param share_lambda fraction (in logs) of a firm's permanent difference in its input shares that is
#'   read as technology rather than markup: \eqn{\Gamma^n} and the markup are multiplied by the firm's
#'   mean share to the power \code{share_lambda}. 0 is one technology per sector.
#' @param share_weights weight each firm's rows by its mean share of the normaliser relative to the
#'   median (a firm constant, so the moment conditions are unchanged).
#' @param lasso \code{"off"}, \code{"bic"}, or a numeric penalty.
#' @param concave_min with the lasso: a candidate is admissible only if \eqn{\rho_{LL}<0} for at least
#'   this share of firm-years and the employment-weighted \eqn{\rho_{LE}} is negative; 0 switches the
#'   check off.
#' @param gmm_iter further weight-matrix updates after the two-step estimate.
#' @param id,time column names of the firm and year identifiers.
#' @return An object of class \code{translog_fit}: \code{theta} (the full parameter vector, divided by
#'   \eqn{\gamma}), \code{A} (the curvature matrix), \code{coef} and \code{se} (free parameters incl.
#'   \code{phi_w}), \code{phi_w}, \code{J} (Hansen statistic), \code{n_obs}, \code{n_firms}, \code{n_inst},
#'   \code{data} (the estimation sample with firm-level \code{mu_over_gamma_hat} and
#'   \code{rho_*_hat}), and the settings.
#' @references
#' Caner, M. (2009). Lasso-type GMM estimator. \emph{Econometric Theory} 25, 270-290.
#' Andrews, D.W.K. and Lu, B. (2001). Consistent model and moment selection procedures for GMM
#' estimation. \emph{Journal of Econometrics} 101, 123-164.
#' @examples
#' tl <- translog_tech_ces(rho_ces = -0.3, A_override = list(LE = -0.01))
#' p <- simulate_translog_panel(N = 150, years = 2015:2021, tl = tl, seed = 2)
#' fit <- translog_gmm(p, norm = c("E", "M", "L"))
#' fit
#' round(fit$A, 4); round(attr(p, "tl")$A, 4)
#' @export
translog_gmm <- function(df, norm = "E", homog = TRUE, year_fe = TRUE, phi_range = c(-0.5, 0.95),
                         max_gap = 1, share_lambda = 0, share_weights = FALSE, lasso = "off",
                         concave_min = 0.667, gmm_iter = 0, id = "id", time = "year") {
  stopifnot(all(norm %in% c("L", "E", "M")))
  need <- c(id, time, "r", "l", "e", "m", "k", "le", "ee", "me")
  miss <- setdiff(need, names(df)); if (length(miss)) stop("missing columns: ", paste(miss, collapse = ", "))
  n_idx <- match(norm, .fac); nE <- length(norm)
  d <- as.data.frame(df)
  d$id <- d[[id]]; d$time <- d[[time]]
  d <- d[order(d$id, d$time), ]
  # centre every log at the sample mean (the estimator is then invariant to units; see the paper)
  xbar <- colMeans(d[, c("l", "e", "m", "k", "r")])
  R <- exp(d$r)
  d$l <- d$l - xbar[1]; d$e <- d$e - xbar[2]; d$m <- d$m - xbar[3]; d$k <- d$k - xbar[4]; d$r <- d$r - xbar[5]
  d$SL <- d$le / R; d$SE <- d$ee / R; d$SM <- d$me / R
  d$LHS <- d$r - d$SL * (d$l - d$k) - d$SE * (d$e - d$k) - d$SM * (d$m - d$k)
  fm <- share_lambda
  for (s in c("SL", "SE", "SM")) d[[paste0("fm", s)]] <- stats::ave(d[[s]], d$id)
  d$lhsL <- d$LHS / d$SL * d$fmSL^fm; d$lhsE <- d$LHS / d$SE * d$fmSE^fm; d$lhsM <- d$LHS / d$SM * d$fmSM^fm
  for (v in c("lhsL", "lhsE", "lhsM", "l", "e", "m", "k")) d[[paste0("L1", v)]] <- lag_within(d[[v]], d$id)
  d$gap <- d$time - lag_within(d$time, d$id)
  d <- d[!is.na(d$L1lhsM) & d$gap >= 1 & d$gap <= max_gap, ]
  if (nrow(d) < 30) stop("too few usable firm-years (", nrow(d), ")")
  X <- as.matrix(d[, c("l", "e", "m", "k")]); LX <- as.matrix(d[, c("L1l", "L1e", "L1m", "L1k")])
  N <- nrow(d); cl <- d$id
  yk <- X[, 4]; Lyk <- LX[, 4]
  Dn <- if (year_fe && length(unique(d$time)) > 1) stats::model.matrix(~ factor(d$time)) else matrix(1, N, 1)
  LXc <- LX; kc <- yk
  # instruments: year dummies, lagged lhs (filled per equation), lagged inputs, capital and its products, squares, cross-products
  Wn <- cbind(Dn, NA, LXc, kc, kc * LXc[, 1:3], kc^2, LXc[, 1:3]^2, LXc[, 1] * LXc[, 2], LXc[, 1] * LXc[, 3],
              LXc[, 2] * LXc[, 3], LXc[, 4]^2, LXc[, 4] * LXc[, 1:3]); i_lhs <- ncol(Dn) + 1
  Zs <- LZs <- Ds <- Ws <- list(); nZ <- length(par_names_sys(norm))
  put <- function(Zf, j) { Z <- matrix(0, N, nZ, dimnames = list(NULL, par_names_sys(norm))); Z[, paste0("a_", norm[j])] <- Zf[, "a_n"]; Z[, .par_names_full[-1]] <- Zf[, -1]; Z }
  for (j in seq_len(nE)) {
    lhs <- d[[paste0("lhs", norm[j])]]; L1lhs <- d[[paste0("L1lhs", norm[j])]]
    Zs[[j]] <- put(design_full(X, lhs, n_idx[j]), j); LZs[[j]] <- put(design_full(LX, L1lhs, n_idx[j]), j)
    Dj <- matrix(0, N, nE * ncol(Dn)); Dj[, (j - 1) * ncol(Dn) + seq_len(ncol(Dn))] <- Dn; Ds[[j]] <- Dj
    Wj <- Wn; Wj[, i_lhs] <- L1lhs
    Wb <- matrix(0, N, nE * ncol(Wn)); Wb[, (j - 1) * ncol(Wn) + seq_len(ncol(Wn))] <- Wj; Ws[[j]] <- Wb
  }
  Z <- do.call(rbind, Zs); LZ <- do.call(rbind, LZs); D <- do.call(rbind, Ds); W <- do.call(rbind, Ws)
  w_sd <- apply(W, 2, stats::sd); w_sd[!is.finite(w_sd) | w_sd == 0] <- 1; W <- sweep(W, 2, w_sd, "/")
  qrW <- qr(W); if (qrW$rank < ncol(W)) W <- W[, sort(qrW$pivot[seq_len(qrW$rank)]), drop = FALSE]
  yks <- rep(yk, nE); Lyks <- rep(Lyk, nE); cls <- rep(cl, nE); gaps <- rep(d$gap, nE)
  if (homog) { H <- homog_map(norm); Z <- Z %*% H; LZ <- LZ %*% H }
  if (share_weights) {
    ws <- unlist(lapply(seq_len(nE), function(j) { s <- d[[paste0("fmS", norm[j])]]; s / stats::median(s) }))
    Z <- Z * ws; LZ <- LZ * ws; D <- D * ws; yks <- yks * ws; Lyks <- Lyks * ws
  }
  nb <- ncol(Z); keep <- seq_len(nb)
  inv <- function(S) tryCatch(solve(S), error = function(e) ginv_(S))
  fit_lin <- function(phi, Om, keep = seq_len(nb)) {
    ph <- phi^gaps
    Xr <- cbind(Z[, keep, drop = FALSE] - ph * LZ[, keep, drop = FALSE], D)
    yr <- yks - ph * Lyks
    A <- t(Xr) %*% W
    M <- A %*% Om %*% t(A); v <- A %*% Om %*% (t(W) %*% yr)
    b <- tryCatch(solve(M, v), error = function(e) ginv_(M) %*% v)
    u <- drop(Xr %*% b - yr)
    list(b = drop(b), u = u, Xr = Xr, J = drop(t(t(W) %*% u) %*% Om %*% (t(W) %*% u)) / N)
  }
  S_cluster <- function(u) { g <- rowsum(W * u, cls); crossprod(g) / N }
  Om1 <- inv(crossprod(W) / N)
  two_step <- function(keep) {
    phi1 <- stats::optimize(function(r) fit_lin(r, Om1, keep)$J, phi_range)$minimum
    Om2 <- inv(S_cluster(fit_lin(phi1, Om1, keep)$u))
    phi2 <- stats::optimize(function(r) fit_lin(r, Om2, keep)$J, phi_range)$minimum
    f <- c(fit_lin(phi2, Om2, keep), list(phi = phi2, Om = Om2, keep = keep))
    if (gmm_iter > 0) for (it in seq_len(gmm_iter)) {
      Om_i <- inv(S_cluster(f$u))
      phi_i <- stats::optimize(function(r) fit_lin(r, Om_i, keep)$J, phi_range)$minimum
      f_i <- c(fit_lin(phi_i, Om_i, keep), list(phi = phi_i, Om = Om_i, keep = keep))
      done <- max(abs(c(f_i$b - f$b, f_i$phi - f$phi))) < 1e-6
      f <- f_i
      if (done) break
    }
    f
  }
  f2 <- two_step(keep)
  lasso_lambda <- NA_real_
  pen <- grepl("^a_[LEMK][LEMK]$", colnames(Z))
  if (!identical(lasso, "off") && !is.null(lasso)) {
    penv <- c(pen, rep(FALSE, ncol(D)))
    Xs <- f2$Xr
    sc <- apply(Xs[, which(pen), drop = FALSE], 2, stats::sd)
    Xs[, which(pen)] <- sweep(Xs[, which(pen), drop = FALSE], 2, sc, "/")
    yr <- yks - f2$phi^gaps * Lyks
    A <- t(Xs) %*% W %*% f2$Om
    M <- A %*% t(W) %*% Xs / N
    cc <- drop(A %*% (t(W) %*% yr)) / N
    cd_lasso <- function(lam, b) {
      for (it in 1:500) {
        b0 <- b
        for (j in seq_along(b)) {
          u <- cc[j] - sum(M[j, -j] * b[-j])
          b[j] <- if (penv[j]) sign(u) * max(abs(u) - lam / 2, 0) / M[j, j] else u / M[j, j]
        }
        if (max(abs(b - b0)) < 1e-9) break
      }
      b
    }
    b_un <- cd_lasso(0, rep(0, length(cc)))
    lam_max <- 2 * max(abs(cc[penv] - drop(M[penv, , drop = FALSE] %*% b_un) + diag(M)[penv] * b_un[penv]))
    grid <- if (identical(lasso, "bic")) lam_max * 10^seq(0, -3, length.out = 31) else as.numeric(lasso)
    sel <- lapply(grid, function(lam) { b <- cd_lasso(lam, b_un); which(!pen | abs(b[seq_len(nb)]) > 1e-8) })
    if (identical(lasso, "bic")) {
      cands <- unique(c(unique(sel), list(which(!pen))))
      n_f <- length(unique(cl))
      Sm <- as.matrix(d[, c("SL", "SE", "SM")]); Sn <- d[[paste0("S", norm[1])]]
      concave_share <- function(b_k, k) {
        bf <- rep(0, nb); bf[k] <- b_k[seq_along(k)]
        th <- if (homog) drop(homog_map(norm) %*% bf) else bf
        names(th) <- par_names_sys(norm)
        A4 <- A_from_theta(th)
        g <- (th[paste0("a_", norm[1])] + drop(X %*% A4[n_idx[1], ])) * d[[paste0("fmS", norm[1])]]^fm
        rr <- t(sapply(seq_len(N), function(i) {
          if (!is.finite(g[i]) || g[i] <= 0) return(c(NA, NA))
          rh <- rho_from_shares(Sm[i, ], A4[1:3, 1:3] * Sn[i] / g[i])
          c(rh[1, 1], rh[1, 2])
        }))
        wL <- exp(X[, 1] + xbar[1])
        if (sum(wL * rr[, 2], na.rm = TRUE) >= 0) return(0)
        mean(is.finite(rr[, 1]) & rr[, 1] < 0)
      }
      ok <- logical(length(cands)); bic <- rep(Inf, length(cands))
      for (i in seq_along(cands)) {
        k <- cands[[i]]
        phi_k <- stats::optimize(function(r) fit_lin(r, f2$Om, k)$J, phi_range)$minimum
        fk <- fit_lin(phi_k, f2$Om, k)
        ok[i] <- concave_min <= 0 || concave_share(fk$b, k) >= concave_min
        bic[i] <- fk$J + sum(pen[k]) * log(n_f)
      }
      if (any(ok)) bic[!ok] <- Inf
      f_new <- NULL
      for (i in order(bic)) {
        if (!is.finite(bic[i])) break
        k <- cands[[i]]
        fk <- if (length(k) < nb) two_step(k) else f2
        if (concave_min <= 0 || concave_share(fk$b, k) >= concave_min || sum(pen[k]) == 0) { f_new <- fk; keep <- k; break }
      }
      if (is.null(f_new)) { keep <- which(!pen); f_new <- two_step(keep) }
      f2 <- f_new
      lasso_lambda <- grid[match(list(keep), sel)]
    } else {
      keep <- sel[[1]]; lasso_lambda <- grid
      if (length(keep) < nb) f2 <- two_step(keep)
    }
  }
  phi2 <- f2$phi; Om2 <- f2$Om; keep <- f2$keep
  nk <- length(keep)
  u_lag <- drop(LZ[, keep, drop = FALSE] %*% f2$b[1:nk] - Lyks) * gaps * phi2^(gaps - 1)
  G <- t(W) %*% cbind(f2$Xr, -u_lag) / N
  V <- inv(t(G) %*% Om2 %*% G) / N
  sv <- sqrt(pmax(diag(V), 0))
  b_full <- rep(0, nb); b_full[keep] <- f2$b[1:nk]
  se_b <- rep(NA_real_, nb); se_b[keep] <- sv[1:nk]
  psi <- c(b_full, f2$b[-(1:nk)], phi_w = phi2)
  se <- c(se_b, sv[-(1:nk)])
  names(psi) <- c(colnames(Z), paste0("D", seq_len(ncol(D))), "phi_w"); names(se) <- names(psi)
  theta_full <- if (homog) drop(homog_map(norm) %*% b_full) else b_full
  names(theta_full) <- par_names_sys(norm)
  A_hat <- A_from_theta(theta_full)
  # firm-level markups and elasticities on the estimation sample
  for (j in seq_len(nE)) {
    g_j <- theta_full[paste0("a_", norm[j])] + drop(X %*% A_hat[n_idx[j], ])
    d[[paste0("mu_over_gamma_hat_", norm[j])]] <- g_j / d[[paste0("S", norm[j])]] * d[[paste0("fmS", norm[j])]]^fm
  }
  d$mu_over_gamma_hat <- d[[paste0("mu_over_gamma_hat_", norm[1])]]
  g_hat <- d$mu_over_gamma_hat * d[[paste0("S", norm[1])]]; Sn <- d[[paste0("S", norm[1])]]
  rho_hat <- t(sapply(seq_len(N), function(i) {
    rh <- rho_from_shares(c(d$SL[i], d$SE[i], d$SM[i]), A_hat[1:3, 1:3] * Sn[i] / g_hat[i])
    c(rho_LL_hat = rh[1, 1], rho_LE_hat = rh[1, 2], rho_LM_hat = rh[1, 3], rho_EE_hat = rh[2, 2], rho_ME_hat = rh[3, 2])
  }))
  d <- cbind(d, rho_hat)
  d$l <- d$l + xbar[1]; d$e <- d$e + xbar[2]; d$m <- d$m + xbar[3]; d$k <- d$k + xbar[4]; d$r <- d$r + xbar[5]
  drop_cols <- c("LHS", grep("^(L1|fm|lhs)", names(d), value = TRUE), "gap")
  d <- d[, setdiff(names(d), drop_cols)]
  structure(list(theta = theta_full, A = A_hat, coef = psi, se = se, phi_w = phi2, J = f2$J, n_obs = N,
                 n_firms = length(unique(cl)), n_inst = ncol(W), n_eq = nE, norm = norm, homog = homog,
                 xbar = xbar, share_lambda = share_lambda, share_weights = share_weights,
                 lasso = lasso, lasso_lambda = lasso_lambda,
                 n_curv = sum(pen[keep]), data = d, call = match.call()),
            class = "translog_fit")
}

#' @export
print.translog_fit <- function(x, digits = 4, ...) {
  cat("Translog GMM with first-order conditions substituted in\n")
  cat(sprintf("  equations: %s   firm-years: %d   firms: %d   instruments: %d   Hansen J: %.2f\n",
              paste(x$norm, collapse = "+"), x$n_obs, x$n_firms, x$n_inst, x$J))
  cat(sprintf("  productivity persistence phi: %.3f\n", x$phi_w))
  if (!identical(x$lasso, "off")) cat(sprintf("  lasso: %d of 6 curvature terms kept\n", x$n_curv))
  cat("\nCurvature (alpha_zo / gamma), variable inputs:\n")
  print(round(x$A[1:3, 1:3], digits))
  cat("\nFirm-level medians: mu/gamma =", round(stats::median(x$data$mu_over_gamma_hat, na.rm = TRUE), 3),
      "  rho_LL =", round(stats::median(x$data$rho_LL_hat, na.rm = TRUE), 3),
      "  rho_LE =", round(stats::median(x$data$rho_LE_hat, na.rm = TRUE), 4), "\n")
  invisible(x)
}

#' Coefficient table of a translog fit
#'
#' @param fit a \code{translog_fit}.
#' @return A data frame with the free parameters, standard errors and t-ratios.
#' @export
coef_table <- function(fit) {
  nm <- names(fit$coef); keep <- !grepl("^D[0-9]+$", nm)
  data.frame(parameter = nm[keep], estimate = unname(fit$coef[keep]), se = unname(fit$se[keep]),
             t = unname(fit$coef[keep] / fit$se[keep]), row.names = NULL)
}

#' Markups and elasticities for any firm-year
#'
#' Applies the estimated parameters to new firm-years of the same sector: only the shares and the log
#' inputs are needed, so years without a usable lag get their elasticities too.
#' @param fit a \code{translog_fit}.
#' @param df a data frame with the columns used in \code{\link{translog_gmm}}.
#' @param id column name of the firm identifier.
#' @return \code{df} with \code{mu_over_gamma_hat} and \code{rho_*_hat} added.
#' @export
predict_firm <- function(fit, df, id = "id") {
  d <- as.data.frame(df)
  R <- exp(d$r); d$SL <- d$le / R; d$SE <- d$ee / R; d$SM <- d$me / R
  fm <- fit$share_lambda
  for (s in c("SL", "SE", "SM")) d[[paste0("fm", s)]] <- stats::ave(d[[s]], d[[id]])
  X <- as.matrix(d[, c("l", "e", "m", "k")]); Xc <- sweep(X, 2, fit$xbar[1:4])
  n <- fit$norm[1]
  g <- fit$theta[paste0("a_", n)] + drop(Xc %*% fit$A[match(n, .fac), ])
  d$mu_over_gamma_hat <- g / d[[paste0("S", n)]] * d[[paste0("fmS", n)]]^fm
  Sn <- d[[paste0("S", n)]]; g_hat <- d$mu_over_gamma_hat * Sn
  rho <- t(sapply(seq_len(nrow(d)), function(i) {
    rh <- rho_from_shares(c(d$SL[i], d$SE[i], d$SM[i]), fit$A[1:3, 1:3] * Sn[i] / g_hat[i])
    c(rho_LL_hat = rh[1, 1], rho_LE_hat = rh[1, 2], rho_LM_hat = rh[1, 3], rho_EE_hat = rh[2, 2], rho_ME_hat = rh[3, 2])
  }))
  d <- cbind(d, rho)
  d[, setdiff(names(d), grep("^fm", names(d), value = TRUE))]
}
