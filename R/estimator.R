# ---- internal helpers ---------------------------------------------------------------------------

# Moore-Penrose inverse (as MASS::ginv), so that the package depends on base R only
ginv_ <- function(X, tol = sqrt(.Machine$double.eps)) {
  s <- svd(X); pos <- s$d > max(tol * s$d[1], 0)
  if (!any(pos)) return(array(0, dim(X)[2:1]))
  s$v[, pos, drop = FALSE] %*% ((1 / s$d[pos]) * t(s$u[, pos, drop = FALSE]))
}

# lag within a (sorted) group
lag_within <- function(x, g, n = 1) {
  out <- c(rep(NA, n), x[seq_len(length(x) - n)])
  gl <- c(rep(NA, n), g[seq_len(length(g) - n)])
  out[is.na(gl) | gl != g] <- NA
  out
}

# the parameter layout for a set of labels fac = c(variable inputs, fixed input)
par_layout <- function(fac) {
  nF <- length(fac); nV <- nF - 1
  pairs <- t(utils::combn(nF, 2))
  pair_names <- paste0("a_", pname(fac[pairs[, 1]], fac[pairs[, 2]], fac))
  diag_names <- paste0("a_", pname(fac, fac, fac))
  full <- c("a_n", diag_names, pair_names)                      # one design-matrix layout per equation
  vpairs <- pairs[pairs[, 1] <= nV & pairs[, 2] <= nV, , drop = FALSE]
  curv <- c(diag_names[1:nV], paste0("a_", pname(fac[vpairs[, 1]], fac[vpairs[, 2]], fac)))   # free curvature terms
  list(fac = fac, nF = nF, nV = nV, pairs = pairs, pair_names = pair_names, diag_names = diag_names,
       full = full, curv = curv)
}

# design matrix for one normaliser: columns a_n, a_zz (nF), a_zo (nF choose 2)
design_full <- function(X, lhs, n, lay, xbar = rep(0, lay$nF)) {
  N <- nrow(X); Z <- matrix(0, N, length(lay$full), dimnames = list(NULL, lay$full))
  Xc <- sweep(X, 2, xbar)
  Z[, "a_n"] <- lhs
  for (z in seq_len(lay$nF)) Z[, lay$diag_names[z]] <- 0.5 * X[, z]^2 + (z == n) * lhs * Xc[, z]
  for (p in seq_len(nrow(lay$pairs))) {
    z <- lay$pairs[p, 1]; o <- lay$pairs[p, 2]
    Z[, lay$pair_names[p]] <- X[, z] * X[, o] + (z == n) * lhs * Xc[, o] + (o == n) * lhs * Xc[, z]
  }
  Z
}

par_names_sys <- function(norm, lay) c(paste0("a_", norm), lay$full[-1])

# homogeneity: rows of A sum to zero; free parameters a_n (one per equation) and the variable-input block
homog_map <- function(norm, lay) {
  full <- par_names_sys(norm, lay); free <- c(paste0("a_", norm), lay$curv)
  H <- matrix(0, length(full), length(free), dimnames = list(full, free))
  for (f in free) H[f, f] <- 1
  fac <- lay$fac; nV <- lay$nV; K <- fac[lay$nF]
  for (z in seq_len(nV)) {
    row_terms <- sapply(seq_len(nV), function(o) paste0("a_", pname(fac[min(z, o)], fac[max(z, o)], fac)))
    H[paste0("a_", pname(fac[z], K, fac)), row_terms] <- -1
  }
  H[paste0("a_", pname(K, K, fac)), ] <- -colSums(H[paste0("a_", pname(fac[1:nV], K, fac)), , drop = FALSE])
  H
}

A_from_theta <- function(theta, lay) {
  fac <- lay$fac; A <- matrix(0, lay$nF, lay$nF, dimnames = list(fac, fac))
  for (z in seq_len(lay$nF)) A[z, z] <- theta[lay$diag_names[z]]
  for (p in seq_len(nrow(lay$pairs))) A[lay$pairs[p, 1], lay$pairs[p, 2]] <- A[lay$pairs[p, 2], lay$pairs[p, 1]] <- theta[lay$pair_names[p]]
  A
}

# firm-level elasticity matrix from shares and alpha/mu
rho_from_shares <- function(S, AoverMu) {
  nV <- length(S)
  Phi <- outer(seq_len(nV), seq_len(nV), function(z, o) S[o]) + AoverMu / S - diag(nV)
  tryCatch(solve(Phi), error = function(e) matrix(NA_real_, nV, nV))
}

# column names for the data: x (log quantity), bill, k, by label
resolve_cols <- function(inputs, fixed, x, bill, k, r) {
  xs <- fill_cols(x, inputs, tolower(inputs), "x")
  bs <- fill_cols(bill, inputs, paste0(tolower(inputs), "e"), "bill")
  kk <- if (is.null(k)) tolower(fixed) else k
  list(x = xs, bill = bs, k = kk, r = r)
}
fill_cols <- function(v, labels, default, what) {
  if (is.null(v)) return(stats::setNames(default, labels))
  if (is.null(names(v))) { if (length(v) != length(labels)) stop(what, ": give one column per variable input"); return(stats::setNames(v, labels)) }
  out <- stats::setNames(default, labels); out[names(v)] <- v; out
}

# firm-level elasticity matrices for every row -> matrix with one column per (z, o) pair
rho_rows <- function(Sm, X, A_V, Sn, g, lay) {
  nV <- lay$nV; fac <- lay$fac
  nms <- as.vector(t(outer(fac[1:nV], fac[1:nV], function(z, o) paste0("rho_", pname(z, o, fac), "_hat"))))
  out <- t(sapply(seq_len(nrow(Sm)), function(i) {
    if (!is.finite(g[i]) || g[i] <= 0) return(rep(NA_real_, nV * nV))
    as.vector(t(rho_from_shares(Sm[i, ], A_V * Sn[i] / g[i])))
  }))
  colnames(out) <- nms
  out
}

# ---- the estimator ------------------------------------------------------------------------------

#' Translog GMM with first-order conditions substituted in
#'
#' Estimates the curvature of a homogeneous translog revenue function and the persistence of
#' productivity from a firm panel, without estimating output elasticities or a markup: the
#' first-order conditions for the variable inputs replace the first-order coefficients by observed
#' revenue shares and, applied once more, remove the firm-specific markup. What remains is a
#' regression of the log quasi-fixed input on observed transformations of revenue, shares and log
#' inputs,
#' \deqn{\Gamma^n_{it}\Big(\tfrac{\alpha_n}{\gamma}+\sum_o\tfrac{\alpha_{no}}{\gamma}x_{o,it}\Big)
#'   = k_{it} - \tfrac12\sum_z\tfrac{\alpha_{zz}}{\gamma}x_{z,it}^2 - \sum_{z<o}\tfrac{\alpha_{zo}}{\gamma}x_{z,it}x_{o,it} + \tfrac{\omega_{it}}{\gamma},}
#' with \eqn{\Gamma^n_{it} = [r_{it} - \sum_{z\in V} S_{z,it}(x_{z,it}-k_{it})]/S_{n,it}} for a
#' normalising variable input \eqn{n}. Productivity is AR(1), \eqn{\omega_{it}=\varphi\omega_{it-1}+\xi_{it}},
#' and after quasi-differencing the lagged right-hand-side variables and the pre-determined
#' quasi-fixed input are the instruments. The parameters are linear for given \eqn{\varphi}, which is
#' found by a one-dimensional search; two-step GMM with standard errors clustered by firm. Each
#' normaliser in \code{norm} gives one equation; several are stacked into one system sharing the
#' curvature. Optionally a lasso-type penalty (Caner 2009) on the curvature terms, with the penalty
#' chosen by a GMM-BIC (Andrews and Lu 2001), decides which terms the data support; the rest are
#' refit by plain GMM (post-lasso).
#'
#' Afterwards the same first-order conditions give each firm-year's markup over marginal cost
#' (up to returns to scale), \eqn{\mu_{it}/\gamma = (\partial q/\partial x_n)/(\gamma S_{n,it})}, and
#' the firm-year's matrix of own- and cross-price elasticities of the variable inputs,
#' \eqn{\rho_{it} = \Phi_{it}^{-1}} with \eqn{\Phi_{zo} = S_o + \alpha_{zo}/(\mu S_z) - 1[z=o]}; \eqn{\gamma}
#' cancels in \eqn{\alpha_{zo}/\mu}, so the elasticities do not depend on returns to scale.
#'
#' The estimator is written for any number \eqn{n_V \ge 2} of variable inputs and one quasi-fixed
#' input, with any labels: the inputs need a quantity and a bill each period and the quasi-fixed
#' input a quantity. The application it was built for is labour, energy and materials with capital
#' quasi-fixed, which are the defaults.
#'
#' @section Names: with labels \code{inputs = c("L", "E", "M")} and \code{fixed = "K"}, the data
#'   columns are by default \code{l, e, m, k} (log quantities) and \code{le, ee, me} (bills), i.e.
#'   \code{tolower(label)} and \code{tolower(label)} followed by \code{"e"}; \code{x}, \code{bill} and
#'   \code{k} name other columns. Parameters are \code{a_LL, a_LE, ...}, and the firm-level outputs
#'   \code{rho_LL_hat, rho_LE_hat, ...} (all \eqn{n_V^2} entries of the matrix). With multi-letter
#'   labels the pair is written \code{a_Lab_Ene}, \code{rho_Lab_Ene_hat}.
#'
#' @param df a data frame with one row per firm-year and columns \code{id}, \code{time}, log revenue
#'   \code{r}, the log quantities of the variable inputs and of the quasi-fixed input, and the bills
#'   of the variable inputs in the same money units as revenue.
#' @param inputs labels of the variable inputs (at least two).
#' @param fixed label of the quasi-fixed input.
#' @param norm normalising input(s): labels from \code{inputs}; several are stacked. Default: all.
#' @param x,bill named character vectors mapping input labels to the columns holding log quantities
#'   and bills (defaults as in the Names section).
#' @param k,r column names of the log quasi-fixed input (default \code{tolower(fixed)}) and log revenue.
#' @param homog impose homogeneity (rows of the curvature matrix sum to zero).
#' @param year_fe time dummies in each equation.
#' @param phi_range search range for the persistence of productivity; the upper bound stays below 1,
#'   where a degenerate solution (all curvature zero) fits exactly when the quasi-fixed input is
#'   smooth within firms.
#' @param max_gap longest gap, in periods, between a firm-year and its previous observation (rows
#'   with a gap of \code{s} periods use \eqn{\varphi^s}).
#' @param share_lambda fraction (in logs) of a firm's permanent difference in its input shares that is
#'   read as technology rather than markup: \eqn{\Gamma^n} and the markup are multiplied by the firm's
#'   mean share to the power \code{share_lambda}. 0 is one technology per sector.
#' @param share_weights weight each firm's rows by its mean share of the normaliser relative to the
#'   median (a firm constant, so the moment conditions are unchanged).
#' @param lasso \code{"off"}, \code{"bic"}, or a numeric penalty.
#' @param concave_min with the lasso: a candidate is admissible only if every own-price elasticity
#'   is negative for at least this share of firm-years; 0 switches the check off.
#' @param cross_sign with the lasso, optional: required signs of quantity-weighted mean cross-price
#'   elasticities, a named vector such as \code{c(LE = -1)} (labour and energy complements).
#' @param gmm_iter further weight-matrix updates after the two-step estimate.
#' @param id,time column names of the firm and period identifiers.
#' @return An object of class \code{translog_fit}: \code{theta} (the full parameter vector, divided by
#'   \eqn{\gamma}), \code{A} (the curvature matrix), \code{coef} and \code{se} (free parameters incl.
#'   \code{phi_w}), \code{phi_w}, \code{J} (Hansen statistic), \code{n_obs}, \code{n_firms}, \code{n_inst},
#'   \code{data} (the estimation sample with the shares, firm-level \code{mu_over_gamma_hat} and
#'   \code{rho_*_hat}), the labels and the settings.
#' @references
#' Caner, M. (2009). Lasso-type GMM estimator. \emph{Econometric Theory} 25, 270-290.
#' Andrews, D.W.K. and Lu, B. (2001). Consistent model and moment selection procedures for GMM
#' estimation. \emph{Journal of Econometrics} 101, 123-164.
#' @examples
#' tl <- translog_tech_ces(rho_ces = -0.3, A_override = list(LE = -0.01))
#' p <- simulate_translog_panel(N = 150, years = 2015:2021, tl = tl, seed = 2)
#' fit <- translog_gmm(p)                       # inputs L, E, M; fixed K; all three equations
#' fit
#' round(fit$A, 4); round(attr(p, "tl")$A, 4)
#'
#' # other inputs and labels: four variable inputs, with services
#' tl4 <- translog_tech_ces(c(Lab = .25, Ene = .05, Mat = .35, Srv = .15, Cap = .2), rho_ces = -0.3)
#' p4 <- simulate_translog_panel(N = 150, years = 2015:2021, tl = tl4, sd_w_fe = c(Ene = 1), seed = 2)
#' fit4 <- translog_gmm(p4, inputs = c("Lab", "Ene", "Mat", "Srv"), fixed = "Cap")
#' round(fit4$A, 4)
#' @export
translog_gmm <- function(df, inputs = c("L", "E", "M"), fixed = "K", norm = inputs, x = NULL, bill = NULL,
                         k = NULL, r = "r", homog = TRUE, year_fe = TRUE, phi_range = c(-0.5, 0.95),
                         max_gap = 1, share_lambda = 0, share_weights = FALSE, lasso = "off",
                         concave_min = 0.667, cross_sign = NULL, gmm_iter = 0, id = "id", time = "year") {
  inputs <- as.character(inputs); fixed <- as.character(fixed)
  if (length(inputs) < 2 || length(fixed) != 1) stop("at least two variable inputs and one quasi-fixed input")
  fac <- input_labels(stats::setNames(rep(1, length(inputs) + 1), c(inputs, fixed)))
  lay <- par_layout(fac); nV <- lay$nV; nF <- lay$nF
  if (!all(norm %in% inputs)) stop("norm must be labels from inputs")
  cols <- resolve_cols(inputs, fixed, x, bill, k, r)
  need <- c(id, time, cols$r, cols$x, cols$k, cols$bill)
  miss <- setdiff(need, names(df)); if (length(miss)) stop("missing columns: ", paste(miss, collapse = ", "))
  n_idx <- match(norm, fac); nE <- length(norm)
  d <- as.data.frame(df)
  d$id <- d[[id]]; d$time <- d[[time]]
  d <- d[order(d$id, d$time), ]
  # working copies of the logs, centred at the sample mean (the estimator is then invariant to units)
  xcols <- c(cols$x, cols$k); Xraw <- as.matrix(d[, xcols]); colnames(Xraw) <- fac
  xbar <- c(colMeans(Xraw), r = mean(d[[cols$r]]))
  X <- sweep(Xraw, 2, xbar[1:nF]); rr <- d[[cols$r]] - xbar["r"]
  R <- exp(d[[cols$r]])
  Snames <- paste0("S", inputs)
  for (j in seq_len(nV)) d[[Snames[j]]] <- d[[cols$bill[j]]] / R
  Sm <- as.matrix(d[, Snames])
  LHS <- rr - rowSums(Sm * (X[, 1:nV, drop = FALSE] - X[, nF]))
  fm <- share_lambda
  fmS <- apply(Sm, 2, function(s) stats::ave(s, d$id)); colnames(fmS) <- Snames
  lhs <- sapply(seq_len(nE), function(j) LHS / Sm[, n_idx[j]] * fmS[, n_idx[j]]^fm)
  lhs <- matrix(lhs, ncol = nE)
  L1lhs <- apply(lhs, 2, lag_within, g = d$id); L1lhs <- matrix(L1lhs, ncol = nE)
  LX <- apply(X, 2, lag_within, g = d$id); LX <- matrix(LX, ncol = nF, dimnames = list(NULL, fac))
  gap <- d$time - lag_within(d$time, d$id)
  use <- !is.na(L1lhs[, 1]) & !is.na(gap) & gap >= 1 & gap <= max_gap & apply(is.finite(lhs), 1, all) & apply(is.finite(L1lhs), 1, all)
  d <- d[use, ]; X <- X[use, , drop = FALSE]; LX <- LX[use, , drop = FALSE]; Sm <- Sm[use, , drop = FALSE]
  fmS <- fmS[use, , drop = FALSE]; lhs <- lhs[use, , drop = FALSE]; L1lhs <- L1lhs[use, , drop = FALSE]; gap <- gap[use]
  if (nrow(d) < 30) stop("too few usable firm-years (", nrow(d), ")")
  N <- nrow(d); cl <- d$id
  yk <- X[, nF]; Lyk <- LX[, nF]
  Dn <- if (year_fe && length(unique(d$time)) > 1) stats::model.matrix(~ factor(d$time)) else matrix(1, N, 1)
  LV <- LX[, 1:nV, drop = FALSE]; kc <- yk
  # instruments: time dummies, lagged lhs (filled per equation), lagged inputs, the quasi-fixed input
  # and its products, squares, cross-products
  vp <- t(utils::combn(nV, 2))
  Wn <- cbind(Dn, NA, LX, kc, kc * LV, kc^2, LV^2, LV[, vp[, 1], drop = FALSE] * LV[, vp[, 2], drop = FALSE],
              LX[, nF]^2, LX[, nF] * LV); i_lhs <- ncol(Dn) + 1
  pn <- par_names_sys(norm, lay); nZ <- length(pn)
  Zs <- LZs <- Ds <- Ws <- list()
  put <- function(Zf, j) { Z <- matrix(0, N, nZ, dimnames = list(NULL, pn)); Z[, paste0("a_", norm[j])] <- Zf[, "a_n"]; Z[, lay$full[-1]] <- Zf[, -1]; Z }
  for (j in seq_len(nE)) {
    Zs[[j]] <- put(design_full(X, lhs[, j], n_idx[j], lay), j); LZs[[j]] <- put(design_full(LX, L1lhs[, j], n_idx[j], lay), j)
    Dj <- matrix(0, N, nE * ncol(Dn)); Dj[, (j - 1) * ncol(Dn) + seq_len(ncol(Dn))] <- Dn; Ds[[j]] <- Dj
    Wj <- Wn; Wj[, i_lhs] <- L1lhs[, j]
    Wb <- matrix(0, N, nE * ncol(Wn)); Wb[, (j - 1) * ncol(Wn) + seq_len(ncol(Wn))] <- Wj; Ws[[j]] <- Wb
  }
  Z <- do.call(rbind, Zs); LZ <- do.call(rbind, LZs); D <- do.call(rbind, Ds); W <- do.call(rbind, Ws)
  w_sd <- apply(W, 2, stats::sd); w_sd[!is.finite(w_sd) | w_sd == 0] <- 1; W <- sweep(W, 2, w_sd, "/")
  qrW <- qr(W); if (qrW$rank < ncol(W)) W <- W[, sort(qrW$pivot[seq_len(qrW$rank)]), drop = FALSE]
  yks <- rep(yk, nE); Lyks <- rep(Lyk, nE); cls <- rep(cl, nE); gaps <- rep(gap, nE)
  if (homog) { H <- homog_map(norm, lay); Z <- Z %*% H; LZ <- LZ %*% H }
  if (share_weights) {
    ws <- unlist(lapply(seq_len(nE), function(j) { s <- fmS[, n_idx[j]]; s / stats::median(s) }))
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
  pen <- colnames(Z) %in% lay$curv
  # firm-level elasticities implied by a candidate parameter vector (for the admissibility check)
  theta_of <- function(bf) { th <- if (homog) drop(homog_map(norm, lay) %*% bf) else bf; names(th) <- pn; th }
  rho_of <- function(th) {
    A_ <- A_from_theta(th, lay)
    g <- (th[paste0("a_", norm[1])] + drop(X %*% A_[n_idx[1], ])) * fmS[, n_idx[1]]^fm
    rho_rows(Sm, X, A_[1:nV, 1:nV, drop = FALSE], Sm[, n_idx[1]], g, lay)
  }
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
      own_cols <- paste0("rho_", pname(inputs, inputs, fac), "_hat")
      admissible <- function(b_k, k) {
        bf <- rep(0, nb); bf[k] <- b_k[seq_along(k)]
        rr <- rho_of(theta_of(bf))
        for (nm in names(cross_sign)) {
          p <- split_pair(nm, inputs); col <- paste0("rho_", pname(p[1], p[2], fac), "_hat")
          wz <- exp(X[, match(p[1], fac)] + xbar[match(p[1], fac)])
          if (sign(sum(wz * rr[, col], na.rm = TRUE)) != sign(cross_sign[[nm]])) return(0)
        }
        own <- rr[, own_cols, drop = FALSE]
        mean(apply(own, 1, function(v) all(is.finite(v)) && all(v < 0)))
      }
      ok <- logical(length(cands)); bic <- rep(Inf, length(cands))
      for (i in seq_along(cands)) {
        k <- cands[[i]]
        phi_k <- stats::optimize(function(r) fit_lin(r, f2$Om, k)$J, phi_range)$minimum
        fk <- fit_lin(phi_k, f2$Om, k)
        ok[i] <- concave_min <= 0 || admissible(fk$b, k) >= concave_min
        bic[i] <- fk$J + sum(pen[k]) * log(n_f)
      }
      if (any(ok)) bic[!ok] <- Inf
      f_new <- NULL
      for (i in order(bic)) {
        if (!is.finite(bic[i])) break
        k <- cands[[i]]
        fk <- if (length(k) < nb) two_step(k) else f2
        if (concave_min <= 0 || admissible(fk$b, k) >= concave_min || sum(pen[k]) == 0) { f_new <- fk; keep <- k; break }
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
  theta_full <- theta_of(b_full)
  A_hat <- A_from_theta(theta_full, lay)
  # firm-level markups and elasticities on the estimation sample
  for (j in seq_len(nE)) {
    g_j <- theta_full[paste0("a_", norm[j])] + drop(X %*% A_hat[n_idx[j], ])
    d[[paste0("mu_over_gamma_hat_", norm[j])]] <- g_j / Sm[, n_idx[j]] * fmS[, n_idx[j]]^fm
  }
  d$mu_over_gamma_hat <- d[[paste0("mu_over_gamma_hat_", norm[1])]]
  g_hat <- d$mu_over_gamma_hat * Sm[, n_idx[1]]
  d <- cbind(d, rho_rows(Sm, X, A_hat[1:nV, 1:nV, drop = FALSE], Sm[, n_idx[1]], g_hat, lay))
  structure(list(theta = theta_full, A = A_hat, coef = psi, se = se, phi_w = phi2, J = f2$J, n_obs = N,
                 n_firms = length(unique(cl)), n_inst = ncol(W), n_eq = nE, norm = norm, homog = homog,
                 inputs = inputs, fixed = fixed, cols = cols, layout = lay,
                 xbar = xbar, share_lambda = share_lambda, share_weights = share_weights,
                 lasso = lasso, lasso_lambda = lasso_lambda, n_curv_total = length(lay$curv),
                 n_curv = sum(pen[keep]), data = d, call = match.call()),
            class = "translog_fit")
}

#' @export
print.translog_fit <- function(x, digits = 4, ...) {
  nV <- length(x$inputs); fac <- c(x$inputs, x$fixed)
  cat("Translog GMM with first-order conditions substituted in\n")
  cat(sprintf("  variable inputs: %s   quasi-fixed: %s\n", paste(x$inputs, collapse = ", "), x$fixed))
  cat(sprintf("  equations: %s   firm-years: %d   firms: %d   instruments: %d   Hansen J: %.2f\n",
              paste(x$norm, collapse = "+"), x$n_obs, x$n_firms, x$n_inst, x$J))
  cat(sprintf("  productivity persistence phi: %.3f\n", x$phi_w))
  if (!identical(x$lasso, "off")) cat(sprintf("  lasso: %d of %d curvature terms kept\n", x$n_curv, x$n_curv_total))
  cat("\nCurvature (alpha_zo / gamma), variable inputs:\n")
  print(round(x$A[1:nV, 1:nV, drop = FALSE], digits))
  own <- sapply(x$inputs, function(z) stats::median(x$data[[paste0("rho_", pname(z, z, fac), "_hat")]], na.rm = TRUE))
  cat("\nFirm-level medians: mu/gamma =", round(stats::median(x$data$mu_over_gamma_hat, na.rm = TRUE), 3),
      "  own-price elasticities:", paste(sprintf("%s %.3f", x$inputs, own), collapse = ", "), "\n")
  if (nV >= 2) {
    cr <- paste0("rho_", pname(x$inputs[1], x$inputs[2], fac), "_hat")
    cat(sprintf("  median %s = %.4f\n", sub("_hat$", "", cr), stats::median(x$data[[cr]], na.rm = TRUE)))
  }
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
#' @return \code{df} with the shares, \code{mu_over_gamma_hat} and \code{rho_*_hat} added.
#' @export
predict_firm <- function(fit, df, id = "id") {
  d <- as.data.frame(df); cols <- fit$cols; lay <- fit$layout; nV <- lay$nV; nF <- lay$nF; fac <- lay$fac
  R <- exp(d[[cols$r]])
  Snames <- paste0("S", fit$inputs)
  for (j in seq_len(nV)) d[[Snames[j]]] <- d[[cols$bill[j]]] / R
  Sm <- as.matrix(d[, Snames])
  fm <- fit$share_lambda
  fmS <- apply(Sm, 2, function(s) stats::ave(s, d[[id]])); fmS <- matrix(fmS, ncol = nV)
  X <- as.matrix(d[, c(cols$x, cols$k)]); Xc <- sweep(X, 2, fit$xbar[1:nF])
  n <- match(fit$norm[1], fac)
  g <- fit$theta[paste0("a_", fit$norm[1])] + drop(Xc %*% fit$A[n, ])
  d$mu_over_gamma_hat <- g / Sm[, n] * fmS[, n]^fm
  g_hat <- d$mu_over_gamma_hat * Sm[, n]
  cbind(d, rho_rows(Sm, Xc, fit$A[1:nV, 1:nV, drop = FALSE], Sm[, n], g_hat, lay))
}
