#' Solve a firm's static problem
#'
#' Profit maximisation of a firm with revenue \eqn{R = (\Lambda Q)^{1/\mu}}, i.e. log revenue
#' \eqn{r = (q + \lambda)/\mu}, and a translog technology. With the quasi-fixed input fixed (the
#' default \code{free}) the variable inputs are chosen; with all inputs free the quasi-fixed one is
#' chosen too, at its user cost.
#' Newton's method on the first-order conditions in logs, starting from the Cobb-Douglas solution,
#' with direct profit maximisation as a fallback. The Jacobian of the FOCs is the \eqn{\Phi} matrix
#' whose inverse is the matrix of (cross-)price elasticities, which is returned.
#'
#' @param w log input prices, one per input in the order of \code{tl$alpha} (variable inputs, then
#'   the quasi-fixed one); the fixed input's price is used only if it is free.
#' @param mu the firm's markup.
#' @param omega log productivity plus log demand shifter.
#' @param tl a technology from \code{\link{translog_tech}}.
#' @param k log of the fixed input(s), in the order of the fixed indices.
#' @param free indices of the inputs chosen by the firm; by default the variable inputs.
#' @param tol,maxit Newton tolerance and iteration cap.
#' @return A list: \code{x} (log inputs), \code{r} (log revenue), \code{S} (revenue shares of the free
#'   inputs), \code{dq} (output elasticities), \code{Phi}, \code{rho} (price-elasticity matrix of the
#'   free inputs), \code{ok} (converged), \code{soc} (second-order condition holds).
#' @export
solve_firm <- function(w, mu, omega, tl, k = NA, free = seq_along(tl$inputs), tol = 1e-11, maxit = 100) {
  nF <- length(tl$alpha); w <- as.numeric(w)
  fixed <- setdiff(seq_len(nF), free)
  x_full <- function(xf) { x <- numeric(nF); x[free] <- xf; x[fixed] <- k; x }
  foc <- function(xf) {
    x <- x_full(xf); dq <- dq_fun(x, tl)
    if (any(dq[free] <= 0)) return(rep(NA_real_, length(free)))
    log(dq[free]) + (omega + q_fun(x, tl)) / mu - log(mu) - x[free] - w[free]
  }
  jac <- function(xf) {
    x <- x_full(xf); dq <- dq_fun(x, tl)
    tl$A[free, free, drop = FALSE] / dq[free] + outer(rep(1, length(free)), dq[free]) / mu - diag(length(free))
  }
  profit <- function(xf) { x <- x_full(xf); exp((omega + q_fun(x, tl)) / mu) - sum(exp(w[free] + x[free])) }
  al <- tl$alpha
  a0 <- omega + if (length(fixed)) sum(al[fixed] * (k - tl$center[fixed])) else 0
  r0 <- (a0 / mu + sum((al[free] / mu) * (log(al[free]) - log(mu) - w[free] - tl$center[free]))) / (1 - sum(al[free]) / mu)
  x0 <- log(al[free]) + r0 - log(mu) - w[free]
  xf <- x0; ok <- FALSE
  for (it in seq_len(maxit)) {
    f <- foc(xf); if (any(is.na(f))) break
    if (max(abs(f)) < tol) { ok <- TRUE; break }
    step <- tryCatch(-solve(jac(xf), f), error = function(e) NULL); if (is.null(step)) break
    s <- 1
    repeat {
      xn <- xf + s * step; fn <- foc(xn)
      if (!any(is.na(fn)) && sum(fn^2) < sum(f^2)) break
      s <- s / 2; if (s < 1e-6) break
    }
    if (s < 1e-6) break
    xf <- xn
  }
  if (!ok) {
    safe_neg_profit <- function(z) { v <- -profit(z); if (is.finite(v)) v else 1e300 }
    o <- tryCatch(stats::optim(x0, safe_neg_profit, method = "BFGS", control = list(maxit = 5000, reltol = 1e-15)),
                  error = function(e) NULL)
    if (!is.null(o)) { xf <- o$par; f <- foc(xf); ok <- !any(is.na(f)) && max(abs(f)) < 1e-7 }
  }
  x <- x_full(xf); dq <- dq_fun(x, tl); names(x) <- names(tl$alpha)
  r <- (omega + q_fun(x, tl)) / mu
  S <- exp(w[free] + x[free] - r)
  Phi <- jac(xf)
  H <- diag(exp(w[free] + x[free]), length(free)) %*% Phi
  soc <- all(eigen((H + t(H)) / 2, only.values = TRUE)$values < 0)
  rho <- tryCatch(solve(Phi), error = function(e) matrix(NA_real_, length(free), length(free)))
  dimnames(rho) <- dimnames(Phi) <- list(names(tl$alpha)[free], names(tl$alpha)[free]); names(S) <- names(tl$alpha)[free]
  list(x = x, r = r, S = S, dq = dq, Phi = Phi, rho = rho, ok = ok, soc = soc)
}
