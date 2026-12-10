#' A translog technology
#'
#' Builds the parameters of a homogeneous translog production function in four inputs,
#' labour (L), energy (E), materials (M) and capital (K):
#' \deqn{q = a + \sum_z \alpha_z (x_z - c_z) + \tfrac12 \sum_z\sum_o \alpha_{zo}(x_z-c_z)(x_o-c_o),}
#' with \eqn{x} the log inputs and \eqn{c} the point at which the first-order coefficients apply.
#' Homogeneity of degree \code{gamma} is imposed: the first-order coefficients sum to \code{gamma}
#' and every row of the curvature matrix sums to zero, so only the \eqn{3\times 3} block of the
#' variable inputs is free.
#'
#' @param alpha1 first-order coefficients for L, E, M, K (rescaled to sum to \code{gamma}).
#' @param A_V the \eqn{3\times 3} block of second-order coefficients for L, E, M (symmetrised).
#' @param gamma returns to scale.
#' @param center the log-input bundle at which the first-order coefficients apply.
#' @return A list with elements \code{alpha}, \code{A} (\eqn{4\times 4}), \code{gamma}, \code{center}.
#' @examples
#' tl <- translog_tech(c(L = .3, E = .04, M = .44, K = .22), diag(c(-.02, -.01, -.03)))
#' tl$A
#' @export
translog_tech <- function(alpha1, A_V, gamma = 1, center = rep(0, 4)) {
  fac <- c("L", "E", "M", "K")
  alpha1 <- alpha1 / sum(alpha1) * gamma
  A <- matrix(0, 4, 4, dimnames = list(fac, fac))
  A[1:3, 1:3] <- (A_V + t(A_V)) / 2
  A[1:3, 4] <- -rowSums(A[1:3, 1:3])
  A[4, 1:3] <- A[1:3, 4]
  A[4, 4] <- -sum(A[4, 1:3])
  stopifnot(max(abs(rowSums(A))) < 1e-12)
  list(alpha = stats::setNames(alpha1, fac), A = A, gamma = gamma, center = center)
}

#' A translog technology with CES-equivalent curvature
#'
#' Picks the curvature from a CES with parameter \code{rho_ces} at the centre,
#' \eqn{\alpha_{zo} = -\rho\,\alpha_z\alpha_o} (\eqn{z\ne o}) and
#' \eqn{\alpha_{zz} = \rho\,(\alpha_z - \alpha_z^2)}, which satisfies homogeneity automatically.
#' \code{rho_ces < 0} makes the inputs complements (concavity-safe), \code{> 0} substitutes.
#' Individual curvature terms can then be overridden with \code{A_override}; the capital column is
#' rebalanced so that homogeneity still holds.
#'
#' @param alpha1 first-order coefficients for L, E, M, K.
#' @param rho_ces CES-equivalent curvature.
#' @param A_override optional named list of overrides for the variable-input block, e.g.
#'   \code{list(LE = -0.01, EE = 0.02)}; names are two letters from L, E, M.
#' @param gamma returns to scale.
#' @return As \code{\link{translog_tech}}.
#' @examples
#' tl <- translog_tech_ces(c(L = .3, E = .04, M = .44, K = .22), rho_ces = -0.3,
#'                         A_override = list(LE = -0.01))
#' round(tl$A, 4)
#' @export
translog_tech_ces <- function(alpha1 = c(L = 0.30, E = 0.04, M = 0.44, K = 0.22), rho_ces = -0.3,
                              A_override = NULL, gamma = 1) {
  a <- alpha1 / sum(alpha1) * gamma
  A <- -rho_ces * outer(a, a); diag(A) <- rho_ces * (a - a^2)
  A_V <- A[1:3, 1:3]
  if (length(A_override)) {
    idx <- c(L = 1, E = 2, M = 3)
    for (nm in names(A_override)) {
      z <- idx[[substr(nm, 1, 1)]]; o <- idx[[substr(nm, 2, 2)]]
      A_V[z, o] <- A_V[o, z] <- A_override[[nm]]
    }
  }
  translog_tech(a, A_V, gamma)
}

# log output and output elasticities at log inputs x
q_fun <- function(x, tl, a = 0) { d <- x - tl$center; a + sum(tl$alpha * d) + 0.5 * drop(t(d) %*% tl$A %*% d) }
dq_fun <- function(x, tl) tl$alpha + drop(tl$A %*% (x - tl$center))

#' Centre a technology at the long-run Cobb-Douglas input bundle of a reference firm
#'
#' The translog is a local approximation; this puts the point at which its first-order coefficients
#' apply where a firm with markup \code{mu} facing log prices \code{w_bar} would operate under the
#' Cobb-Douglas part of the technology, so that curvature is local to where firms are.
#' @param tl a technology from \code{\link{translog_tech}}.
#' @param w_bar log input prices (L, E, M, K).
#' @param mu the reference firm's markup.
#' @return \code{tl} with its \code{center} set.
#' @export
center_tech <- function(tl, w_bar = c(L = 0, E = 0, M = 0, K = log(0.12)), mu = 1.35) {
  tl_cd <- translog_tech(tl$alpha, matrix(0, 3, 3), gamma = tl$gamma)
  tl$center <- solve_firm(w_bar, mu = mu, omega = 0, tl = tl_cd, free = 1:4)$x
  tl
}
