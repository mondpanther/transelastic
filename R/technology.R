# ---- labels -------------------------------------------------------------------------------------
# A technology has nV variable inputs and one quasi-fixed input. Labels are free; the defaults are
# labour, energy, materials and capital, c("L", "E", "M") and "K". Parameter and column names are built
# from the labels: a pair (z, o) is written "zo" when every label is a single character (a_LE, rho_LE),
# and "z_o" otherwise (a_Lab_Ene, rho_Lab_Ene).

pair_sep <- function(labels) if (all(nchar(labels) == 1)) "" else "_"
pname <- function(z, o, labels) paste0(z, pair_sep(labels), o)

# split a pair name ("LE", "L_E", "Lab_Ene") into its two labels
split_pair <- function(nm, labels) {
  if (grepl("_", nm, fixed = TRUE)) p <- strsplit(nm, "_", fixed = TRUE)[[1]]
  else if (nchar(nm) == 2) p <- c(substr(nm, 1, 1), substr(nm, 2, 2))
  else p <- NULL
  if (length(p) != 2 || !all(p %in% labels)) stop("'", nm, "' is not a pair of input labels (", paste(labels, collapse = ", "), ")")
  p
}

# scalar, full vector or named partial vector -> full vector over the labels
fill_by_label <- function(x, labels, default, what = "argument", strict = TRUE) {
  nF <- length(labels)
  if (is.null(x)) return(stats::setNames(rep(default, nF), labels))
  if (is.null(names(x))) {
    if (length(x) == 1) return(stats::setNames(rep(x, nF), labels))
    if (length(x) == nF) return(stats::setNames(as.numeric(x), labels))
    stop(what, ": give one value, one per input (", nF, "), or a named vector")
  }
  out <- stats::setNames(rep(default, nF), labels)
  unknown <- setdiff(names(x), labels)
  if (length(unknown) && strict) stop(what, ": unknown input label(s) ", paste(unknown, collapse = ", "))
  known <- intersect(names(x), labels); out[known] <- x[known]
  out
}

input_labels <- function(alpha1) {
  lab <- names(alpha1)
  if (is.null(lab)) {
    if (length(alpha1) == 4) lab <- c("L", "E", "M", "K")
    else stop("name the inputs: names(alpha1) are the labels, the last one is the quasi-fixed input")
  }
  if (anyDuplicated(tolower(lab)) || any(lab == "") || any(grepl("[^A-Za-z0-9]", lab)) || any(tolower(lab) == "r"))
    stop("input labels must be alphanumeric, distinct ignoring case, and not 'R' (reserved for revenue)")
  if (length(lab) < 3) stop("at least two variable inputs and one quasi-fixed input are needed")
  lab
}

#' A translog technology
#'
#' Builds the parameters of a homogeneous translog production function in \eqn{n_V} variable inputs
#' and one quasi-fixed input (by default labour L, energy E, materials M and capital K):
#' \deqn{q = a + \sum_z \alpha_z (x_z - c_z) + \tfrac12 \sum_z\sum_o \alpha_{zo}(x_z-c_z)(x_o-c_o),}
#' with \eqn{x} the log inputs and \eqn{c} the point at which the first-order coefficients apply.
#' Homogeneity of degree \code{gamma} is imposed: the first-order coefficients sum to \code{gamma}
#' and every row of the curvature matrix sums to zero, so only the \eqn{n_V\times n_V} block of the
#' variable inputs is free.
#'
#' The names of \code{alpha1} are the input labels; the last input is the quasi-fixed one. Any
#' labels can be used (e.g. \code{c(Lab = .3, Ene = .04, Mat = .44, Cap = .22)}, or five inputs);
#' parameter and column names throughout the package are built from them (see \code{\link{translog_gmm}}).
#'
#' @param alpha1 named first-order coefficients, one per input, the quasi-fixed input last (rescaled
#'   to sum to \code{gamma}). Unnamed and of length 4 means \code{L, E, M, K}.
#' @param A_V the \eqn{n_V\times n_V} block of second-order coefficients of the variable inputs
#'   (symmetrised).
#' @param gamma returns to scale.
#' @param center the log-input bundle at which the first-order coefficients apply (default zero).
#' @return A list with elements \code{alpha}, \code{A} (\eqn{(n_V+1)\times(n_V+1)}), \code{gamma},
#'   \code{center}, \code{inputs} (the variable-input labels) and \code{fixed} (the quasi-fixed label).
#' @examples
#' tl <- translog_tech(c(L = .3, E = .04, M = .44, K = .22), diag(c(-.02, -.01, -.03)))
#' tl$A
#' # five inputs, own labels
#' tl5 <- translog_tech(c(Lab = .25, Ene = .05, Mat = .35, Srv = .15, Cap = .2), diag(-.02, 4))
#' tl5$inputs
#' @export
translog_tech <- function(alpha1, A_V, gamma = 1, center = NULL) {
  fac <- input_labels(alpha1); nF <- length(fac); nV <- nF - 1
  alpha1 <- alpha1 / sum(alpha1) * gamma
  A_V <- as.matrix(A_V)
  if (!all(dim(A_V) == nV)) stop("A_V must be ", nV, " x ", nV)
  A <- matrix(0, nF, nF, dimnames = list(fac, fac))
  A[1:nV, 1:nV] <- (A_V + t(A_V)) / 2
  A[1:nV, nF] <- -rowSums(A[1:nV, 1:nV, drop = FALSE])
  A[nF, 1:nV] <- A[1:nV, nF]
  A[nF, nF] <- -sum(A[nF, 1:nV])
  stopifnot(max(abs(rowSums(A))) < 1e-12)
  if (is.null(center)) center <- rep(0, nF)
  list(alpha = stats::setNames(as.numeric(alpha1), fac), A = A, gamma = gamma,
       center = stats::setNames(as.numeric(center), fac), inputs = fac[1:nV], fixed = fac[nF])
}

#' A translog technology with CES-equivalent curvature
#'
#' Picks the curvature from a CES with parameter \code{rho_ces} at the centre,
#' \eqn{\alpha_{zo} = -\rho\,\alpha_z\alpha_o} (\eqn{z\ne o}) and
#' \eqn{\alpha_{zz} = \rho\,(\alpha_z - \alpha_z^2)}, which satisfies homogeneity automatically.
#' \code{rho_ces < 0} makes the inputs complements (concavity-safe), \code{> 0} substitutes.
#' Individual curvature terms can then be overridden with \code{A_override}; the quasi-fixed
#' input's column is rebalanced so that homogeneity still holds.
#'
#' @param alpha1 named first-order coefficients, the quasi-fixed input last (see
#'   \code{\link{translog_tech}}).
#' @param rho_ces CES-equivalent curvature.
#' @param A_override optional named list of overrides for the variable-input block, e.g.
#'   \code{list(LE = -0.01, EE = 0.02)}; a name is a pair of labels, written \code{"LE"} for
#'   single-letter labels or \code{"Lab_Ene"} otherwise.
#' @param gamma returns to scale.
#' @return As \code{\link{translog_tech}}.
#' @examples
#' tl <- translog_tech_ces(c(L = .3, E = .04, M = .44, K = .22), rho_ces = -0.3,
#'                         A_override = list(LE = -0.01))
#' round(tl$A, 4)
#' @export
translog_tech_ces <- function(alpha1 = c(L = 0.30, E = 0.04, M = 0.44, K = 0.22), rho_ces = -0.3,
                              A_override = NULL, gamma = 1) {
  fac <- input_labels(alpha1); nF <- length(fac); nV <- nF - 1
  a <- alpha1 / sum(alpha1) * gamma
  A <- -rho_ces * outer(a, a); diag(A) <- rho_ces * (a - a^2)
  A_V <- A[1:nV, 1:nV, drop = FALSE]
  if (length(A_override)) {
    for (nm in names(A_override)) {
      p <- split_pair(nm, fac[1:nV])
      z <- match(p[1], fac); o <- match(p[2], fac)
      A_V[z, o] <- A_V[o, z] <- A_override[[nm]]
    }
  }
  translog_tech(stats::setNames(a, fac), A_V, gamma)
}

# log output and output elasticities at log inputs x
q_fun <- function(x, tl, a = 0) { d <- x - tl$center; a + sum(tl$alpha * d) + 0.5 * drop(t(d) %*% tl$A %*% d) }
dq_fun <- function(x, tl) tl$alpha + drop(tl$A %*% (x - tl$center))

# default log prices: 0 for the variable inputs, log(0.12) (a user cost of capital) for the fixed one
default_w_bar <- function(tl) stats::setNames(c(rep(0, length(tl$inputs)), log(0.12)), c(tl$inputs, tl$fixed))

#' Centre a technology at the long-run Cobb-Douglas input bundle of a reference firm
#'
#' The translog is a local approximation; this puts the point at which its first-order coefficients
#' apply where a firm with markup \code{mu} facing log prices \code{w_bar} would operate under the
#' Cobb-Douglas part of the technology, so that curvature is local to where firms are.
#' @param tl a technology from \code{\link{translog_tech}}.
#' @param w_bar log input prices: one value, one per input, or a named vector (unnamed inputs get 0,
#'   the quasi-fixed input \code{log(0.12)}).
#' @param mu the reference firm's markup.
#' @return \code{tl} with its \code{center} set.
#' @export
center_tech <- function(tl, w_bar = NULL, mu = 1.35) {
  fac <- c(tl$inputs, tl$fixed); nV <- length(tl$inputs)
  w0 <- default_w_bar(tl)
  w_bar <- if (is.null(w_bar)) w0 else { w <- fill_by_label(w_bar, fac, NA, "w_bar"); w[is.na(w)] <- w0[is.na(w)]; w }
  tl_cd <- translog_tech(tl$alpha, matrix(0, nV, nV), gamma = tl$gamma)
  tl$center <- solve_firm(w_bar, mu = mu, omega = 0, tl = tl_cd, free = seq_along(fac))$x
  names(tl$center) <- fac
  tl
}
