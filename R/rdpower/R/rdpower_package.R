###################################################################
# rdpower: Power calculations for RD designs
# !version 3.0.2 29-Dec-2026
# Authors: Matias D. Cattaneo, Rocio Titiunik, Gonzalo Vazquez-Bare
###################################################################


#' rdpower: Power and Sample Size Calculations for RD Designs
#'
#' The regression discontinuity (RD) design is a popular quasi-experimental design
#' for causal inference and policy evaluation. The \code{'rdpower'} package provides tools
#' to perform power, sample size and MDE calculations in RD designs: \code{\link{rdpower}()} calculates
#' the power of an RD design, \code{\link{rdsampsi}()} calculates the required sample size to achieve
#' a desired power and \code{\link{rdmde}()} calculates minimum detectable effects. This package relies on the \code{rdrobust} package. See Calonico, Cattaneo and Titiunik (2014, 2015) and
#' Calonico, Cattaneo, Farrell and Titiunik (2017).
#' For more details, and related \code{Stata} and \code{R} packages
#' useful for analysis of RD designs, visit \url{https://rdpackages.github.io/}.
#'
#' @author
#' Matias D. Cattaneo, Princeton University. \email{matias.d.cattaneo@gmail.com}
#'
#' Rocio Titiunik, Princeton University. \email{rocio.titiunik@gmail.com}
#'
#' Gonzalo Vazquez-Bare, UC Santa Barbara. \email{gvazquezbare@gmail.com}
#'
#' @references
#'
#' Calonico, S., M. D. Cattaneo, M. Farrell and R. Titiunik. (2017).\href{https://rdpackages.github.io/references/Calonico-Cattaneo-Farrell-Titiunik_2017_Stata.pdf}{ \code{rdrobust}: Software for Regression Discontinuity Designs}. \emph{Stata Journal} 17(2): 372-404.
#'
#' Calonico, S., M. D. Cattaneo, and R. Titiunik. (2014). \href{https://rdpackages.github.io/references/Calonico-Cattaneo-Titiunik_2014_Stata.pdf}{Robust Data-Driven Inference in the Regression-Discontinuity Design}. \emph{Stata Journal} 14(4): 909-946.
#'
#' Calonico, S., M. D. Cattaneo, and R. Titiunik. (2015).\href{https://rdpackages.github.io/references/Calonico-Cattaneo-Titiunik_2015_R.pdf}{ \code{rdrobust}: An R Package for Robust Nonparametric Inference in Regression-Discontinuity Designs}. \emph{R Journal} 7(1): 38-51.
#'
#' Cattaneo, M. D., R. Titiunik and G. Vazquez-Bare. (2019). \href{https://rdpackages.github.io/references/Cattaneo-Titiunik-VazquezBare_2019_Stata.pdf}{Power Calculations for Regression Discontinuity Designs}. \emph{Stata Journal}, 19(1): 210-245.
#'
#'
#'
#' @importFrom graphics abline
#' @importFrom graphics curve
#' @importFrom graphics legend
#' @importFrom graphics title
#' @importFrom stats dnorm
#' @importFrom stats pnorm
#' @importFrom stats qnorm
#' @importFrom stats sd
#'
#'
#' @aliases rdpower_package
"_PACKAGE"


rdpower.current.vce <- function(vce){
  if (is.null(vce)) return(vce)
  vce <- tolower(vce)
  if (vce %in% c("cluster", "nncluster")){
    stop("vce='cluster' and vce='nncluster' are no longer RDROBUST R/Python options. Use cluster=... with vce='cr1', 'cr2', or 'cr3'.", call. = FALSE)
  }
  vce
}


rdpower.scalar <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x))
    stop(name, " must be a finite scalar", call. = FALSE)
}

rdpower.check.design <- function(alpha, cutoff, p, deriv, scalepar, samph, bias, variance) {
  rdpower.scalar(alpha, "alpha")
  rdpower.scalar(cutoff, "cutoff")
  rdpower.scalar(p, "p")
  rdpower.scalar(deriv, "deriv")
  rdpower.scalar(scalepar, "scalepar")
  if (alpha <= 0 || alpha >= 1) stop("require 0 < alpha < 1")
  if (p %% 1 != 0 || deriv %% 1 != 0 || deriv < 0 || deriv > p || p > 20)
    stop("require integer orders with 0 <= deriv <= p <= 20")
  if (scalepar == 0) stop("scalepar must be nonzero")
  for (x in list(samph, bias, variance)) {
    if (!is.null(x) && (!is.numeric(x) || !length(x) || any(!is.finite(x))))
      stop("samph, bias and variance must contain finite numbers")
  }
  if (any(samph <= 0)) stop("sampling bandwidths must be positive")
}

rdpower.nsamples <- function(nsamples, cluster) {
  if (!is.null(cluster)) stop("cluster requires data")
  if (!is.numeric(nsamples) || length(nsamples) != 4L || any(!is.finite(nsamples)) ||
      any(nsamples <= 0 | nsamples %% 1 != 0)) stop("nsamples must contain four positive integers")
  if (nsamples[2] > nsamples[1] || nsamples[4] > nsamples[3])
    stop("in-window counts cannot exceed side totals")
}

rdpower.sample <- function(data, cutoff, subset, cluster, covs, fuzzy, weights) {
  if (length(dim(data)) != 2L || ncol(data) != 2L)
    stop("data must have exactly two columns")
  n <- nrow(data)
  idx <- seq_len(n)
  if (!is.null(subset)) {
    if (is.logical(subset) && length(subset) == n) {
      idx <- which(subset)
    } else if (is.numeric(subset) && all(is.finite(subset)) &&
               all(subset %% 1 == 0 & abs(subset) <= n) &&
               (all(subset >= 0) || all(subset <= 0))) {
      idx <- idx[subset]
    } else stop("subset must be a logical mask or valid integer indices")
  }
  for (x in list(cluster, fuzzy, weights)) {
    if (!is.null(x) && (length(x) != n || NROW(x) != n))
      stop("cluster, fuzzy and weights must have one entry per observation")
  }
  if (!is.null(covs)) {
    if (NROW(covs) != n) stop("covs must have one row per observation")
    covs <- as.matrix(covs)
  }
  y <- if (is.data.frame(data)) data[[1]] else data[, 1]
  x <- if (is.data.frame(data)) data[[2]] else data[, 2]
  if (!is.numeric(y) || !is.numeric(x)) stop("outcome and running variable must be numeric")
  ok <- stats::complete.cases(y, x)
  for (v in list(cluster, fuzzy, covs, weights)) {
    if (!is.null(v)) ok <- ok & stats::complete.cases(v)
  }
  if (!is.null(weights)) {
    if (!is.numeric(weights) || any(is.infinite(weights[idx]))) stop("weights must be finite")
    if (any(weights[idx] < 0, na.rm = TRUE)) stop("weights must be nonnegative")
    ok <- ok & weights > 0
  }
  idx <- idx[ok[idx]]
  if (!all(is.finite(y[idx])) || !all(is.finite(x[idx])) ||
      !any(x[idx] < cutoff) || !any(x[idx] >= cutoff))
    stop("need finite data on both sides of the cutoff")
  list(Y = y[idx], R = x[idx], cluster = cluster[idx], fuzzy = fuzzy[idx],
       weights = weights[idx], covs = if (!is.null(covs)) covs[idx, , drop = FALSE])
}

rdpower.counts <- function(x, cutoff, cluster, left = Inf, right = Inf) {
  lo <- x < cutoff & x >= cutoff - left
  hi <- x >= cutoff & x <= cutoff + right
  if (is.null(cluster)) return(c(sum(lo), sum(hi)))
  c(length(unique(cluster[lo])), length(unique(cluster[hi])))
}

rdpower.variances <- function(fit, n, hl, hr, deriv, scalepar) {
  # RDROBUST returns coefficient covariance matrices before transforming
  # the derivative. Counts for planning are additive across sides.
  i <- 1 + deriv
  mult <- n * (scalepar * factorial(deriv))^2
  left <- mult * hl^(1 + 2 * deriv)
  right <- mult * hr^(1 + 2 * deriv)
  list(rb.l = left * fit$V_rb_l[i, i], rb.r = right * fit$V_rb_r[i, i],
       cl.l = left * fit$V_cl_l[i, i], cl.r = right * fit$V_cl_r[i, i])
}

rdpower.limits <- function(limits, lower, upper) {
  if (is.null(limits)) return(c(lower, upper))
  if (!is.numeric(limits) || length(limits) != 2L ||
      any(!is.finite(limits)) || limits[1] >= limits[2])
    stop("graph.range must contain two increasing limits")
  limits
}
