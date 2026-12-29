###################################################################
# rdsampsi: sample size calculations for RD designs
# !version 3.0.2 29-Dec-2026
# Authors: Matias D. Cattaneo, Rocio Titiunik, Gonzalo Vazquez-Bare
###################################################################

#' Sample Size Calculations for RD Designs
#'
#' \code{rdsampsi()} performs sample size calculations for RD designs.
#'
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
#' Cattaneo, M. D., R. Titiunik and G. Vazquez-Bare. (2019). \href{https://rdpackages.github.io/references/Cattaneo-Titiunik-VazquezBare_2019_Stata.pdf}{Power Calculations for Regression Discontinuity Designs}. \emph{Stata Journal}, 19(1): 210-245.
#'
#'
#' @param data a matrix (Y,R) containing the outcome variable and the running variable (as column vectors).
#' @param cutoff the RD cutoff (default is 0).
#' @param tau specifies the treatment effect under the alternative at which the power function is evaluated. The default is half the standard deviation of the outcome for the untreated group.
#' @param alpha specifies the significance level for the power function. Default is 0.05.
#' @param beta specifies the desired power, strictly between \code{alpha} and one. Default is 0.8. A zero effect or an effect canceled by bias gives a missing sample size for that method.
#' @param nsamples sets the total sample size to the left, sample size to the left inside the bandwidth, total sample size to the right and sample size to the right of the cutoff inside the bandwidth to calculate the variance when the running variable is not specified. When not specified, the values are calculated using the running variable.
#' @param samph sets the bandwidths at each side of the cutoff for power calculation. The first number is the bandwidth to the left of the cutoff and the second number is the bandwidth to the right.  Default values are the bandwidths used by \code{rdrobust}.
#' @param bias left and right bias constants in that order, estimated by \code{rdrobust} by default. Keep both signs. Conventional inference subtracts the bandwidth-adjusted left contribution from the right contribution.
#' @param variance sets the left and right variance constants for both methods in the units of the target estimand. Only estimated variances are adjusted for derivative order and scaling. By default, \code{rdrobust} estimates separate robust bias-corrected and conventional variances.
#' @param nratio specifies the proportion of treated units in the window. Default is the ratio of the standard deviation of the treated to the sum of the standard deviations for treated and controls.
#' @param init.cond sets the initial condition for the Newton-Raphson algorithm that finds the sample size.  Default is the number of eligible observations.
#' @param plot plots the power function using the conventional and robust bias corrected standard errors from \code{rdrobust}.
#' @param graph.range range of the plot.
#' @param covs option for \code{rdrobust()}: specifies additional covariates to be used for estimation and inference.
#' @param covs_drop option for \code{rdrobust()}: if TRUE, it checks for collinear additional covariates and drops them. Default is TRUE.
#' @param deriv option for \code{rdrobust()}: specifies the order of the derivative of the regression functions to be estimated.
#' @param p option for \code{rdrobust()}: specifies the order of the local-polynomial used to construct the point-estimator.
#' @param q option for \code{rdrobust()}: specifies the order of the local-polynomial used to construct the bias-correction.
#' @param h option for \code{rdrobust()}: specifies the values of the main bandwidth to be used on the left and on the right of the cutoff, respectively.
#' @param b option for \code{rdrobust()}: specifies the values of the bias bandwidth $b$ to be used on the left and on the right of the cutoff, respectively.
#' @param rho option for \code{rdrobust()}: specifies the value of \code{rho} so that the bias bandwidth \code{b} equals \code{b=h/rho}.
#' @param kernel option for \code{rdrobust()}: kernel function used to construct the local-polynomial estimators.
#' @param bwselect option for \code{rdrobust()}: specifies the bandwidth selection procedure to be used.
#' @param vce option for \code{rdrobust()}: specifies the variance-covariance estimator. Current options are \code{nn}, \code{hc0}, \code{hc1}, \code{hc2}, \code{hc3}, and, with \code{cluster} specified, \code{cr1}, \code{cr2}, and \code{cr3}.
#' @param cluster cluster IDs for cluster-robust inference. Planning counts an ID once per side where observed. A shared ID contributes twice to planning totals.
#' @param nnmatch option for \code{rdrobust()}: minimum number of neighbors for \code{vce=nn}. Default is \code{nnmatch=3}.
#' @param scalepar option for \code{rdrobust()}: specifies scaling factor for RD parameter of interest.
#' @param scaleregul option for \code{rdrobust()}: specifies scaling factor for the regularization terms of bandwidth selectors.
#' @param sharpbw option for \code{rdrobust()}: if \code{TRUE}, fuzzy RD estimation uses bandwidth selection for the sharp RD model.
#' @param fuzzy option for \code{rdrobust()}: specifies the treatment status variable used to implement fuzzy RD estimation.
#' @param level option for \code{rdrobust()}: sets the confidence level for confidence intervals.
#' @param weights option for \code{rdrobust()}: is the variable used for optional weighting of the estimation procedure. The unit-specific weights multiply the kernel function. Estimation and planning use complete cases with positive weights after subsetting.
#' @param masspoints option for \code{rdrobust()}: checks and controls for repeated observations in tue running variable.
#' @param bwcheck option for \code{rdrobust()}: if a positive integer is provided, the preliminary bandwidth used in the calculations is enlarged so that at least \code{bwcheck} unique observations are used.
#' @param bwrestrict option for \code{rdrobust()}: if TRUE, computed bandwidths are restricted to lie withing the range of \code{x}. Default is \code{bwrestrict=TRUE}.
#' @param stdvars option for \code{rdrobust()}: if \code{TRUE}, \code{x} and \code{y} are standardized before computing the bandwidths. Default is \code{stdvars=FALSE}.
#' @param subset option for \code{rdrobust()}: optional vector specifying a subset of observations to use.
#' @param ginv.tol option for \code{rdrobust()}: tolerance used to invert matrices involving covariates when \code{covs_drop=TRUE}.
#'
#' @return
#' \item{alpha}{significance level}
#' \item{beta}{desired power}
#' \item{tau}{treatment effect under alternative hypothesis}
#' \item{sampsi.h.tot}{total number of observations inside the window}
#' \item{sampsi.h.r}{number of observations inside the window to the right of the cutoff}
#' \item{sampsi.h.l}{number of observations inside the window to the left of the cutoff}
#' \item{N.r}{Total sample size to the right of the cutoff}
#' \item{Nh.l, Nh.r}{Left and right counts in the sampling window.}
#' \item{N.l}{Total sample size to the left of the cutoff}
#' \item{n.clusters}{Distinct cluster IDs in the eligible sample, when clustering is used.}
#' \item{samph.r}{bandwidth to the right of the cutoff}
#' \item{samph.l}{bandwidth to the left of the cutoff}
#' \item{var.r}{Robust bias corrected variance to the right of the cutoff}
#' \item{var.l}{Robust bias corrected variance to the left of the cutoff}
#' \item{sampsi.h.tot.cl}{implied total number of observations inside the window using conventional s.e.}
#' \item{sampsi.h.r.cl}{number of observations inside the window to the right of the cutoff using conventional s.e.}
#' \item{sampsi.h.l.cl}{number of observations inside the window to the left of the cutoff using conventional s.e.}
#' \item{sampsi.tot, sampsi.tot.cl}{Required total sample sizes for robust and conventional inference. Shared clusters count once per side.}
#' \item{no.iter}{Number of iterations for the robust sample size.}
#' \item{init.cond}{initial condition of the Newton-Raphson algorithm}
#'
#'
#' @examples
#' # Toy dataset
#' X <- array(rnorm(2000),dim=c(1000,2))
#' R <- X[,1] + X[,2] + rnorm(1000)
#' Y <- 1 + R -.5*R^2 + .3*R^3 + (R>=0) + rnorm(1000)
#' # Sample size to achieve power of 0.8 against tau = 1
#' tmp <- rdsampsi(data=cbind(Y,R),tau=1)
#' # Sample size against tau = 1 including covariates
#' tmp <- rdsampsi(data=cbind(Y,R),tau=1,covs=X)
#'
#'
#' @export

rdsampsi <- function(data = NULL,
                    cutoff = 0,
                    tau = NULL,
                    alpha = 0.05,
                    beta = 0.8,
                    samph = NULL,
                    nsamples = NULL,
                    bias = NULL,
                    variance = NULL,
                    nratio = NULL,
                    init.cond = NULL,
                    plot = FALSE,
                    graph.range = NULL,

                    covs = NULL,
                    covs_drop = TRUE,
                    deriv = 0,
                    p = 1,
                    q = NULL,
                    h = NULL,
                    b = NULL,
                    rho = NULL,
                    kernel = 'triangular',
                    bwselect = 'mserd',
                    vce = 'nn',
                    cluster = NULL,
                    nnmatch = 3,
                    scalepar = 1,
                    scaleregul = 1,
                    sharpbw = FALSE,
                    fuzzy = NULL,
                    level = 95,
                    weights = NULL,
                    masspoints = 'adjust',
                    bwcheck = NULL,
                    bwrestrict = TRUE,
                    stdvars = FALSE,
                    subset = NULL,
                    ginv.tol = 1e-20){

  #################################################################
  # Options, default values and error checking
  #################################################################

  rdpower.check.design(alpha, cutoff, p, deriv, scalepar, samph, bias, variance)
  rdpower.scalar(beta, "beta")
  if (alpha >= beta || beta >= 1) stop("require 0 < alpha < beta < 1")
  if (!is.null(init.cond)) rdpower.scalar(init.cond, "init.cond")
  if (!is.null(tau)) rdpower.scalar(tau, "tau")
  if (is.null(data)) {
    if (is.null(nsamples) || is.null(bias) || is.null(variance) ||
        is.null(samph) || is.null(init.cond) || is.null(tau))
      stop("incomplete design for calculation without data")
    rdpower.nsamples(nsamples, cluster)
    nminus <- nsamples[1]
    n.hnew.l <- nsamples[2]
    nplus <- nsamples[3]
    n.hnew.r <- nsamples[4]
  } else {
    if (!is.null(nsamples)) warning("nsamples ignored when data is specified")
    sample <- rdpower.sample(data, cutoff, subset, cluster, covs, fuzzy, weights)
    Y <- sample$Y
    R <- sample$R
    cluster <- sample$cluster
    counts <- rdpower.counts(R, cutoff, cluster)
    nminus <- counts[1]
    nplus <- counts[2]
  }

  if (!is.null(samph)){
    if (length(samph)==1){
      hnew.l <- samph
      hnew.r <- samph
    } else if (length(samph)==2){
      hnew.l <- samph[1]
      hnew.r <- samph[2]
    } else{
      stop('samph incorrectly specified')
    }
  }

  if (!is.null(bias)){
    if (length(bias)==1){stop('need to specify both Bl and Br')}
    else if (length(bias)==2){
      bias.l <- bias[1]
      bias.r <- bias[2]
    }
    else {stop('bias incorrectly specified')}
  }

  if (!is.null(variance)){
    if (min(variance)<=0){stop('variances have to be >0')}
    if (length(variance)==1){stop('need to specify both Vl and Vr')}
    else if (length(variance)==2){
      vl <- variance[1]
      vr <- variance[2]
    }
    else {stop('variance incorrectly specified')}
    vl.cl <- vl
    vr.cl <- vr
  }

  if (!is.null(variance) & is.null(samph)){stop('need to set samph when variance is specified')}
  if (!is.null(nratio)){
    rdpower.scalar(nratio, "nratio")
    nratio.cl <- nratio
    if (nratio >= 1 | nratio <= 0){
      stop('nratio has to be in (0,1)')
    }
  }

  if (is.null(q)){ q <- p + 1}
  vce <- rdpower.current.vce(vce)


  #################################################################
  # Bias and variance
  #################################################################

  if (!is.null(data)){
    fit <- is.null(bias) || is.null(variance)
    if (fit){
      aux <- rdrobust::rdrobust(Y,R,c=cutoff,covs=sample$covs,covs_drop=covs_drop,ginv.tol=ginv.tol,
                     deriv=deriv,p=p,q=q,h=h,b=b,rho=rho,cluster=cluster,
                     kernel=kernel,bwselect=bwselect,vce=vce,nnmatch=nnmatch,scalepar=scalepar,scaleregul=scaleregul,
                     sharpbw=sharpbw,fuzzy=sample$fuzzy,level=level,weights=sample$weights,
                     masspoints=masspoints,bwcheck=bwcheck,bwrestrict=bwrestrict,stdvars=stdvars)

      h.aux <- aux$bws
      h.l <- h.aux[1,1]
      h.r <- h.aux[1,2]

      if (is.null(bias)){
        bias <- aux$bias
        bias.l <- bias[1]/(h.l^(1+p-deriv))
        bias.r <- bias[2]/(h.r^(1+p-deriv))
      }

      if (is.null(variance)) {
        constants <- rdpower.variances(aux, nminus + nplus, h.l, h.r, deriv, scalepar)
        vl <- constants$rb.l
        vr <- constants$rb.r
        vl.cl <- constants$cl.l
        vr.cl <- constants$cl.r
      }
    }

    if (is.null(samph)) {
      hnew.l <- h.l
      hnew.r <- h.r
    }
    window <- rdpower.counts(R, cutoff, cluster, hnew.l, hnew.r)
    if (any(window == 0))
      stop("sampling window must contain observations on both sides")
    n.hnew.l <- window[1]
    n.hnew.r <- window[2]
    if (is.null(tau)) {
      controls <- Y[R >= cutoff - hnew.l & R < cutoff]
      if (length(controls) < 2L) stop("provide tau when fewer than two controls are in the window")
      tau <- 0.5 * sd(controls)
    }
  }

  # Bias adjustment

  bias <- bias.r*hnew.r^(1+p-deriv) - bias.l*hnew.l^(1+p-deriv)

  # Variance adjustment

  V.rbc <- vl/(hnew.l^(1+2*deriv)) + vr/(hnew.r^(1+2*deriv))
  stilde <- sqrt(V.rbc)
  V.cl <- vl.cl/(hnew.l^(1+2*deriv)) + vr.cl/(hnew.r^(1+2*deriv))
  stilde.cl <- sqrt(V.cl)


  #################################################################
  # Sample size calculation
  #################################################################

  # Critical value

  z <- qnorm(alpha/2, lower.tail = FALSE)

  # Set initial value for Newton-Raphson

  if (is.null(init.cond)){
    init.cond <- length(Y)
  }

  # Find m

  maux <- rdpower.powerNR(init.cond,tau,stilde,z,beta)
  m <- maux$m

  maux1 <- rdpower.powerNR(init.cond,tau+bias,stilde.cl,z,beta)
  m.cl <- maux1$m

  # Adjust m to find sample sizes

  if (is.null(nratio)){
    nratio <- sqrt(vr)/(sqrt(vr)+sqrt(vl))
    nratio.cl <- sqrt(vr.cl)/(sqrt(vr.cl)+sqrt(vl.cl))
  }

  denom <- nratio*nplus/n.hnew.r + (1-nratio)*nminus/n.hnew.l
  denom.cl <- nratio.cl*nplus/n.hnew.r + (1-nratio.cl)*nminus/n.hnew.l

  M <- m/denom
  Mr <- rdpower.ceiling(M*nratio)
  Ml <- rdpower.ceiling(M*(1-nratio))
  M <- Ml + Mr

  M.cl <- m.cl/denom.cl
  Mr.cl <- rdpower.ceiling(M.cl*nratio.cl)
  Ml.cl <- rdpower.ceiling(M.cl*(1-nratio.cl))
  M.cl <- Ml.cl + Mr.cl

  #################################################################
  # Descriptive statistics for display
  #################################################################

  if (!is.null(data)){

    # Left panel

    nplus.disp <- sum(R>=cutoff)
    nminus.disp <- sum(R<cutoff)

    if (!fit){
      hl <- hnew.l
      hr <- hnew.r
    } else{
      hl <- h.l
      hr <- h.r
    }

    n.hnew.r.disp <- sum(R>=cutoff & R<= cutoff + hr)
    n.hnew.l.disp <- sum(R<cutoff & R>= cutoff - hl)

    if (!is.null(cluster)) {
      gminus <- nminus
      gplus <- nplus
      fit.counts <- rdpower.counts(R, cutoff, cluster, hl, hr)
      gminus_h_l <- fit.counts[1]
      gplus_h_r <- fit.counts[2]
    }

    # Right panel

    N.disp <- length(Y)

    if (fit){
      bwselect <- aux$bwselect
      kernel_type <- aux$kernel
      vce_type <- aux$vce
    } else{
      bwselect <- NA
      kernel_type <- NA
      vce_type <- NA
    }


  } else{

    # Left panel

    nplus.disp <- NA
    nminus.disp <- NA
    n.hnew.l.disp <- NA
    n.hnew.r.disp <- NA

    hl <- NA
    hr <- NA
    p <- NA

    # Right panel

    N.disp <- NA
    bwselect <- NA
    kernel_type <- NA
    vce_type <- NA
  }

  # Size distortion

  se_cl_aux <- stilde.cl / sqrt(m.cl)
  size_dist <- if (bias == 0) 0 else max(0, pnorm(-bias/se_cl_aux-z) + pnorm(bias/se_cl_aux-z) - alpha)


  #################################################################
  # Power function plot
  #################################################################

  if (plot==TRUE){

    limits <- rdpower.limits(graph.range, 0, nminus + nplus)
    left <- limits[1]
    right <- limits[2]
    if (left < 0) stop("sample sizes must be nonnegative")

    plot(function(x) 1 - pnorm(sqrt(x*denom)*tau/stilde+z) + pnorm(sqrt(x*denom)*tau/stilde-z),
          from=left,to=right,xlab='total sample size in window',ylab='power',xlim=c(left,right))
    title('Power function')
    if (is.finite(M)) abline(v=M,lty=2,col='gray50')
    abline(h=beta,lty=2,col='gray50')
    plot(function(x) 1 - pnorm(sqrt(x*denom.cl)*(tau+bias)/stilde.cl+z) + pnorm(sqrt(x*denom.cl)*(tau+bias)/stilde.cl-z),
          add=TRUE,lty=2)
    legend('bottomleft',legend=c('robust bc','conventional'),lty=c(1,2),bty='n')
  }

  #################################################################
  # Return values
  #################################################################

  output <- list(sampsi.h.tot = M,
                sampsi.h.r = Mr,
                sampsi.h.l = Ml,
                sampsi.tot = m,
                N.r = nplus,
                N.l = nminus,
                Nh.r = n.hnew.r,
                Nh.l = n.hnew.l,
                bias.r = bias.r,
                bias.l = bias.l,
                var.r = vr,
                var.l = vl,
                samph.r = hnew.r,
                samph.l = hnew.l,
                tau = tau,
                beta = beta,
                alpha = alpha,
                init.cond = init.cond,
                no.iter = maux$iter,
                sampsi.h.tot.cl = M.cl,
                sampsi.h.r.cl = Mr.cl,
                sampsi.h.l.cl = Ml.cl,
                sampsi.tot.cl = m.cl,
                var.r.cl = vr.cl,
                var.l.cl = vl.cl)

  output$.display <- list(N.disp = N.disp,
                          bwselect = bwselect,
                          kernel_type = kernel_type,
                          vce_type = vce_type,
                          deriv = deriv,
                          cutoff = cutoff,
                          nminus.disp = nminus.disp,
                          nplus.disp = nplus.disp,
                          n.hnew.l.disp = n.hnew.l.disp,
                          n.hnew.r.disp = n.hnew.r.disp,
                          hl = hl,
                          hr = hr,
                          p = p,
                          clustered = !is.null(cluster),
                          gminus = if (!is.null(cluster)) gminus else NULL,
                          gplus = if (!is.null(cluster)) gplus else NULL,
                          gminus_h_l = if (!is.null(cluster)) gminus_h_l else NULL,
                          gplus_h_r = if (!is.null(cluster)) gplus_h_r else NULL,
                          hnew.l = hnew.l,
                          hnew.r = hnew.r,
                          Ml = Ml,
                          Mr = Mr,
                          M = M,
                          nratio = nratio,
                          Ml.cl = Ml.cl,
                          Mr.cl = Mr.cl,
                          M.cl = M.cl,
                          nratio.cl = nratio.cl,
                          size.dist = size_dist)
  if (!is.null(cluster)) output$n.clusters <- length(unique(cluster))
  output$call <- match.call()
  class(output) <- "rdsampsi"

  return(output)

}
