###################################################################
# Auxiliary functions for rdpower
# !version 3.0.2 29-Dec-2026
# Authors: Matias D. Cattaneo, Rocio Titiunik, Gonzalo Vazquez-Bare
###################################################################


#################################################################
# Power function
#################################################################

rdpower.powerfun <- function(n,tau,stilde,z){

  x <- 1 - pnorm(sqrt(n)*tau/stilde+z) + pnorm(sqrt(n)*tau/stilde-z)

  return(x)

}

#################################################################
# Power function derivative w.r.t. n
#################################################################

rdpower.powerfun.dot <- function(n,tau,stilde,z){

  x <- (dnorm(sqrt(n)*tau/stilde-z)-dnorm(sqrt(n)*tau/stilde+z))*tau/(2*stilde*sqrt(n))

  return(x)

}

#################################################################
# Power function derivative w.r.t. tau
#################################################################

rdpower.powerfun.dot.tau <- function(n,tau,stilde,z){

  x <- (dnorm(sqrt(n)*tau/stilde-z)-dnorm(sqrt(n)*tau/stilde+z))*sqrt(n)/stilde

  return(x)

}

#################################################################
# Newton-Raphson for sample size calculation
#################################################################

rdpower.powerNR <- function(x0, tau, stilde, z, beta) {
  if (!is.finite(x0) || x0 <= 0 || !is.finite(stilde) || stilde <= 0 ||
      !is.finite(tau) || !is.finite(z)) stop("invalid sample size calculation inputs")
  if (tau == 0) return(list(m = NA_real_, iter = 0L, powercheck = NA_real_))

  # Retain the usual Newton steps, but bound the search for a usable slope.
  iter <- 0L
  while (iter < 100) {
    iter <- iter + 1L
    slope <- rdpower.powerfun.dot(x0, tau, stilde, z)
    power <- rdpower.powerfun(x0, tau, stilde, z)
    if (slope < 1e-5) {
      x0 <- x0 * (if (power <= beta) 1.2 else 0.8)
      next
    }
    x1 <- x0 - (power - beta) / slope
    k <- 1
    while (x1 < 2 && iter < 100) {
      x1 <- x0 - k * (power - beta) / slope
      k <- k / 2
      iter <- iter + 1L
    }
    if (x1 < 2) break
    check <- rdpower.powerfun(x1, tau, stilde, z)
    if (abs(check - beta) <= .Machine$double.eps) {
      return(list(m = rdpower.ceiling(x1), iter = iter, powercheck = check))
    }
    x0 <- x1
  }

  # Small effects can make every sample-size derivative nearly zero.
  # Invert the same power function in standardized effect units instead.
  root <- rdpower.powerNR.mde(1, z, 1, z, beta)
  m <- max(2, rdpower.ceiling((root$mde * stilde / tau)^2))
  list(m = m, iter = iter + root$iter, powercheck = root$powercheck)
}

rdpower.powerNR.mde <- function(n, tau0, stilde, z, beta) {
  if (!is.finite(n) || n <= 0 || !is.finite(stilde) || stilde <= 0 ||
      !is.finite(z) || !is.finite(tau0)) stop("invalid MDE calculation inputs")

  # Power is increasing on the positive half-line. At the upper endpoint
  # the standardized shift exceeds the critical value by ten standard errors.
  lo <- 0
  hi <- (z + 10) * stilde / sqrt(n)
  if (tau0 <= lo || tau0 >= hi) tau0 <- (lo + hi) / 2
  for (iter in seq_len(100)) {
    power <- rdpower.powerfun(n, tau0, stilde, z)
    if (abs(power - beta) <= .Machine$double.eps) {
      return(list(mde = tau0, iter = iter, powercheck = power))
    }
    if (power < beta) lo <- tau0 else hi <- tau0
    slope <- rdpower.powerfun.dot.tau(n, tau0, stilde, z)
    candidate <- if (slope > 0) tau0 - (power - beta) / slope else lo
    if (candidate <= lo || candidate >= hi) candidate <- (lo + hi) / 2
    if (candidate == tau0) break
    tau0 <- candidate
  }
  power <- rdpower.powerfun(n, tau0, stilde, z)
  if (abs(power - beta) > 1e-12) stop("MDE calculation failed to converge")
  list(mde = tau0, iter = iter, powercheck = power)
}

# Treat roundoff near an integer separately from fractional allocations.
rdpower.ceiling <- function(x) {
  if (!is.finite(x)) return(x)
  nearest <- round(x)
  if (nearest > 0 && abs(x - nearest) <= min(1e-6, 64 * .Machine$double.eps * x))
    return(nearest)
  ceiling(x)
}
