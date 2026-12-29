#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
from scipy.stats import norm
from ._utils import design_ceiling

_EPS = np.finfo(float).eps
_MIN_DERIVATIVE = 1e-5

#################################################################
# Power function
#################################################################

def rdpower_powerfun(n, tau, stilde, z):
    x = 1 - norm.cdf(np.sqrt(n)*tau/stilde + z) + norm.cdf(np.sqrt(n)*tau/stilde - z)
    return x

#################################################################
# Power function derivative w.r.t. n
#################################################################

def rdpower_powerfun_dot(n, tau, stilde, z):
    x = (norm.pdf(np.sqrt(n)*tau/stilde - z) - norm.pdf(np.sqrt(n)*tau/stilde + z)) * tau / (2 * stilde * np.sqrt(n))
    return x

#################################################################
# Power function derivative w.r.t. tau
#################################################################

def rdpower_powerfun_dot_tau(n, tau, stilde, z):
    x = (norm.pdf(np.sqrt(n)*tau/stilde - z) - norm.pdf(np.sqrt(n)*tau/stilde + z)) * np.sqrt(n) / stilde
    return x

#################################################################
# Newton-Raphson for sample size calculation
#################################################################

def rdpower_powerNR(x0, tau, stilde, z, beta):
    if not np.all(np.isfinite([x0, tau, stilde, z])) or x0 <= 0 or stilde <= 0:
        raise ValueError("Invalid sample size calculation inputs")
    if tau == 0:
        return {'m': np.nan, 'iter': 0, 'powercheck': np.nan}

    # Retain the usual Newton steps, but bound the search for a usable slope.
    iteration = 0
    while iteration < 100:
        iteration += 1
        slope = rdpower_powerfun_dot(x0, tau, stilde, z)
        power = rdpower_powerfun(x0, tau, stilde, z)
        if slope < _MIN_DERIVATIVE:
            x0 *= 1.2 if power <= beta else 0.8
            continue
        x1 = x0 - (power - beta) / slope
        k = 1
        while x1 < 2 and iteration < 100:
            x1 = x0 - k * (power - beta) / slope
            k /= 2
            iteration += 1
        if x1 < 2:
            break
        check = rdpower_powerfun(x1, tau, stilde, z)
        if abs(check - beta) <= _EPS:
            return {'m': design_ceiling(x1), 'iter': iteration, 'powercheck': check}
        x0 = x1

    # Tiny effects can make every sample-size derivative nearly zero.
    root = rdpower_powerNR_mde(1, z, 1, z, beta)
    m = max(2, design_ceiling((root['mde'] * stilde / tau) ** 2))
    return {'m': m, 'iter': iteration + root['iter'], 'powercheck': root['powercheck']}


def rdpower_powerNR_mde(n, tau0, stilde, z, beta):
    if not np.all(np.isfinite([n, tau0, stilde, z])) or n <= 0 or stilde <= 0:
        raise ValueError("Invalid MDE calculation inputs")

    # Bracket the increasing branch. At the upper endpoint the standardized
    # shift exceeds the critical value by ten standard errors.
    lo = 0.0
    hi = (z + 10) * stilde / np.sqrt(n)
    if not lo < tau0 < hi:
        tau0 = (lo + hi) / 2
    for iteration in range(1, 101):
        power = rdpower_powerfun(n, tau0, stilde, z)
        if abs(power - beta) <= _EPS:
            return {'mde': tau0, 'iter': iteration, 'powercheck': power}
        if power < beta:
            lo = tau0
        else:
            hi = tau0
        slope = rdpower_powerfun_dot_tau(n, tau0, stilde, z)
        candidate = tau0 - (power - beta) / slope if slope > 0 else lo
        if not lo < candidate < hi:
            candidate = (lo + hi) / 2
        if candidate == tau0:
            break
        tau0 = candidate

    power = rdpower_powerfun(n, tau0, stilde, z)
    if abs(power - beta) > 1e-12:
        raise RuntimeError("MDE calculation failed to converge")
    return {'mde': tau0, 'iter': iteration, 'powercheck': power}
