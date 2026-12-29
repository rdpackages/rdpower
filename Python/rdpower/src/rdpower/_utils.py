#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import math

import numpy as np
import pandas as pd
from scipy.stats import norm
from rdrobust import rdrobust


def as_y_r(data):
    """Return outcome and running-variable columns from a DataFrame or array."""
    if hasattr(data, "iloc"):
        if data.ndim != 2:
            raise ValueError("data must be a two-column matrix")
        ncol = data.shape[1]
    else:
        data = np.asarray(data)
        if data.ndim != 2:
            raise ValueError('data must be a two-column matrix')
        ncol = data.shape[1]

    if ncol < 2:
        raise ValueError('Too few variables specified in data')
    if ncol > 2:
        raise ValueError('Too many variables specified in data')

    if hasattr(data, "iloc"):
        return data.iloc[:, 0].to_numpy(), data.iloc[:, 1].to_numpy()

    return data[:, 0], data[:, 1]


def as_1d_array(value):
    values = np.atleast_1d(np.asarray(value, dtype=float))
    if values.ndim != 1 or not values.size or not np.isfinite(values).all():
        raise ValueError("expected a nonempty vector of finite numbers")
    return values


def check_scalar(name, value):
    if not isinstance(value, (int, float, np.integer, np.floating)) or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite scalar")


def check_design(alpha, cutoff, p, deriv, scalepar, samph, data, nsamples, cluster):
    for name, value in (("alpha", alpha), ("cutoff", cutoff), ("p", p),
                        ("deriv", deriv), ("scalepar", scalepar)):
        check_scalar(name, value)
    if not 0 < alpha < 1:
        raise ValueError("Require 0 < alpha < 1")
    if p % 1 or deriv % 1 or not 0 <= deriv <= p <= 20:
        raise ValueError("Require integer orders with 0 <= deriv <= p <= 20")
    if scalepar == 0:
        raise ValueError("scalepar must be nonzero")
    if samph is not None and np.any(as_1d_array(samph) <= 0):
        raise ValueError("sampling bandwidths must be positive")
    if data is None:
        if cluster is not None:
            raise ValueError("cluster requires data")
        if nsamples is None:
            raise ValueError("supply data or nsamples")
        n = as_1d_array(nsamples)
        if n.size != 4 or np.any(n <= 0) or np.any(n % 1):
            raise ValueError("nsamples must contain four positive integers")
        if n[1] > n[0] or n[3] > n[2]:
            raise ValueError("in-window counts cannot exceed side totals")
        return tuple(int(x) for x in n)
    if nsamples is not None:
        print("nsamples ignored when data is specified")


def graph_limits(graph_range, left, right):
    if graph_range is None:
        return left, right
    limits = as_1d_array(graph_range)
    if limits.size != 2 or limits[0] >= limits[1]:
        raise ValueError("graph_range must contain two increasing limits")
    return limits


def current_vce(vce):
    if vce is None or not isinstance(vce, str):
        return vce

    vce = vce.lower()
    if vce in {"cluster", "nncluster"}:
        raise ValueError(
            "vce='cluster' and vce='nncluster' are no longer RDROBUST "
            "Python/R options. Use cluster=... with vce='cr1', 'cr2', "
            "or 'cr3'."
        )
    return vce


def estimation_sample(data, cutoff, subset, cluster, covs, fuzzy, weights):
    """Use the same eligible rows for estimation, planning, and display."""
    y, x = as_y_r(data)
    n = len(y)
    index = np.arange(n)
    if subset is not None:
        sub = np.asarray(subset)
        if sub.ndim != 1:
            raise ValueError("subset must be one-dimensional")
        if sub.dtype == bool:
            if sub.size != n:
                raise ValueError("Boolean subset must have the same length as data")
            index = index[sub]
        elif (sub.dtype.kind in "iuf" and np.isfinite(sub).all()
              and np.all((sub >= 0) & (sub < n) & (sub % 1 == 0))):
            index = sub.astype(int)
        else:
            raise ValueError(f"subset must be boolean or integer indices in 0..{n-1}")

    def aligned(value, name):
        if value is None:
            return None
        a = np.asarray(value)
        if a.ndim not in (1, 2) or len(a) != n or (name != "covs" and a.size != n):
            raise ValueError(f"{name} must have one row per observation")
        return (a if name == "covs" else a.reshape(-1))[index]

    y, x = y[index], x[index]
    cluster = aligned(cluster, "cluster")
    covs = aligned(covs, "covs")
    fuzzy = aligned(fuzzy, "fuzzy")
    weights = aligned(weights, "weights")
    mask = pd.notna(y) & pd.notna(x)
    for value in (cluster, covs, fuzzy, weights):
        if value is not None:
            mask &= np.all(pd.notna(value), axis=-1) if value.ndim == 2 else pd.notna(value)
    if weights is not None:
        present = weights[pd.notna(weights)].astype(float)
        if not np.isfinite(present).all():
            raise ValueError("weights must be finite")
        if np.any(present < 0):
            raise ValueError("weights must be nonnegative")
        mask &= np.asarray(pd.Series(weights).gt(0).fillna(False), dtype=bool)
    y, x = y[mask].astype(float), x[mask].astype(float)
    if not (np.isfinite(y).all() and np.isfinite(x).all()
            and np.any(x < cutoff) and np.any(x >= cutoff)):
        raise ValueError("need finite data on both sides of the cutoff")
    return (y, x, *(v[mask] if v is not None else None for v in (cluster, covs, fuzzy, weights)))


def side_counts(x, cutoff, cluster, left=None, right=None):
    lo, hi = x < cutoff, x >= cutoff
    if left is not None:
        lo &= x >= cutoff - left
        hi &= x <= cutoff + right
    if cluster is None:
        return int(lo.sum()), int(hi.sum())
    return len(pd.unique(cluster[lo])), len(pd.unique(cluster[hi]))


def fit_rd(*args, **kwargs):
    try:
        return rdrobust(*args, **kwargs)
    except UnboundLocalError as exc:
        if kwargs.get("deriv", 0) >= 2 and "rdmodel" in str(exc):
            raise RuntimeError("This version of rdrobust cannot fit higher derivatives. "
                               "Update rdrobust (tested with 2.1.4).") from exc
        raise


def variance_constants(fit, n, h_l, h_r, deriv, scalepar):
    # RDROBUST returns coefficient covariance matrices before transforming
    # the derivative. The design size counts a shared cluster on each side.
    multiplier = n * (scalepar * math.factorial(deriv)) ** 2
    left = multiplier * h_l ** (1 + 2 * deriv)
    right = multiplier * h_r ** (1 + 2 * deriv)
    return (left * fit.V_rb_l[deriv, deriv], right * fit.V_rb_r[deriv, deriv],
            left * fit.V_cl_l[deriv, deriv], right * fit.V_cl_r[deriv, deriv])


def default_effect(y, x, cutoff, left):
    controls = y[(x >= cutoff - left) & (x < cutoff)]
    if len(controls) < 2:
        raise ValueError("provide tau when fewer than two controls are in the window")
    return 0.5 * np.std(controls, ddof=1)


def design_ceiling(x):
    """Avoid rounding a computed integer up by one due to floating point noise."""
    if not np.isfinite(x):
        return x
    nearest = round(x)
    if nearest > 0 and abs(x - nearest) <= min(1e-6, 64 * np.finfo(float).eps * x):
        return float(nearest)
    return np.ceil(x)


def two_sided_power(effect, se, z):
    effect = np.asarray(effect)
    out = norm.cdf(-effect / se - z) + norm.cdf(effect / se - z)
    return out.item() if np.ndim(out) == 0 else out
