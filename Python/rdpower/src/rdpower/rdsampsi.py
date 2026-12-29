#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
from scipy.stats import norm
import matplotlib.pyplot as plt
import math
from rdpower._utils import (
    as_1d_array, check_design, check_scalar, current_vce, estimation_sample,
    fit_rd, side_counts, variance_constants, default_effect, graph_limits, two_sided_power, design_ceiling,
)
from rdpower.rdpower_fun import rdpower_powerNR

def rdsampsi(data=None,
             cutoff=0,
             tau=None,
             alpha=0.05,
             beta=0.8,
             samph=None,
             nsamples=None,
             all=False,
             bias=None,
             variance=None,
             nratio=None,
             init_cond=None,
             plot=False,
             graph_range=None,
             covs=None,
             covs_drop=True,
             deriv=0,
             p=1,
             q=None,
             h=None,
             b=None,
             rho=None,
             kernel='triangular',
             bwselect='mserd',
             vce='nn',
             cluster=None,
             nnmatch=3,
             scalepar=1,
             scaleregul=1,
             sharpbw=False,
             fuzzy=None,
             level=95,
             weights=None,
             masspoints='adjust',
             bwcheck=None,
             bwrestrict=True,
             stdvars=False,
             subset=None):
    
    """
    rdsampsi() performs sample size calculations for RD designs.
    
    Parameters:
        data: a matrix (Y, R) containing the outcome variable and the running variable (as column vectors).
        cutoff: the RD cutoff (default is 0).
        tau: specifies the treatment effect under the alternative at which the power function is evaluated. The default is half the standard deviation of the outcome for the untreated group.
        alpha: specifies the significance level for the power function. Default is 0.05.
        beta: specifies the desired power, strictly between alpha and one. Default is 0.8. A zero effect or an effect canceled by bias gives a missing sample size for that method.
        nsamples: sets the total sample size to the left, sample size to the left inside the bandwidth, total sample size to the right, and sample size to the right of the cutoff inside the bandwidth to calculate the variance when the running variable is not specified. When not specified, the values are calculated using the running variable.
        samph: sets the bandwidths at each side of the cutoff for power calculation. The first number is the bandwidth to the left of the cutoff, and the second number is the bandwidth to the right. Default values are the bandwidths used by rdrobust.
        all: displays the power using the conventional variance estimator, in addition to the robust bias-corrected one.
        bias: Left and right bias constants, estimated by rdrobust by default. Keep both signs. Conventional inference subtracts the bandwidth-adjusted left contribution from the right contribution.
        variance: set variance to the left and right of the cutoff. Both methods use the supplied constants in the units of the target estimand. Otherwise, rdrobust estimates separate robust bias-corrected and conventional variances.
        nratio: specifies the proportion of treated units in the window. Default is the ratio of the standard deviation of the treated to the sum of the standard deviations for treated and controls.
        init_cond: sets the initial condition for the Newton-Raphson algorithm that finds the sample size. Default is the number of eligible observations.
        plot: plots the power function using the conventional and robust bias-corrected standard errors from rdrobust.
        graph_range: range of the plot.
        covs: option for rdrobust(): specifies additional covariates to be used for estimation and inference.
        covs_drop: option for rdrobust(): if True, it checks for collinear additional covariates and drops them. Default is True.
        deriv: option for rdrobust(): specifies the order of the derivative of the regression functions to be estimated.
        p: option for rdrobust(): specifies the order of the local-polynomial used to construct the point-estimator.
        q: option for rdrobust(): specifies the order of the local-polynomial used to construct the bias-correction.
        h: option for rdrobust(): specifies the values of the main bandwidth to be used on the left and on the right of the cutoff, respectively.
        b: option for rdrobust(): specifies the values of the bias bandwidth b to be used on the left and on the right of the cutoff, respectively.
        rho: option for rdrobust(): specifies the value of rho so that the bias bandwidth b equals b = h / rho.
        kernel: option for rdrobust(): kernel function used to construct the local-polynomial estimators.
        bwselect: option for rdrobust(): specifies the bandwidth selection procedure to be used.
        vce: option for rdrobust(): specifies the variance-covariance estimator. Current options are 'nn', 'hc0', 'hc1', 'hc2', 'hc3', and, with cluster specified, 'cr1', 'cr2', and 'cr3'.
        cluster: option for rdrobust(): indicates the cluster ID variable used for cluster-robust variance estimation.
        nnmatch: option for rdrobust(): minimum number of neighbors for vce='nn'. Default is 3.
        scalepar: option for rdrobust(): specifies scaling factor for RD parameter of interest.
        scaleregul: option for rdrobust(): specifies scaling factor for the regularization terms of bandwidth selectors.
        sharpbw: option for rdrobust(): uses sharp RD bandwidth selection for fuzzy RD estimation.
        fuzzy: option for rdrobust(): specifies the treatment status variable used to implement fuzzy RD estimation.
        level: option for rdrobust(): sets the confidence level for confidence intervals.
        weights: option for rdrobust(): is the variable used for optional weighting of the estimation procedure. Estimation and planning use complete cases with positive weights after subsetting.
        masspoints: option for rdrobust(): checks and controls for repeated observations in the running variable.
        bwcheck: option for rdrobust(): if a positive integer is provided, the preliminary bandwidth used in the calculations is enlarged so that at least bwcheck unique observations are used.
        bwrestrict: option for rdrobust(): if True, computed bandwidths are restricted to lie within the range of x. Default is True.
        stdvars: option for rdrobust(): if True, x and y are standardized before computing the bandwidths. Default is False.
        subset: option for rdrobust(): optional boolean mask or integer indices specifying the observations to use.
    
    Returns:
        alpha: significance level
        beta: desired power
        tau: treatment effect under alternative hypothesis
        sampsi.h.tot, sampsi.h.l, sampsi.h.r: required window counts, total and by side
        sampsi.tot: required full sample size
        N.l, N.r: eligible counts on the left and right
        Nh.l, Nh.r: counts inside the sampling window
        n_clusters: Distinct IDs in the eligible sample when clustering is used. Planning counts shared IDs once per side.
        samph.l, samph.r: sampling bandwidths
        bias.l, bias.r: side-specific bias constants
        var.l, var.r: robust bias-corrected variance constants
        init.cond: starting sample size for inversion
        no.iter: number of iterations for the robust sample size
        With all=True, the corresponding conventional sample sizes and variance
        constants have the suffix .cl. Size distortion is null rejection probability minus alpha.

    Example:
        X = np.random.normal(size=(1000, 2))
        R = X[:, 0] + X[:, 1] + np.random.normal(size=1000)
        Y = 1 + R - 0.5 * R**2 + 0.3 * R**3 + (R >= 0) + np.random.normal(size=1000)

        # Sample size to achieve power of 0.8 against tau = 1
        tmp = rdsampsi(data=np.column_stack((Y, R)), tau=1)

        # Sample size against tau = 1 including covariates
        tmp = rdsampsi(data=np.column_stack((Y, R)), tau=1, covs=X)
    """
    
    #################################################################
    # Options, default values, and error checking
    #################################################################

    counts = check_design(alpha, cutoff, p, deriv, scalepar, samph, data, nsamples, cluster)
    p, deriv = int(p), int(deriv)
    check_scalar("beta", beta)
    if not alpha < beta < 1:
        raise ValueError("Require 0 < alpha < beta < 1")
    if init_cond is not None:
        check_scalar("init_cond", init_cond)
    if tau is not None:
        check_scalar("tau", tau)
    if data is None:
        if bias is None or variance is None or samph is None or init_cond is None or tau is None:
            raise ValueError("incomplete design for calculation without data")
        nminus, n_hnew_l, nplus, n_hnew_r = counts
    else:
        Y, R, cluster, covs, fuzzy, weights = estimation_sample(
            data, cutoff, subset, cluster, covs, fuzzy, weights)
        nminus, nplus = side_counts(R, cutoff, cluster)
        if cluster is not None:
            n_clusters = len(set(cluster))

    if samph is not None:
        samph = as_1d_array(samph)
        if samph.size == 1:
            hnew_l = samph[0]
            hnew_r = samph[0]
        elif samph.size == 2:
            hnew_l = samph[0]
            hnew_r = samph[1]
        else:
            raise ValueError('samph incorrectly specified')

    if bias is not None:
        bias = as_1d_array(bias)
        if bias.size == 1:
            raise ValueError('Need to specify both Bl and Br')
        elif bias.size == 2:
            bias_l = bias[0]
            bias_r = bias[1]
        else:
            raise ValueError('bias incorrectly specified')

    if variance is not None:
        variance = as_1d_array(variance)
        if min(variance) <= 0:
            raise ValueError('Variances have to be > 0')
        if variance.size == 1:
            raise ValueError('Need to specify both Vl and Vr')
        elif variance.size == 2:
            vl = variance[0]
            vr = variance[1]
        else:
            raise ValueError('variance incorrectly specified')
        vl_cl, vr_cl = vl, vr

    if variance is not None and samph is None:
        raise ValueError('Need to set samph when variance is specified')

    if nratio is not None:
        check_scalar("nratio", nratio)
        nratio_cl = nratio
        if nratio >= 1 or nratio <= 0:
            raise ValueError('nratio has to be in (0, 1)')

    if q is None:
        q = p + 1
    vce = current_vce(vce)
    
    #################################################################
    # Bias and variance
    #################################################################

    if data is not None:
        fit = bias is None or variance is None
        if fit:
            aux = fit_rd(Y, R, c=cutoff, all=True, covs=covs, covs_drop=covs_drop, deriv=deriv, p=p, q=q, h=h, b=b,
                                    rho=rho, kernel=kernel, bwselect=bwselect, vce=vce, cluster=cluster,
                                    nnmatch=nnmatch, scalepar=scalepar, scaleregul=scaleregul, sharpbw=sharpbw,
                                    fuzzy=fuzzy, level=level, weights=weights, masspoints=masspoints,
                                    bwcheck=bwcheck, bwrestrict=bwrestrict, stdvars=stdvars)
            
            h_aux = aux.bws.values
            h_l = h_aux[0, 0]
            h_r = h_aux[0, 1]

            if bias is None:
                bias = aux.bias
                bias_l = bias[0] / (h_l ** (1 + p - deriv))
                bias_r = bias[1] / (h_r ** (1 + p - deriv))
            
            if variance is None:
                vl, vr, vl_cl, vr_cl = variance_constants(
                    aux, nminus + nplus, h_l, h_r, deriv, scalepar)

        if samph is None:
            hnew_l = h_l
            hnew_r = h_r
        n_hnew_l, n_hnew_r = side_counts(R, cutoff, cluster, hnew_l, hnew_r)
        if min(n_hnew_l, n_hnew_r) == 0:
            raise ValueError("sampling window must contain observations on both sides")
        if tau is None:
            tau = default_effect(Y, R, cutoff, hnew_l)

    bias = bias_r * hnew_r ** (1 + p - deriv) - bias_l * hnew_l ** (1 + p - deriv)

    # Variance adjustment
    V_rbc = vl / (hnew_l ** (1 + 2 * deriv)) + vr / (hnew_r ** (1 + 2 * deriv))
    stilde = np.sqrt(V_rbc)
    V_cl = vl_cl / (hnew_l ** (1 + 2 * deriv)) + vr_cl / (hnew_r ** (1 + 2 * deriv))
    stilde_cl = np.sqrt(V_cl)

    #################################################################
    # Sample size calculation
    #################################################################

    # Critical value

    z = norm.isf(alpha / 2)

    # Set default value of tau

    if init_cond is None:
        init_cond = len(Y)

    # Find m

    print('Calculating sample size...')

    maux = rdpower_powerNR(init_cond, tau, stilde, z, beta)
    m = maux['m']

    if all:
        maux1 = rdpower_powerNR(init_cond, tau + bias, stilde_cl, z, beta)
        m_cl = maux1['m']

    print('Sample size obtained.')

    if nratio is None:
        nratio = math.sqrt(vr) / (math.sqrt(vr) + math.sqrt(vl))
        nratio_cl = math.sqrt(vr_cl) / (math.sqrt(vr_cl) + math.sqrt(vl_cl))

    denom = nratio * nplus / n_hnew_r + (1 - nratio) * nminus / n_hnew_l
    denom_cl = nratio_cl * nplus / n_hnew_r + (1 - nratio_cl) * nminus / n_hnew_l

    M = m / denom
    Mr = design_ceiling(M * nratio)
    Ml = design_ceiling(M * (1 - nratio))
    M = Ml + Mr

    if all:
        M_cl = m_cl / denom_cl
        Mr_cl = design_ceiling(M_cl * nratio_cl)
        Ml_cl = design_ceiling(M_cl * (1 - nratio_cl))
        M_cl = Ml_cl + Mr_cl

    #################################################################
    # Descriptive statistics for display
    #################################################################

    if data is not None:

        # Left panel

        nminus_disp, nplus_disp = side_counts(R, cutoff, None)
        hl, hr = (h_l, h_r) if fit else (hnew_l, hnew_r)
        n_hnew_l_disp, n_hnew_r_disp = side_counts(R, cutoff, None, hl, hr)
        if cluster is not None:
            gminus, gplus = nminus, nplus
            gminus_h_l, gplus_h_r = side_counts(R, cutoff, cluster, hl, hr)

        # Right panel
        N_disp = len(Y)

        if fit:
            bwselect = aux.bwselect
            kernel_type = aux.kernel
            vce_type = aux.vce
        else:
            bwselect = None
            kernel_type = None
            vce_type = None
    else:

        # Left panel

        if cluster is not None:
            gplus = None
            gminus = None
        nplus_disp = None
        nminus_disp = None
        n_hnew_l_disp = None
        n_hnew_r_disp = None

        hl = None
        hr = None
        p = None

        # Right panel

        N_disp = None
        bwselect = None
        kernel_type = None
        vce_type = None

    # Size distortion

    if all:
        se_cl_aux = stilde_cl / np.sqrt(m_cl)
        size_dist = 0.0 if bias == 0 else np.maximum(0.0, two_sided_power(bias, se_cl_aux, z) - alpha)

    #################################################################
    # Output
    #################################################################

    print('\n')
    print(f'Number of obs = {N_disp}')
    print(f'BW type       = {bwselect}')
    print(f'Kernel type   = {kernel_type}')
    print(f'VCE method    = {vce_type}')
    print(f'Derivative    = {deriv}')
    print(f'HA:       tau = {round(tau, 3)}')
    print(f'Power         = {round(beta, 3)}')
    if all:
        print(f'Size dist.    = {round(size_dist, 3)}')
    print('\n')

    print(f'{format("Cutoff c = " + str(round(cutoff, 3)), "22")} '
        f'{format("Left of c", "16")} '
        f'{format("Right of c", "16")}')
    
    if data is not None:
        print(f'{format("Number of obs", "22")} '
            f'{format(str(nminus_disp), "16")} '
            f'{format(str(nplus_disp), "16")}')
        print(f'{format("Eff. number of obs", "22")} '
            f'{format(str(n_hnew_l_disp), "16")} '
            f'{format(str(n_hnew_r_disp), "16")}')
        print(f'{format("BW loc. poly.", "22")} '
            f'{format(str(round(hl, 3)), "16")} '
            f'{format(str(round(hr, 3)), "16")}')
        print(f'{format("Order loc. poly.", "22")} '
            f'{format(str(p), "16")} '
            f'{format(str(p), "16")}')

    text_aux = "New sample"
    if cluster is not None:
        print(f"Distinct clusters = {n_clusters} (shared IDs count once per side for planning)")
        print(f'{format("Number of clusters", "22")} '
            f'{format(str(gminus), "16")} '
            f'{format(str(gplus), "16")}')
        print(f'{format("Eff. num. of clusters", "22")} '
            f'{format(str(gminus_h_l), "16")} '
            f'{format(str(gplus_h_r), "16")}')
        text_aux = "New cluster sample"
    print(f'{format("Sampling BW", "22")} '
        f'{format(str(round(hnew_l, 3)), "16")} '
        f'{format(str(round(hnew_r, 3)), "16")}')
    
    print('\n')

    print('='*89)
    if cluster is not None:
        print(f'{format("", "28")} '
            f'{format("Cluster counts by side in window", "35")} '
            f'{format("Proportion", "15")}')
    else:
        print(f'{format("", "33")} '
            f'{format("Number of obs in window", "35")} '
            f'{format("Proportion", "15")}')
    print(f'{format("", "25")} '
        f'{format("[c-h,c)", "15")} '
        f'{format("[c,c+h]", "15")} '
        f'{format("Total", "15")} '
        f'{format("[c,c+h]", "13")}')
    print('-'*89)
    print(f'{format("Robust bias-corrected", "25")} '
        f'{format(str(round(Ml,0)), "15")} '
        f'{format(str(Mr), "15")} '
        f'{format(str(M), "15")} '
        f'{format(str(round(nratio, 3)), "13")}')
    if all:
        print(f'{format("Conventional", "25")} '
            f'{format(str(round(Ml_cl,0)), "15")} '
            f'{format(str(Mr_cl), "15")} '
            f'{format(str(M_cl), "15")} '
            f'{format(str(round(nratio_cl, 3)), "13")}')
        print('='*89)
    else:
        print('='*89)

    #################################################################
    # Power function plot
    #################################################################

    if plot:
        left, right = graph_limits(graph_range, 0, nminus + nplus)
        if left < 0:
            raise ValueError("sample sizes must be nonnegative")
        x_grid = np.linspace(left, right, 501)

        def power_func(x):
            return two_sided_power(np.sqrt(x * denom) * tau, stilde, z)

        plt.plot(x_grid, power_func(x_grid))
        plt.xlabel('total sample size in window')
        plt.ylabel('power')
        plt.xlim(left, right)
        plt.title('Power function')
        if np.isfinite(M):
            plt.axvline(x=M, linestyle='dashed', color='gray')
        plt.axhline(y=beta, linestyle='dashed', color='gray')
        if all:
            power_conv_grid = two_sided_power(np.sqrt(x_grid * denom_cl) * (tau + bias), stilde_cl, z)
            plt.plot(x_grid, power_conv_grid, label='conventional')
            plt.legend(loc='lower left')
        plt.show()

    #################################################################
    # Return values
    #################################################################

    output = {
        'sampsi.h.tot': M,
        'sampsi.h.r': Mr,
        'sampsi.h.l': Ml,
        'sampsi.tot': m,
        'N.r': nplus,
        'N.l': nminus,
        'Nh.r': n_hnew_r,
        'Nh.l': n_hnew_l,
        'bias.r': bias_r,
        'bias.l': bias_l,
        'var.r': vr,
        'var.l': vl,
        'samph.r': hnew_r,
        'samph.l': hnew_l,
        'tau': tau,
        'beta': beta,
        'alpha': alpha,
        'init.cond': init_cond,
        'no.iter': maux['iter']
    }
    if all:
        output.update({
            'sampsi.h.tot.cl': M_cl,
            'sampsi.h.r.cl': Mr_cl,
            'sampsi.h.l.cl': Ml_cl,
            'sampsi.tot.cl': m_cl,
            'var.r.cl': vr_cl,
            'var.l.cl': vl_cl
        })

    if cluster is not None:
        output["n_clusters"] = n_clusters
    return output
