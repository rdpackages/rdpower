#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
from scipy.stats import norm
from rdpower._utils import (
    as_1d_array, check_design, check_scalar, current_vce, estimation_sample,
    fit_rd, side_counts, variance_constants,
)
from rdpower.rdpower_fun import rdpower_powerNR_mde

def rdmde(data=None,
          cutoff=0,
          alpha=0.05,
          beta=0.8,
          nsamples=None,
          sampsi=None,
          samph=None,
          all=False,
          bias=None,
          variance=None,
          init_cond=None,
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
    MDE Calculations for RD Designs
    
    Perform MDE calculations for RD designs.
    
    Parameters:
        data: numpy array or pandas DataFrame
            A matrix (Y, R) containing the outcome variable and the running variable (as column vectors).
        cutoff: float, optional (default=0)
            The RD cutoff.
        alpha: float, optional (default=0.05)
            The significance level for the power function.
        beta: float, optional (default=0.8)
            The desired power, strictly between alpha and one.
        nsamples: tuple, optional
            Sets the total sample size to the left, sample size to the left inside the bandwidth, total sample size to the right, 
            and sample size to the right of the cutoff inside the bandwidth to calculate the variance when the running variable is not specified.
            When not specified, the values are calculated using the running variable.
        sampsi: tuple, optional
            Sets the sample size at each side of the cutoff for power calculation. The first number is the sample size to the left of the cutoff,
            and the second number is the sample size to the right. Default values are the sample sizes inside the chosen bandwidth.
        samph: tuple, optional
            Sets the bandwidths at each side of the cutoff for power calculation. The first number is the bandwidth to the left of the cutoff,
            and the second number is the bandwidth to the right. Default values are the bandwidths used by rdrobust.
        all: bool, optional (default=False)
            Also displays the conventional MDE.
        bias: tuple, optional
            Left and right bias constants, estimated by rdrobust by default. Keep both signs. Conventional inference subtracts the bandwidth-adjusted left contribution from the right contribution.
        variance: tuple, optional
            Sets variance to the left and right of the cutoff. Both methods use the supplied constants in the units of the target estimand. Otherwise, rdrobust estimates separate robust bias-corrected and conventional variances.
        init_cond: float, optional
            Sets the initial condition for the Newton-Raphson algorithm that finds the MDE. Default is 0.2 times the standard deviation of the outcome below the cutoff.
        covs: numpy array or pandas DataFrame, optional
            Specifies additional covariates to be used for estimation and inference.
        covs_drop: bool, optional (default=True)
            If True, checks for collinear additional covariates and drops them.
        deriv: int, optional
            Specifies the order of the derivative of the regression functions to be estimated.
        p: int, optional
            Specifies the order of the local-polynomial used to construct the point estimator.
        q: int, optional
            Specifies the order of the local-polynomial used to construct the bias-correction.
        h: tuple, optional
            Specifies the values of the main bandwidth to be used on the left and on the right of the cutoff, respectively.
        b: tuple, optional
            Specifies the values of the bias bandwidth b to be used on the left and on the right of the cutoff, respectively.
        rho: float, optional
            Specifies the value of rho so that the bias bandwidth b equals b=h/rho.
        kernel: str, optional
            Kernel function used to construct the local-polynomial estimators.
        bwselect: str, optional
            Bandwidth selection procedure to be used.
        vce: str, optional
            Variance-covariance estimator. Current options are 'nn', 'hc0', 'hc1', 'hc2', 'hc3', and, with cluster specified, 'cr1', 'cr2', and 'cr3'.
        cluster: array-like, optional
            Cluster ID variable used for cluster-robust variance estimation.
        nnmatch: int, optional (default=3)
            Minimum number of neighbors for vce='nn'.
        scalepar: float, optional
            Scaling factor for RD parameter of interest.
        scaleregul: float, optional
            Scaling factor for the regularization terms of bandwidth selectors.
        sharpbw: bool, optional (default=False)
            Uses sharp RD bandwidth selection for fuzzy RD estimation.
        fuzzy: str, optional
            Treatment status variable used to implement fuzzy RD estimation.
        level: float, optional
            Sets the confidence level for confidence intervals.
        weights: numpy array or pandas Series, optional
            The variable used for optional weighting of the estimation procedure. Estimation and planning use complete cases with positive weights after subsetting.
        masspoints: bool, optional
            Checks and controls for repeated observations in the running variable.
        bwcheck: int, optional
            If a positive integer is provided, the preliminary bandwidth used in the calculations is enlarged so that at least bwcheck unique observations are used.
        bwrestrict: bool, optional (default=True)
            If True, computed bandwidths are restricted to lie within the range of the running variable.
        stdvars: bool, optional (default=False)
            If True, x and y are standardized before computing the bandwidths.
        subset: array-like, optional
            Boolean mask or integer indices specifying the observations to use.
    
    Returns:
        mde: float
            MDE using robust bias-corrected standard error.
        se_rbc: float
            Robust bias-corrected standard error.
        sampsi_r: int
            Number of observations inside the window to the right of the cutoff.
        sampsi_l: int
            Number of observations inside the window to the left of the cutoff.
        samph_r: float
            Bandwidth to the right of the cutoff.
        samph_l: float
            Bandwidth to the left of the cutoff.
        alpha: float
            Significance level used in the power function.
        bias_r: float
            Bias to the right of the cutoff.
        bias_l: float
            Bias to the left of the cutoff.
        Vr_rb: float
            Robust bias-corrected variance to the right of the cutoff.
        Vl_rb: float
            Robust bias-corrected variance to the left of the cutoff.
        N_r: int
            Total sample size to the right of the cutoff.
        N_l: int
            Total sample size to the left of the cutoff.
        mde_conv: float
            Nonnegative effect threshold on the increasing branch of the conventional power curve, accounting for bias. Table entries outside the valid power range are NaN.
        se_conv: float
            Conventional standard error for the planned design.
        scale_rbc, scale_conv: float
            Corresponding standard errors multiplied by the square root of the implied total sample size.
            Earlier versions returned these scales in the standard error fields.
        n_clusters: int
            Distinct IDs in the eligible sample when clustering is used. Planning counts shared IDs once per side.

    Example:
        # Toy dataset
        X = np.random.randn(2000).reshape((1000, 2))
        R = X[:, 0] + X[:, 1] + np.random.randn(1000)
        Y = 1 + R - 0.5 * R ** 2 + 0.3 * R ** 3 + (R >= 0) + np.random.randn(1000)

        # MDE calculation
        tmp = rdmde(np.column_stack((Y, R)), init_cond=0.5)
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
    if data is None:
        if bias is None or variance is None or samph is None or init_cond is None:
            raise ValueError("incomplete design for calculation without data")
        nminus, n_hnew_l, nplus, n_hnew_r = counts
    else:
        Y, R, cluster, covs, fuzzy, weights = estimation_sample(
            data, cutoff, subset, cluster, covs, fuzzy, weights)
        nminus, nplus = side_counts(R, cutoff, cluster)
        if cluster is not None:
            n_clusters = len(set(cluster))

    if sampsi is not None:
        sampsi = as_1d_array(sampsi)
        if np.any(sampsi % 1 != 0):
            raise ValueError('Sample sizes in sampsi have to be integers')
        if np.min(sampsi) <= 0:
            raise ValueError('Sample sizes in sampsi have to be >0')
        if sampsi.size == 1:
            ntilde_l = sampsi[0]
            ntilde_r = sampsi[0]
        elif sampsi.size == 2:
            ntilde_l = sampsi[0]
            ntilde_r = sampsi[1]
        else:
            raise ValueError('sampsi incorrectly specified')
    
    if samph is not None:
        samph = as_1d_array(samph)
        if samph.size == 1:
            hnew_l = samph[0]
            hnew_r = samph[0]
        elif samph.size == 2:
            hnew_l, hnew_r = samph
        else:
            raise ValueError('samph incorrectly specified')
    
    if bias is not None:
        bias = as_1d_array(bias)
        if bias.size == 1:
            raise ValueError('Need to specify both Bl and Br')
        elif bias.size == 2:
            bias_l, bias_r  = bias
        else:
            raise ValueError('bias incorrectly specified')
    
    if variance is not None:
        variance = as_1d_array(variance)
        if np.min(variance) <= 0:
            raise ValueError('Variances have to be >0')
        if variance.size == 1:
            raise ValueError('Need to specify both Vl and Vr')
        elif variance.size == 2:
            Vl_rb, Vr_rb = variance
            Vl_cl, Vr_cl = variance
        else:
            raise ValueError('variance incorrectly specified')
    
    if q is None:
        q = p + 1
    vce = current_vce(vce)
    
    #################################################################
    # Definition of bias, variance, sample sizes, and bandwidths
    #################################################################
    
    if data is not None:
        fit = bias is None or variance is None or samph is None
        if fit:
            aux = fit_rd(Y, R, c=cutoff, all=True, covs=covs, covs_drop=covs_drop, deriv=deriv, p=p, q=q, h=h, b=b,
                           rho=rho, cluster=cluster, kernel=kernel, bwselect=bwselect, vce=vce, nnmatch=nnmatch,
                           scalepar=scalepar, scaleregul=scaleregul, sharpbw=sharpbw, fuzzy=fuzzy, level=level,
                           weights=weights, masspoints=masspoints, bwcheck=bwcheck,
                           bwrestrict=bwrestrict, stdvars=stdvars)
            h_aux = aux.bws.values
            h_l = h_aux[0, 0]
            h_r = h_aux[0, 1]
    
            if bias is None:
                bias = aux.bias
                bias_l = bias[0] / (h_l ** (1 + p - deriv))
                bias_r = bias[1] / (h_r ** (1 + p - deriv))
    
            if variance is None:
                Vl_rb, Vr_rb, Vl_cl, Vr_cl = variance_constants(
                    aux, nminus + nplus, h_l, h_r, deriv, scalepar)

        if samph is None:
            hnew_l = h_l
            hnew_r = h_r
        n_hnew_l, n_hnew_r = side_counts(R, cutoff, cluster, hnew_l, hnew_r)
        if min(n_hnew_l, n_hnew_r) == 0:
            raise ValueError("sampling window must contain observations on both sides")
    if sampsi is None:
        ntilde_l, ntilde_r = n_hnew_l, n_hnew_r

    ntilde = nplus * (ntilde_r / n_hnew_r) + nminus * (ntilde_l / n_hnew_l)

    #################################################################
    # Variance and bias adjustment
    #################################################################

    ## Variance adjustment

    V_rbc = Vl_rb / (hnew_l ** (1 + 2 * deriv)) + Vr_rb / (hnew_r ** (1 + 2 * deriv))
    se_rbc = np.sqrt(V_rbc)

    if all:
        V_conv = Vl_cl / (hnew_l ** (1 + 2 * deriv)) + Vr_cl / (hnew_r ** (1 + 2 * deriv))
        se_conv = np.sqrt(V_conv)
    else:
        V_conv = V_rbc
        se_conv = se_rbc

    ## Bias adjustment

    bias = bias_r * hnew_r ** (1 + p - deriv) - bias_l * hnew_l ** (1 + p - deriv)

    #################################################################
    # MDE calculation
    #################################################################

    ## Set initial condition for Newton-Raphson

    if init_cond is None:
        sd0 = np.std(Y[R < cutoff], ddof=1) if np.sum(R < cutoff) > 1 else 0
        tau0 = 0.2 * sd0
    else:
        tau0 = init_cond

    print('Calculating MDE...', end="")

    z = norm.isf(alpha / 2)
    # The conventional power function depends on tau + bias. Transform
    # the positive root back to the treatment-effect scale.
    def effect(target, scale, adjustment=0):
        if not alpha < target < 1:
            return np.nan
        shift = rdpower_powerNR_mde(ntilde, tau0, scale, z, target)['mde']
        return max(0.0, shift - adjustment)

    mde = effect(beta, se_rbc)
    beta_list = beta * np.array([0.875, 0.9375, 1.0625, 1.125])
    mde_rbc_list = [effect(target, se_rbc) for target in beta_list]
    if all:
        mde_conv = effect(beta, se_conv, bias)
        mde_conv_list = [effect(target, se_conv, bias) for target in beta_list]

    print('MDE obtained')

    #################################################################
    # Descriptive statistics for display
    #################################################################

    if data is not None:

        # Left panel

        nminus_disp, nplus_disp = side_counts(R, cutoff, None)
        hl, hr = (h_l, h_r) if fit else (hnew_l, hnew_r)
        nhl_disp, nhr_disp = side_counts(R, cutoff, None, hl, hr)
        if cluster is not None:
            gminus, gplus = nminus, nplus
            gminus_h_l, gplus_h_r = side_counts(R, cutoff, cluster, hl, hr)

        # Right panel
        N_disp = len(Y)

        if not fit:
            bwselect = np.nan
            kernel_type = np.nan
            vce_type = np.nan
        else:
            bwselect = aux.bwselect
            kernel_type = aux.kernel
            vce_type = aux.vce

    else:

        # Left panel

        nplus_disp = np.nan
        nminus_disp = np.nan
        nhr_disp = np.nan
        nhl_disp = np.nan

        hl = np.nan
        hr = np.nan
        p = np.nan

        # Right panel

        N_disp = np.nan
        bwselect = np.nan
        kernel_type = np.nan
        vce_type = np.nan

    #################################################################
    # Output
    #################################################################

    print('')
    print(f'Number of obs = {N_disp}')
    print(f'BW type       = {bwselect}')
    print(f'Kernel type   = {kernel_type}')
    print(f'VCE method    = {vce_type}')
    print(f'Derivative    = {deriv}')
    
    print('\n')

    print(f"{'Cutoff c = ':10}{round(cutoff, 3):<10}{'Left of c':>16}{'Right of c':>16}")
    if data is not None:
        print(f"{'Number of obs':20}{nminus_disp:16}{nplus_disp:16}")
        print(f"{'Eff. number of obs':20}{nhl_disp:16}{nhr_disp:16}")
        print(f"{'BW loc. poly.':20}{round(hl, 3):16}{round(hr, 3):16}")
        print(f"{'Order loc. poly.':20}{p:16}{p:16}")

    text_aux = "New sample"
    if cluster is not None:
        print(f"Distinct clusters = {n_clusters} (shared IDs count once per side for planning)")
        print(f"{'Number of clusters':20}{gminus:16}{gplus:16}")
        print(f"{'Eff. # of clusters':20}{gminus_h_l:16}{gplus_h_r:16}")
        text_aux = "New cluster sample"

    print(f"{'Sampling BW':20}{round(hnew_l, 3):16}{round(hnew_r, 3):16}")
    print(f"{text_aux:20}{ntilde_l:16}{ntilde_r:16}")

    print('\n')

    print('=' * 100)
    print(f"{'MDE for power = ':20}{'beta =':>15}{'beta =':>15}{'beta =':>15}{'beta =':>15}{'beta =':>15}")
    print(f"{'              ':20}{round(beta_list[0],3):15}{round(beta_list[1],3):15}{round(beta,3):15}{round(beta_list[2],3):15}{round(beta_list[3],3):15}")
    print('-' * 100)
    print(f"{'Robust bias-corrected':20}{round(mde_rbc_list[0], 3):15}{round(mde_rbc_list[1], 3):15}{round(mde, 3):15}{round(mde_rbc_list[2], 3):15}{round(mde_rbc_list[3], 3):15}")


    if all:
        print('')
        print(f'Conventional', f'{round(mde_conv_list[0], 3)}', f'{round(mde_conv_list[1], 3)}', f'{round(mde_conv, 3)}', f'{round(mde_conv_list[2], 3)}', f'{round(mde_conv_list[3], 3)}')
    print('=' * 100)

    #################################################################
    # Return values
    #################################################################

    output = {
        'mde': mde,
        'se_rbc': se_rbc / np.sqrt(ntilde),
        'scale_rbc': se_rbc,
        'sampsi_r': ntilde_r,
        'sampsi_l': ntilde_l,
        'samph_r': hnew_r,
        'samph_l': hnew_l,
        'N_r': nplus,
        'N_l': nminus,
        'Nh_l': n_hnew_l,
        'Nh_r': n_hnew_r,
        'bias_r': bias_r,
        'bias_l': bias_l,
        'Vr_rb': Vr_rb,
        'Vl_rb': Vl_rb,
        'alpha': alpha,
        'beta': beta
    }

    if all:
        output.update({
            'mde_conv': mde_conv,
            'se_conv': se_conv / np.sqrt(ntilde),
            'scale_conv': se_conv
        })

    if cluster is not None:
        output["n_clusters"] = n_clusters
    return output
