#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
import pandas  as pd
from scipy.stats import norm
import matplotlib.pyplot as plt
import warnings
from rdrobust import rdrobust

from ._options import _column, _left_right, _matrix, _per_cutoff, _vector, _weights, _pooled_options


def rdmc(Y,X,C,fuzzy=None,derivvec=None,pooled_opt=None,verbose=False,
            pvec=None,qvec=None,hmat=None,bmat=None,rhovec=None,
            covs_mat=None,covs_list=None,covs_dropvec=None,kernelvec=None,weightsvec=None,
            bwselectvec=None,scaleparvec=None,scaleregulvec=None,
            masspointsvec=None,bwcheckvec=None,bwrestrictvec=None,
            stdvarsvec=None,vcevec=None,nnmatchvec=None,cluster=None,
            sharpbwvec=None,allvec=None,level=95,plot=False,
            conventional=False,subset=None,data=None):
    
    """
    Point estimation and robust bias-corrected inference for multi-cutoff designs.

    rdmc() implements point estimation and robust bias-corrected inference for
    Regression Discontinuity (RD) designs with multiple cutoffs.

    Arguments:
    - Y: outcome variable.
    - X: running variable.
    - C: cutoff variable.
    - fuzzy: specifies a fuzzy design.
    - derivvec: vector of cutoff-specific order of derivatives.
    - pooled_opt: named literal options (e.g. 'h=20, level=99') or a dict for
      rdrobust(). Pooled fits inherit level and cluster unless overridden.
      Supply array options on the original sample, before subset.
    - verbose: displays the output from rdrobust for estimating the pooled estimand.
    - pvec: vector of cutoff-specific polynomial orders.
    - qvec: vector of cutoff-specific polynomial orders for bias estimation.
    - hmat: matrix of cutoff-specific bandwidths.
    - bmat: matrix of cutoff-specific bandwidths for bias estimation.
    - rhovec: vector of cutoff-specific values of rho.
    - covs_mat: matrix of covariates.
    - covs_list: list of covariates to be used in each cutoff.
    - covs_dropvec: vector indicating whether collinear covariates should be dropped at each cutoff.
    - kernelvec: vector of cutoff-specific kernels.
    - weightsvec: one weight column or one column per cutoff.
    - bwselectvec: vector of cutoff-specific bandwidth selection methods.
    - scaleparvec: vector of cutoff-specific scale parameters.
    - scaleregulvec: vector of cutoff-specific scale regularization parameters.
    - masspointsvec: vector indicating how to handle repeated values at each cutoff.
    - bwcheckvec: vector indicating the value of bwcheck at each cutoff.
    - bwrestrictvec: vector indicating whether computed bandwidths are restricted to the range or runvar at each cutoff.
    - stdvarsvec: vector indicating whether variables are standardized at each cutoff.
    - vcevec: vector of cutoff-specific variance-covariance estimation methods.
    - nnmatchvec: vector of cutoff-specific nearest neighbors for variance estimation.
    - cluster: cluster ID variable.
    - sharpbwvec: vector indicating whether fuzzy RD bandwidth selection uses the sharp RD model at each cutoff.
    - allvec: vector indicating whether rdrobust() reports all inference procedures at each cutoff.
    - level: confidence level for confidence intervals.
    - plot: plots cutoff-specific estimates and weights.
    - conventional: reports conventional, instead of robust-bias corrected, p-values and confidence intervals.
    - subset: optional subset of observations to use.
    - data: optional pandas DataFrame for resolving string variable names.

    Returns:
    Attributes are returned directly. Use result.CI for the table and
    result.tau for the scalar, without the former [0] tuple index.
    - tau: pooled estimate.
    - se_rb: robust bias-corrected standard error for pooled estimate.
    - pv_rb: robust bias-corrected p-value for pooled estimate.
    - ci_rb_l: left limit of robust bias-corrected CI for pooled estimate.
    - ci_rb_r: right limit of robust bias-corrected CI for pooled estimate.
    - hl: bandwidth to the left of the cutoff for pooled estimate.
    - hr: bandwidth to the right of the cutoff for pooled estimate.
    - Nhl: sample size within bandwidth to the left of the cutoff for pooled estimate.
    - Nhr: sample size within bandwidth to the right of the cutoff for pooled estimate.
    - B: vector of bias-corrected estimates.
    - V: vector of robust variances of the estimates.
    - Coefs: vector of conventional estimates.
    - W: weights based on effective sample sizes. Weighted inference assumes
      independent cutoff estimates. Clusters spanning cutoffs trigger a warning.
    - Nh: vector of sample sizes within bandwidth.
    - CI: robust bias-corrected confidence intervals.
    - H: matrix of bandwidths.
    - Pv: vector of robust p-values.
    - V_cl: Conventional variances.
    - CI_cl: Conventional confidence intervals.
    - Pv_cl: Conventional p-values.
    - Bbw: Bias bandwidths on each side.
    - rdrobust_results: results from rdrobust for pooled estimate.
    - cfail: Cutoffs where rdrobust() encountered problems.

    See Also
    --------
    rdms, rdmcplot
    
    Example
    ------- 
    X = numpy.random.uniform(0, 100, size=1000)
    C = numpy.repeat([33, 66], repeats=[500, 500])
    Y = (1 + X + (X >= C)) * (C == 33) + (.5 + .5 * X + .8 * (X >= C)) * (C == 66) + numpy.random.standard_normal(1000)
    rdmc(Y, X, C)
    """

    #################################################################
    # Setup and error checking
    #################################################################

    if not np.isscalar(level) or not 0 < level < 100:
        raise ValueError("level must be between 0 and 100")
    Y = _vector(Y, data)
    n_orig = len(Y)
    X = _vector(X, data, n_orig)
    C = _vector(C, data, n_orig)
    fuzzy = _vector(fuzzy, data, n_orig)
    cluster = _vector(cluster, data, n_orig)
    covs_mat = _matrix(covs_mat, data, n_orig)
    weightsvec = _matrix(weightsvec, data, n_orig)

    if subset is not None:
        subset = np.asarray(_column(subset, data))
        Y = Y[subset]
        X = X[subset]
        if C is not None:
            C = C[subset]
        if fuzzy is not None:
            fuzzy = fuzzy[subset]
        if cluster is not None:
            cluster = cluster[subset]
        if covs_mat is not None:
            covs_mat = covs_mat[subset]
        if weightsvec is not None:
            weightsvec = weightsvec[subset]

    C = C.astype(float)
    if not np.isfinite(C).any():
        raise ValueError("No nonmissing cutoffs")
    if (np.nanmax(C)>=np.nanmax(X)) or (np.nanmin(C)<=np.nanmin(X)):
        raise ValueError('Cutoff variable outside range of running variable')

    clist = np.unique(C[~np.isnan(C)])
    cnum = len(clist)

    Xc = X - C

    derivvec = _per_cutoff(derivvec, cnum, None)
    pvec = _per_cutoff(pvec, cnum, None)
    qvec = _per_cutoff(qvec, cnum, None)
    rhovec = _per_cutoff(rhovec, cnum, None)
    bwcheckvec = _per_cutoff(bwcheckvec, cnum, None)


    hmat = _left_right(hmat, cnum)
    
    bmat = _left_right(bmat, cnum)

    weightsvec = _weights(weightsvec, cnum)

    covs_dropvec = _per_cutoff(covs_dropvec, cnum, True)
    kernelvec = _per_cutoff(kernelvec, cnum, 'tri')
    bwselectvec = _per_cutoff(bwselectvec, cnum, 'mserd')
    vcevec = _per_cutoff(vcevec, cnum, 'nn')
    nnmatchvec = _per_cutoff(nnmatchvec, cnum, 3)
    scaleparvec = _per_cutoff(scaleparvec, cnum, 1)
    scaleregulvec = _per_cutoff(scaleregulvec, cnum, 1)
    masspointsvec = _per_cutoff(masspointsvec, cnum, 'adjust')
    bwrestrictvec = _per_cutoff(bwrestrictvec, cnum, True)
    stdvarsvec = _per_cutoff(stdvarsvec, cnum, False)
    sharpbwvec = _per_cutoff(sharpbwvec, cnum, False)
    allvec = _per_cutoff(allvec, cnum, None)
    if covs_mat is not None:
        if (covs_list is not None) and (len(covs_list)!=cnum):
            raise ValueError('Elements in covs_list should equal number of cutoffs')
  
    B = np.full((1,cnum+2),np.nan) 
    V = np.full((1,cnum+2),np.nan) 
    V_cl = np.full((1,cnum+2),np.nan) 
    Coefs = np.full((1,cnum+2),np.nan)
    Nh = np.full((2,cnum+2),np.nan)
    CI = np.full((2,cnum+2),np.nan)
    CI_cl = np.full((2,cnum+2),np.nan)
    Pv = np.full((1,cnum+2),np.nan)
    Pv_cl = np.full((1,cnum+2),np.nan)
    H = np.full((2,cnum+2),np.nan)
    Bbw = np.full((2,cnum+2),np.nan)
    W = np.full((1,cnum),np.nan)
    Cfail = []

    #################################################################
    # Calculate pooled estimate
    #################################################################

    pooled_opt = _pooled_options(pooled_opt, level, cluster, data, subset, n_orig)
    rdr = rdrobust(Y,Xc,fuzzy=fuzzy, **pooled_opt)

    hl, hr = rdr.bws.iloc[0].values
    Nhl, Nhr = rdr.N_h
    B[0,cnum+1] = rdr.Estimate.iloc[0,1]
    V[0,cnum+1] = rdr.se.iloc[2,0]**2
    Coefs[0,cnum+1] = rdr.Estimate.iloc[0,0]
    V_cl[0,cnum+1] = rdr.se.iloc[0,0]**2
    CI[:,cnum+1] = rdr.ci.iloc[2]
    CI_cl[:,cnum+1] = rdr.ci.iloc[0]
    H[:,cnum+1] = rdr.bws.iloc[0,:]
    Bbw[:,cnum+1] = rdr.bws.iloc[1,:]
    Nh[:,cnum+1] = rdr.N_h
    Pv[0,cnum+1] = rdr.pv.iloc[2,0]
    Pv_cl[0,cnum+1] = rdr.pv.iloc[0,0]

    #################################################################
    # Calculate cutoff-specific estimates and weights
    #################################################################

    last_error = None
    count  = count_fail = 0
    for c in clist:

        cutoff_mask = C == c
        yc = Y[cutoff_mask]
        xc = Xc[cutoff_mask]

        if weightsvec is not None:
            weightsc = weightsvec[cutoff_mask, count]
        else:
            weightsc = None

        if covs_mat is not None:
            covs_mat_c = covs_mat[cutoff_mask,:]
            if covs_list is not None:
                covs_aux = covs_mat_c[:,covs_list[count]]
            else:
                covs_aux = covs_mat_c
        else:
            covs_aux = None

        if fuzzy is not None:
            fuzzyc = fuzzy[cutoff_mask]
        else:
            fuzzyc = None

        if cluster is not None:
            cc  = cluster[cutoff_mask]
        else:
            cc = None
        try:
            rdr_tmp = rdrobust(yc,xc,
                                fuzzy=fuzzyc,
                                deriv=derivvec[count],
                                p=pvec[count],
                                q=qvec[count],
                                h=hmat[count],
                                b=bmat[count],
                                rho=rhovec[count],
                                covs=covs_aux,
                                covs_drop=covs_dropvec[count],
                                kernel=kernelvec[count],
                                weights=weightsc,
                                bwselect=bwselectvec[count],
                                scalepar=scaleparvec[count],
                                scaleregul=scaleregulvec[count],
                                masspoints=masspointsvec[count],
                                bwcheck=bwcheckvec[count],
                                bwrestrict=bwrestrictvec[count],
                                stdvars=stdvarsvec[count],
                                vce=vcevec[count],
                                nnmatch=nnmatchvec[count],
                                cluster=cc,
                                sharpbw=sharpbwvec[count],
                                all=allvec[count],
                                level=level)
        except Exception as exc:
            last_error = exc
            Cfail = np.append(Cfail,c) 
            count_fail +=1
        else:
            B[0,count] = rdr_tmp.Estimate.iloc[0,1]
            V[0,count] = rdr_tmp.se.iloc[2,0]**2
            Coefs[0,count] = rdr_tmp.Estimate.iloc[0,0]
            V_cl[0,count] = rdr_tmp.se.iloc[0,0]**2
            CI[:,count] = rdr_tmp.ci.iloc[2]
            CI_cl[:,count] = rdr_tmp.ci.iloc[0]
            H[:,count] = rdr_tmp.bws.iloc[0,:]
            Bbw[:,count] = rdr_tmp.bws.iloc[1,:]
            Nh[:,count] = rdr_tmp.N_h
            Pv[0,count] = rdr_tmp.pv.iloc[2,0]
            Pv_cl[0,count] = rdr_tmp.pv.iloc[0,0]
        finally:
            count += 1


    # Weights

    totals = np.nansum(Nh[:, :cnum], axis=0)
    valid = totals > 0
    if not valid.any():
        raise ValueError("rdrobust failed at every cutoff") from last_error
    W[0] = totals / totals.sum()
    if cluster is not None:
        membership = pd.DataFrame({"cluster": cluster, "cutoff": C}).dropna()
        membership = membership[membership.cutoff.isin(clist[valid])]
        if membership.groupby("cluster").cutoff.nunique().gt(1).any():
            warnings.warn("Clusters span cutoffs. Weighted standard errors assume "
                          "independent cutoff estimates.", stacklevel=2)

    # Omit failed fits only. Missing standard errors must not become zero.
    for estimates in (B, Coefs):
        estimates[0, cnum] = estimates[0, :cnum][valid] @ W[0, valid]
    for variances in (V, V_cl):
        variances[0, cnum] = variances[0, :cnum][valid] @ (W[0, valid]**2)
    Nh[:, cnum] = Nh[:, :cnum][:, valid].sum(axis=1)
    CI[:,cnum] = B[0,cnum] + np.sqrt(V[0,cnum])*norm.ppf(1-(1-level/100)/2)*np.array([-1,1])
    Pv[0,cnum] = 2*norm.sf(np.abs(B[0,cnum]/np.sqrt(V[0,cnum])))
    CI_cl[:,cnum] = Coefs[0,cnum] + np.sqrt(V_cl[0,cnum])*norm.ppf(1-(1-level/100)/2)*np.array([-1,1]) 
    Pv_cl[0,cnum] = 2*norm.sf(np.abs(Coefs[0,cnum]/np.sqrt(V_cl[0,cnum])))


    #################################################################
    # Display results
    #################################################################

    if verbose==True: print(rdr)
    
    if conventional==False:
        print('')
        print('Cutoff-specific RD estimation with robust bias-corrected inference')
        print('='*90)
        print('Cutoff'.ljust(11),
              'Coef.'.ljust(8),
              'P-value'.ljust(16),
              f'{level}% CI'.ljust(16),
              'hl'.ljust(9),
              'hr'.ljust(9),
              'Nh'.ljust(5), 
              'Weight'.ljust(5))
        print('='*90)

        for k in range(cnum):
            print("{:4.3f}".format(clist[k]).ljust(11),
                    "{:7.3f}".format(Coefs[0,k]).ljust(9),
                    "{:1.3f}".format(Pv[0,k]).ljust(9),
                    "{:4.3f}".format(CI[0,k]).ljust(10),
                    "{:4.3f}".format(CI[1,k]).ljust(10),
                    "{:4.3f}".format(H[0,k]).ljust(9),
                    "{:4.3f}".format(H[1,k]).ljust(9),
                    "{:4.0f}".format(Nh[0,k]+Nh[1,k]).ljust(8),
                    "{:1.3f}".format(W[0,k]).ljust(5))
            
        print('='*90)
        print('Weighted'.ljust(11),
                "{:7.3f}".format(Coefs[0,cnum]).ljust(9),
                "{:1.3f}".format(Pv[0,cnum]).ljust(9),
                "{:4.3f}".format(CI[0,cnum]).ljust(10),
                "{:4.3f}".format(CI[1,cnum]).ljust(10),
                '  .'.ljust(9),
                '  .'.ljust(9),
                "{:4.0f}".format(Nh[0,cnum]+Nh[1,cnum]).ljust(8),
                '  .'.ljust(5))
        
        print('Pooled'.ljust(11),
                "{:7.3f}".format(Coefs[0,cnum+1]).ljust(9),
                "{:1.3f}".format(Pv[0,cnum+1]).ljust(9),
                "{:4.3f}".format(CI[0,cnum+1]).ljust(10),
                "{:4.3f}".format(CI[1,cnum+1]).ljust(10),
                "{:4.3f}".format(H[0,cnum+1]).ljust(9),
                "{:4.3f}".format(H[1,cnum+1]).ljust(9),
                "{:4.0f}".format(Nh[0,cnum+1]+Nh[1,cnum+1]).ljust(8),
                '  .'.ljust(5))
        print('='*90)

    else:
        print('')
        print('Cutoff-specific RD estimation with conventional inference')
        print('='*90)
        print('Cutoff'.ljust(11),
              'Coef.'.ljust(8),
              'P-value'.ljust(16),
              f'{level}% CI'.ljust(16),
              'hl'.ljust(9),
              'hr'.ljust(9),
              'Nh'.ljust(5), 
              'Weight'.ljust(5))
        print('='*90)

        for k in range(cnum):
            print("{:4.3f}".format(clist[k]).ljust(11),
                    "{:7.3f}".format(Coefs[0,k]).ljust(9),
                    "{:1.3f}".format(Pv_cl[0,k]).ljust(9),
                    "{:4.3f}".format(CI_cl[0,k]).ljust(10),
                    "{:4.3f}".format(CI_cl[1,k]).ljust(10),
                    "{:4.3f}".format(H[0,k]).ljust(9),
                    "{:4.3f}".format(H[1,k]).ljust(9),
                    "{:4.0f}".format(Nh[0,k]+Nh[1,k]).ljust(8),
                    "{:1.3f}".format(W[0,k]).ljust(5))
            
        print('='*90)
        print('Weighted'.ljust(11),
                "{:7.3f}".format(Coefs[0,cnum]).ljust(9),
                "{:1.3f}".format(Pv_cl[0,cnum]).ljust(9),
                "{:4.3f}".format(CI_cl[0,cnum]).ljust(10),
                "{:4.3f}".format(CI_cl[1,cnum]).ljust(10),
                '  .'.ljust(9),
                '  .'.ljust(9),
                "{:4.0f}".format(Nh[0,cnum]+Nh[1,cnum]).ljust(8),
                '  .'.ljust(5))
        
        print('Pooled'.ljust(11),
                "{:7.3f}".format(Coefs[0,cnum+1]).ljust(9),
                "{:1.3f}".format(Pv_cl[0,cnum+1]).ljust(9),
                "{:4.3f}".format(CI_cl[0,cnum+1]).ljust(10),
                "{:4.3f}".format(CI_cl[1,cnum+1]).ljust(10),
                "{:4.3f}".format(H[0,cnum+1]).ljust(9),
                "{:4.3f}".format(H[1,cnum+1]).ljust(9),
                "{:4.0f}".format(Nh[0,cnum+1]+Nh[1,cnum+1]).ljust(8),
                '  .'.ljust(5))
        print('='*90)

    if pooled_opt["level"] != level:
        print(f"Pooled CI uses {pooled_opt['level']}%.")
    if count_fail>0:
        warnings.warn("rdrobust() could not run in one or more cutoffs.")

    #################################################################
    # Plots
    #################################################################

    if plot:
        intervals = CI_cl if conventional else CI
        plt.figure()
        plt.subplot(1, 2, 1)
        for k in range(cnum):
            plt.plot(clist[k], Coefs[0,k], 'o', c='blue', label='Estimate' if k == 0 else None)
            plt.plot([clist[k]]*2, intervals[:, k], c='blue',
                     label=f"{level}% CI" if k == 0 else None)
        xlim = plt.xlim()
        plt.axhline(y=Coefs[0,cnum+1], color='gray', label=f"Pooled estimate ({pooled_opt['level']}% CI)")
        plt.axhline(y = Coefs[0,cnum], color = 'red', label ='Weighted estimate')
        plt.axhline(y = 0, color = 'black',linestyle = 'dotted')
        plt.fill_between(xlim, intervals[0,cnum], intervals[1,cnum], color='red', alpha=.1)
        plt.fill_between(xlim, intervals[0,cnum+1], intervals[1,cnum+1], color='gray', alpha=.2)
        plt.xlabel("Cutoff")
        plt.ylabel("Treatment Effect")
        plt.legend()
        plt.subplots_adjust(wspace=0.4)

        plt.subplot(1, 2, 2)
        plt.bar(np.array(clist, dtype = str),height = W[0], color = 'gray')
        plt.xlabel("Cutoff")
        plt.ylabel("Weight")
        plt.show()
            

    #################################################################
    # Return values
    #################################################################

    class rdmc_output:
        def __init__(self, tau, se_rb, pv_rb, ci_rb_l, ci_rb_r, hl, hr, Nhl, Nhr, B, V, Coefs,
                     V_cl, W, Nh, CI, CI_cl, H, Bbw, Pv, Pv_cl, rdrobust_results, cfail):

            self.tau = tau
            self.se_rb = se_rb
            self.pv_rb = pv_rb
            self.ci_rb_l = ci_rb_l
            self.ci_rb_r = ci_rb_r
            self.hl = hl
            self.hr = hr
            self.Nhl = Nhl
            self.Nhr = Nhr
            self.B = B
            self.V = V
            self.Coefs = Coefs
            self.V_cl = V_cl
            self.W = W
            self.Nh = Nh
            self.CI = CI
            self.CI_cl = CI_cl
            self.H = H
            self.Bbw = Bbw
            self.Pv = Pv
            self.Pv_cl = Pv_cl
            self.rdrobust_results = rdrobust_results
            self.cfail = cfail

    colnames = list((np.arange(cnum)+1).astype('str')) + ["weighted","pooled"]
    rownames = pd.Index(["left","right"])

    output = rdmc_output(tau = rdr.Estimate.iloc[0,0],
                        se_rb = rdr.se.iloc[2,0],
                        pv_rb = rdr.pv.iloc[2,0],
                        ci_rb_l = rdr.ci.iloc[2,0],
                        ci_rb_r = rdr.ci.iloc[2,1],
                        hl = rdr.bws.iloc[0,0],
                        hr = rdr.bws.iloc[0,1],
                        Nhl = rdr.N_h[0],
                        Nhr = rdr.N_h[1],
                        B = pd.DataFrame(B, columns = colnames),
                        V = pd.DataFrame(V, columns = colnames),
                        Coefs = pd.DataFrame(Coefs, columns = colnames),
                        V_cl = pd.DataFrame(V_cl, columns = colnames),
                        W = W,
                        Nh = pd.DataFrame(Nh, columns = colnames, index = rownames),
                        CI = pd.DataFrame(CI, columns = colnames),
                        CI_cl = pd.DataFrame(CI_cl, columns = colnames),
                        H = pd.DataFrame(H, columns = colnames, index = rownames),
                        Bbw = pd.DataFrame(Bbw, columns = colnames, index = rownames),
                        Pv = pd.DataFrame(Pv, columns = colnames),
                        Pv_cl = pd.DataFrame(Pv_cl, columns = colnames),
                        rdrobust_results = rdr,
                        cfail = Cfail)
    
    return output
