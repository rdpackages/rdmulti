#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
import pandas  as pd
from rdrobust import rdrobust
from ._options import _column, _left_right, _matrix, _per_cutoff, _vector, _weights, _pooled_options, _cutoff_pairs


def rdms(Y, X, C, X2=None, zvar=None, C2=None, rangemat=None, xnorm=None,
         fuzzy=None, derivvec=None, pooled_opt=None, pvec=None, qvec=None,
         hmat=None, bmat=None, rhovec=None, covs_mat=None, covs_list=None,
         covs_dropvec=None, kernelvec=None, weightsvec=None,
         bwselectvec=None, scaleparvec=None, scaleregulvec=None,
         masspointsvec=None, bwcheckvec=None, bwrestrictvec=None,
         stdvarsvec=None, vcevec=None, nnmatchvec=None, cluster=None,
         sharpbwvec=None, allvec=None, level=95, plot=False,
         conventional=False, subset=None, data=None):
    
    """
    Point estimation and robust bias-corrected inference for multi-score designs

    rdms() implements point estimation and robust bias-corrected inference for
    Regression Discontinuity (RD) designs with multiple scores, including
    cumulative-cutoff designs and designs with two running variables.

    Author:
    Matias D. Cattaneo, Princeton University. Email: matias.d.cattaneo@gmail.com
    Rocio Titiunik, Princeton University. Email: rocio.titiunik@gmail.com
    Ricardo Masini, UC Davis. Email: ricardo.masini@gmail.com
    Gonzalo Vazquez-Bare, UC Santa Barbara. Email: gvazquezbare@gmail.com

    References:
    Cattaneo, M.D., R. Titiunik and G. Vazquez-Bare. (2020). [Analysis of Regression Discontinuity Designs with Multiple Cutoffs or Multiple Scores](https://rdpackages.github.io/references/Cattaneo-Titiunik-VazquezBare_2020_Stata.pdf). Stata Journal, forthcoming.

    Parameters:
        Y: Outcome variable.
        X: Running variable.
        C: Vector of cutoffs.
        X2: If specified, second running variable.
        zvar: If X2 is specified, treatment indicator.
        C2: Second coordinate of each cutoff. When C and C2 name columns,
            distinct complete pairs are kept in order of first appearance.
        rangemat: Lower and upper bounds per cutoff, on X for a single score
            or on the signed distance for two scores.
        xnorm: Normalized running variable to estimate pooled effect.
        fuzzy: Specifies a fuzzy design. See rdrobust() for details.
        derivvec: Vector of cutoff-specific order of derivatives. See rdrobust() for details.
        pooled_opt: Named literal options (e.g. 'h=20, level=99') or a dict for
            rdrobust(). Pooled fits inherit level and cluster unless overridden.
            Supply array options on the original sample, before subset.
        pvec: Vector of cutoff-specific polynomial orders. See rdrobust() for details.
        qvec: Vector of cutoff-specific polynomial orders for bias estimation. See rdrobust() for details.
        hmat: Matrix of cutoff-specific bandwidths. See rdrobust() for details.
        bmat: Matrix of cutoff-specific bandwidths for bias estimation. See rdrobust() for details.
        rhovec: Vector of cutoff-specific values of rho. See rdrobust() for details.
        covs_mat: Matrix of covariates.
        covs_list: List of covariates to be used in each cutoff.
        covs_dropvec: Vector indicating whether collinear covariates should be dropped at each cutoff. See rdrobust() for details.
        kernelvec: Vector of cutoff-specific kernels. See rdrobust() for details.
        weightsvec: One weight column or one column per cutoff. See rdrobust() for details.
        bwselectvec: Vector of cutoff-specific bandwidth selection methods. See rdrobust() for details.
        scaleparvec: Vector of cutoff-specific scale parameters. See rdrobust() for details.
        scaleregulvec: Vector of cutoff-specific scale regularization parameters. See rdrobust() for details.
        masspointsvec: Vector indicating how to handle repeated values at each cutoff. See rdrobust() for details.
        bwcheckvec: Vector indicating the value of bwcheck at each cutoff. See rdrobust() for details.
        bwrestrictvec: Vector indicating whether computed bandwidths are restricted to the range or runvar at each cutoff. See rdrobust() for details.
        stdvarsvec: Vector indicating whether variables are standardized at each cutoff. See rdrobust() for details.
        vcevec: Vector of cutoff-specific variance-covariance estimation methods. See rdrobust() for details.
        nnmatchvec: Vector of cutoff-specific nearest neighbors for variance estimation. See rdrobust() for details.
        cluster: Cluster ID variable. See rdrobust() for details.
        sharpbwvec: Vector indicating whether fuzzy RD bandwidth selection uses the sharp RD model at each cutoff. See rdrobust() for details.
        allvec: Vector indicating whether rdrobust() reports all inference procedures at each cutoff. See rdrobust() for details.
        level: Confidence level for confidence intervals. See rdrobust() for details.
        plot: Plots cutoff-specific and pooled estimates.
        conventional: Reports conventional, instead of robust-bias corrected, p-values and confidence intervals.
        subset: Optional subset of observations to use.
        data: Optional pandas DataFrame for resolving string variable names.

    Returns:
        B: Vector of bias-corrected coefficients.
        V: Vector of robust variances.
        Coefs: Vector of conventional coefficients.
        Nh: Vector of sample sizes within bandwidth at each cutoff.
        CI: Bias corrected confidence intervals.
        H: Bandwidth used at each cutoff.
        Pv: Vector of robust p-values.
        V_cl: Conventional variances.
        CI_cl: Conventional confidence intervals.
        Pv_cl: Conventional p-values.
        Bbw: Bias bandwidths on each side.

    Examples:
    # Toy dataset: cumulative cutoffs
    X = np.random.uniform(0, 100, 1000)
    C = [33, 66]
    Y = (1 + X) * (X < C[0]) + (0.8 + 0.8 * X) * ((X >= C[0]) & (X < C[1])) + (1.2 + 1.2 * X) * (X >= C[1]) + np.random.normal(size=1000)
    # rdms: basic syntax
    tmp = rdms(Y, X, C)
    """

    # Setup and error checking
    if not np.isscalar(level) or not 0 < level < 100:
        raise ValueError("level must be between 0 and 100")
    Y = _vector(Y, data)
    n_orig = len(Y)
    X = _vector(X, data, n_orig)
    X2 = _vector(X2, data, n_orig)
    zvar = _vector(zvar, data, n_orig)
    xnorm = _vector(xnorm, data, n_orig)
    fuzzy = _vector(fuzzy, data, n_orig)
    cluster = _vector(cluster, data, n_orig)
    C, C2 = _cutoff_pairs(C, C2, data)
    covs_mat = _matrix(covs_mat, data, n_orig)
    weightsvec = _matrix(weightsvec, data, n_orig)

    if subset is not None:
        subset = np.asarray(_column(subset, data))
        Y = Y[subset]
        X = X[subset]
        if X2 is not None:
            X2 = X2[subset]
        if zvar is not None:
            zvar = zvar[subset]
        if xnorm is not None:
            xnorm = xnorm[subset]
        if fuzzy is not None:
            fuzzy = fuzzy[subset]
        if cluster is not None:
            cluster = cluster[subset]
        if covs_mat is not None:
            covs_mat = covs_mat[subset]
        if weightsvec is not None:
            weightsvec = weightsvec[subset]

    if X2 is not None and zvar is None:
        raise ValueError("Need to specify zvar when X2 is specified")
    if X2 is not None and C2 is None:
        raise ValueError("Need to specify C2 if X2 is specified")

    if X2 is None and (C2 is not None or zvar is not None):
        raise ValueError("C2 and zvar require X2")
    if zvar is not None:
        zvar = zvar.astype(float)
        if not np.isin(zvar[~np.isnan(zvar)], [0, 1]).all():
            raise ValueError("zvar must be a binary treatment indicator")
    cnum = len(C)
    if not cnum or not np.isfinite(C).all() or (C2 is not None and not np.isfinite(C2).all()):
        raise ValueError("Supply at least one finite cutoff")

    if C2 is not None:
        if cnum != len(C2):
            raise ValueError("Cutoff coordinates incorrectly specified")

    if rangemat is not None:
        rangemat = np.asarray(rangemat, dtype=float)
        if rangemat.ndim == 1:
            rangemat = rangemat.reshape(cnum, 2)
        if rangemat.shape != (cnum, 2) or not np.all(rangemat[:, 0] <= rangemat[:, 1]):
            raise ValueError("rangemat needs an ordered lower and upper bound per cutoff")
    else:
        rangemat = np.column_stack((np.full(cnum, -np.inf), np.full(cnum, np.inf)))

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
        if covs_list is not None:
            if len(covs_list) != cnum:
                raise ValueError("Elements in covs_list should equal number of cutoffs")
    
    
    derivvec = _per_cutoff(derivvec, cnum, None)
    pvec = _per_cutoff(pvec, cnum, None)
    qvec = _per_cutoff(qvec, cnum, None)
    rhovec = _per_cutoff(rhovec, cnum, None)
    bwcheckvec = _per_cutoff(bwcheckvec, cnum, None)
   

    B = np.full((1, cnum+1), np.nan)
    V = np.full((1, cnum+1), np.nan)
    Coefs = np.full((1, cnum+1), np.nan)
    V_cl = np.full((1, cnum+1), np.nan)
    Nh = np.full((2, cnum+1), np.nan)
    CI = np.full((2, cnum+1), np.nan)
    CI_cl = np.full((2, cnum+1), np.nan)
    Pv = np.full((1, cnum+1), np.nan)
    Pv_cl = np.full((1, cnum+1), np.nan)
    H = np.full((2, cnum+1), np.nan)
    Bbw = np.full((2, cnum+1), np.nan)

    c_disp = []

    #################################################################
    # Calculate cutoff-specific estimates
    #################################################################
   
    for c in range(cnum):
        if X2 is None:
            xc_all = X - C[c]
            in_range = X
            c_disp.append(round(C[c], 2))
        else:
            xc_all = np.hypot(X - C[c], X2 - C2[c]) * (2 * zvar - 1)
            in_range = xc_all
        cutoff_mask = (in_range >= rangemat[c, 0]) & (in_range <= rangemat[c, 1])
        yc = Y[cutoff_mask]
        xc = xc_all[cutoff_mask]

        weightsc = None
        if weightsvec is not None:
            weightsc = weightsvec[cutoff_mask, c]

        covs_aux = None
        if covs_mat is not None:
            covs_mat_c = covs_mat[cutoff_mask, :]
            if covs_list is not None:
                covs_aux = covs_mat_c[:, covs_list[c]]
            else:
                covs_aux = covs_mat_c

        fuzzyc = fuzzy[cutoff_mask] if fuzzy is not None else None

        if cluster is not None:
            cc  = cluster[cutoff_mask]
        else:
            cc = None

        rdr_tmp = rdrobust(yc, xc,
                            fuzzy=fuzzyc,
                            deriv=derivvec[c],
                            p=pvec[c],
                            q=qvec[c],
                            h=hmat[c],
                            b=bmat[c],
                            rho=rhovec[c],
                            covs=covs_aux,
                            covs_drop=covs_dropvec[c],
                            kernel=kernelvec[c],
                            weights=weightsc,
                            bwselect=bwselectvec[c],
                            scalepar=scaleparvec[c],
                            scaleregul=scaleregulvec[c],
                            masspoints=masspointsvec[c],
                            bwcheck=bwcheckvec[c],
                            bwrestrict=bwrestrictvec[c],
                            stdvars=stdvarsvec[c],
                            vce=vcevec[c],
                            nnmatch=nnmatchvec[c],
                            cluster=cc,
                            sharpbw=sharpbwvec[c],
                            all=allvec[c],
                            level=level)

        B[0,c] = rdr_tmp.Estimate.iloc[0,1]
        V[0,c] = rdr_tmp.se.iloc[2,0]**2
        Coefs[0,c] = rdr_tmp.Estimate.iloc[0,0]
        V_cl[0,c] = rdr_tmp.se.iloc[0,0]**2
        CI[:,c] = rdr_tmp.ci.iloc[2]
        CI_cl[:,c] = rdr_tmp.ci.iloc[0]
        H[:,c] = rdr_tmp.bws.iloc[0,:]
        Bbw[:,c] = rdr_tmp.bws.iloc[1,:]
        Nh[:,c] = rdr_tmp.N_h
        Pv[0,c] = rdr_tmp.pv.iloc[2,0]
        Pv_cl[0,c] = rdr_tmp.pv.iloc[0,0]

    #################################################################
    # Calculate pooled estimates
    #################################################################

    if xnorm is not None:

        pooled_opt = _pooled_options(pooled_opt, level, cluster, data, subset, n_orig)
        rdr_tmp = rdrobust(Y, xnorm, fuzzy=fuzzy, **pooled_opt)
        
        B[0,cnum] = rdr_tmp.Estimate.iloc[0,1]
        V[0,cnum] = rdr_tmp.se.iloc[2,0]**2
        Coefs[0,cnum] = rdr_tmp.Estimate.iloc[0,0]
        V_cl[0,cnum] = rdr_tmp.se.iloc[0,0]**2
        CI[:,cnum] = rdr_tmp.ci.iloc[2]
        CI_cl[:,cnum] = rdr_tmp.ci.iloc[0]
        H[:,cnum] = rdr_tmp.bws.iloc[0,:]
        Bbw[:,cnum] = rdr_tmp.bws.iloc[1,:]
        Nh[:,cnum] = rdr_tmp.N_h
        Pv[0,cnum] = rdr_tmp.pv.iloc[2,0]
        Pv_cl[0,cnum] = rdr_tmp.pv.iloc[0,0]

    #################################################################
    # Display results
    #################################################################

    print('')
    print('='*85)
    print('Cutoff'.ljust(16),
            'Coef.'.ljust(8),
            'P-value'.ljust(16),
            f'{level}% CI'.ljust(16),
            'hl'.ljust(9),
            'hr'.ljust(9),
            'Nh'.ljust(5)), 
    print('='*85)
    
    if not conventional:
        for k in range(cnum):
            if C2 is None:
                print("{:4.2f}".format(c_disp[k]).ljust(17), end="")
            else:
                print('(', C[k], ' , ', C2[k],')'.ljust(4), sep="",end="")
            print(
                "{:7.3f}".format(Coefs[0,k]).ljust(9),
                "{:1.3f}".format(Pv[0,k]).ljust(9),
                "{:4.3f}".format(CI[0,k]).ljust(10),
                "{:4.3f}".format(CI[1,k]).ljust(10),
                "{:4.3f}".format(H[0,k]).ljust(9),
                "{:4.3f}".format(H[1,k]).ljust(9),
                "{:4.0f}".format(Nh[0,k]+Nh[1,k]).ljust(8))

        if xnorm is not None:
            print('-'*85)

            print('Pooled'.ljust(15),
                "{:7.3f}".format(Coefs[0,cnum]).ljust(9),
                "{:1.3f}".format(Pv[0,cnum]).ljust(9),
                "{:4.3f}".format(CI[0,cnum]).ljust(10),
                "{:4.3f}".format(CI[1,cnum]).ljust(10),
                "{:4.3f}".format(H[0,cnum]).ljust(9),
                "{:4.3f}".format(H[1,cnum]).ljust(9),
                "{:4.0f}".format(Nh[0,cnum]+Nh[1,cnum]).ljust(8))
    else:
        for k in range(cnum):
            if C2 is None:
                print("{:4.2f}".format(c_disp[k]).ljust(17), end="")
            else:
                print('(', C[k], ' , ', C2[k],')'.ljust(4), sep="",end="")
            print(
                "{:7.3f}".format(Coefs[0,k]).ljust(9),
                "{:1.3f}".format(Pv_cl[0,k]).ljust(9),
                "{:4.3f}".format(CI_cl[0,k]).ljust(10),
                "{:4.3f}".format(CI_cl[1,k]).ljust(10),
                "{:4.3f}".format(H[0,k]).ljust(9),
                "{:4.3f}".format(H[1,k]).ljust(9),
                "{:4.0f}".format(Nh[0,k]+Nh[1,k]).ljust(8))
        
        if xnorm is not None:
            print('-'*85)
            print('Pooled'.ljust(15),
            "{:7.3f}".format(Coefs[0,cnum]).ljust(9),
            "{:1.3f}".format(Pv_cl[0,cnum]).ljust(9),
            "{:4.3f}".format(CI_cl[0,cnum]).ljust(10),
            "{:4.3f}".format(CI_cl[1,cnum]).ljust(10),
            "{:4.3f}".format(H[0,cnum]).ljust(9),
            "{:4.3f}".format(H[1,cnum]).ljust(9),
            "{:4.0f}".format(Nh[0,cnum]+Nh[1,cnum]).ljust(8))

    print('='*85)
    if xnorm is not None and pooled_opt['level'] != level:
        print(f"Pooled CI uses {pooled_opt['level']}%.")

    #################################################################
    # Return values
    ################################################################

    if plot:
        import matplotlib.pyplot as plt
        _, ax = plt.subplots()
        xpos = np.arange(1, cnum + 1)
        intervals = CI_cl if conventional else CI
        ax.vlines(xpos, *intervals[:, :cnum], label=f"{level}% CI")
        ax.scatter(xpos, Coefs[0, :cnum], label="Estimate")
        if xnorm is not None:
            ax.axhline(Coefs[0, -1], color="gray", label="Pooled estimate")
            ax.axhspan(*intervals[:, -1], color="gray", alpha=.2,
                       label=f"{pooled_opt['level']}% pooled CI")
        ax.set_xticks(xpos)
        ax.set_xticklabels([str(c) for c in C] if C2 is None else
                           [f"({a}, {b})" for a, b in zip(C, C2)])
        ax.set(xlabel="Cutoff", ylabel="Treatment effect")
        ax.legend()
        plt.show()

    colnames = list((np.arange(cnum)+1).astype('str')) + ["pooled"]
    rownames = pd.Index(["left","right"])

    output = {
        "B": pd.DataFrame(B,columns = colnames),
        "V": pd.DataFrame(V, columns = colnames),
        "Coefs": pd.DataFrame(Coefs, columns = colnames),
        "V_cl": pd.DataFrame(V_cl, columns = colnames),
        "Nh": pd.DataFrame(Nh, columns = colnames, index = rownames),
        "CI": pd.DataFrame(CI, columns = colnames),
        "CI_cl": pd.DataFrame(CI_cl, columns = colnames),
        "H": pd.DataFrame(H, columns = colnames, index = rownames),
        "Bbw": pd.DataFrame(Bbw, columns = colnames, index = rownames),
        "Pv": pd.DataFrame(Pv, columns = colnames),
        "Pv_cl": pd.DataFrame(Pv_cl, columns = colnames)
    }

    return output
