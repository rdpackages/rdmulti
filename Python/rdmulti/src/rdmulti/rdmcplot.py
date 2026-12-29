#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from rdrobust import rdplot
from ._options import _column, _left_right, _matrix, _per_cutoff, _vector, _weights


def rdmcplot(Y, X, C, nbinsmat=None, binselectvec=None, scalevec=None,
             supportmat=None, pvec=None, hmat=None, kernelvec=None,
             weightsvec=None, covs_mat=None, covs_list=None, covs_evalvec=None,
             covs_dropvec=None, masspointsvec=None, ci=None, shade=False,
             col_bins=None, pch_bins=None,
             col_poly=None, lty_poly=None, col_xline=None, lty_xline=None,
             nobins=False, nopoly=False, noxline=False, nodraw=False,
             subset=None, data=None):
    
    """
    Data-driven RD plots for multi-cutoff designs

    rdmcplot() implements data-driven Regression Discontinuity (RD) plots for
    designs with multiple cutoffs.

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
        C: Cutoff variable.
        nbinsmat: Matrix of cutoff-specific number of bins. See rdplot() for details.
        binselectvec: Vector of cutoff-specific bins selection method. See rdplot() for details.
        scalevec: Vector of cutoff-specific scale factors. See rdplot() for details.
        supportmat: Matrix of cutoff-specific support conditions. See rdplot() for details.
        pvec: Vector of cutoff-specific polynomial orders. See rdplot() for details.
        hmat: Matrix of cutoff-specific bandwidths. See rdplot() for details.
        kernelvec: Vector of cutoff-specific kernels. See rdplot() for details.
        weightsvec: One weight column or one column per cutoff. See rdplot() for details.
        covs_mat: Matrix of covariates.
        covs_list: List of covariates to be used in each cutoff.
        covs_evalvec: Vector indicating the evaluation point for additional covariates. See rdrobust() for details.
        covs_dropvec: Vector indicating whether collinear covariates should be dropped at each cutoff. See rdrobust() for details.
        masspointsvec: Vector indicating how to handle repeated values at each cutoff. See rdplot() for details.
        ci: Adds confidence intervals of the specified level to the plot. See rdrobust() for details.
        shade: Draw shaded intervals on each side when ci is supplied.
        col_bins: Vector of colors for bins.
        pch_bins: Vector of characters (pch) type for bins.
        col_poly: Vector of colors for polynomial curves.
        lty_poly: Vector of lty for polynomial curves.
        col_xline: Vector of colors for vertical lines.
        lty_xline: Vector of lty for vertical lines.
        nobins: Omits bins plot.
        nopoly: Omits polynomial curve plot.
        noxline: Omits vertical lines indicating the cutoffs.
        nodraw: Omits plot.
        subset: Optional subset of observations to use.
        data: Optional pandas DataFrame for resolving string variable names.

    Returns:
        clist: List of cutoffs.
        cnum: Number of cutoffs.
        X0: Matrix of X values for control units.
        X1: Matrix of X values for treated units.
        Yhat0: Estimated polynomial for control units.
        Yhat1: Estimated polynomial for treated units.
        Xmean: Bin average of X values.
        Ymean: Bin average for Y values.
        CI_l: Lower end of confidence intervals.
        CI_r: Upper end of confidence intervals.
        cfail: Cutoffs where rdrobust() encountered problems.

    Examples:
    # Toy dataset
    X = np.random.uniform(0, 100, 1000)
    C = np.concatenate([np.repeat(33, 500), np.repeat(66, 500)])
    Y = (1 + X + (X >= C)) * (C == 33) + (0.5 + 0.5 * X + 0.8 * (X >= C)) * (C == 66) + np.random.normal(size=1000)
    # rdmcplot with standard syntax
    tmp = rdmcplot(Y, X, C)
    """

    #################################################################
    # Setup and error checking
    #################################################################

    Y = _vector(Y, data)
    n_orig = len(Y)
    X = _vector(X, data, n_orig)
    C = _vector(C, data, n_orig)
    covs_mat = _matrix(covs_mat, data, n_orig)
    weightsvec = _matrix(weightsvec, data, n_orig)

    if subset is not None:
        subset = np.asarray(_column(subset, data))
        Y = Y[subset]
        X = X[subset]
        if C is not None:
            C = C[subset]
        if covs_mat is not None:
            covs_mat = covs_mat[subset]
        if weightsvec is not None:
            weightsvec = weightsvec[subset]

    C = C.astype(float)
    if not np.isfinite(C).any():
        raise ValueError("No nonmissing cutoffs")
    if np.nanmax(C) >= np.nanmax(X) or np.nanmin(C) <= np.nanmin(X):
        raise ValueError("Cutoff variable outside range of running variable")

    clist = np.unique(C[~np.isnan(C)])
    cnum = len(clist)

    pvec = _per_cutoff(pvec, cnum, 4)

    if hmat is not None:
        hmat = _left_right(hmat, cnum)
        haux = hmat
    else:
        hmat = np.repeat(None,cnum)
        haux = np.full((cnum, 2), np.inf)

    nbinsmat = _left_right(nbinsmat, cnum)
    supportmat = _left_right(supportmat, cnum)

    binselectvec = _per_cutoff(binselectvec, cnum, 'esmv')

    scalevec = _per_cutoff(scalevec, cnum, 1)

    kernelvec = _per_cutoff(kernelvec, cnum, 'uni')

    covs_evalvec = _per_cutoff(covs_evalvec, cnum, 'mean')

    covs_dropvec = _per_cutoff(covs_dropvec, cnum, True)
    
    masspointsvec = _per_cutoff(masspointsvec, cnum, 'adjust')

    weightsvec = _weights(weightsvec, cnum)

    if covs_mat is not None:
        if covs_list is not None:
            if len(covs_list) != cnum:
                raise ValueError("Elements in covs_list should equal number of cutoffs")

    X0 = np.full((len(Y), cnum), np.nan)
    X1 = np.full((len(Y), cnum), np.nan)
    YHAT0 = np.full((len(Y), cnum), np.nan)
    YHAT1 = np.full((len(Y), cnum), np.nan)
    XMEAN = np.full((len(Y), cnum), np.nan)
    YMEAN = np.full((len(Y), cnum), np.nan)
    CI_l = np.full((len(Y), cnum), np.nan)
    CI_r = np.full((len(Y), cnum), np.nan)
    Cfail = np.array([])

    #################################################################
    # Construct variables for plots
    #################################################################

    count = 0
    count_fail = 0

    for c in clist:
        cutoff_mask = (C == c) & (X <= c + haux[count, 1]) & (X >= c - haux[count, 0])
        yc = Y[cutoff_mask]
        xc = X[cutoff_mask]
        if covs_mat is not None:
            covs_mat_c = covs_mat[cutoff_mask, :]
            if covs_list is not None:
                covs_aux = covs_mat_c[:, covs_list[count]]
            else:
                covs_aux = covs_mat_c
        else:
            covs_aux = None

        weightsc = None if weightsvec is None else weightsvec[cutoff_mask, count]

        try:
            aux = rdplot(yc, xc, c=c,
                        nbins=nbinsmat[count],
                        binselect=binselectvec[count],
                        scale=scalevec[count],
                        support=supportmat[count],
                        p=pvec[count],
                        h=hmat[count],
                        kernel=kernelvec[count],
                        weights=weightsc,
                        covs=covs_aux,
                        covs_eval=covs_evalvec[count],
                        covs_drop=covs_dropvec[count],
                        masspoints=masspointsvec[count],
                        ci=ci,
                        shade=shade,
                        hide=True)
        except Exception as exc:
            last_error = exc
            Cfail = np.append(Cfail, c)
            count_fail += 1
        
        else:
            xmean = aux.vars_bins.iloc[:,1].values
            ymean = aux.vars_bins.iloc[:,2].values
            
            complete = np.isfinite(xmean) & np.isfinite(ymean)
            xmean, ymean = xmean[complete], ymean[complete]
            
            x0 = aux.vars_poly.iloc[:,0].values
            smaller = x0 < c
            greater = x0 > c
            x0 = x0[smaller]
            
            yhat0 = aux.vars_poly.iloc[:,1].values
            yhat0 = yhat0[smaller]
            
            x1 = aux.vars_poly.iloc[:,0].values
            x1 = x1[greater]
            
            yhat1 = aux.vars_poly.iloc[:,1].values
            yhat1 = yhat1[greater]
            
            XMEAN[:len(xmean), count] = xmean
            YMEAN[:len(ymean), count] = ymean
            # rdplot uses a fixed evaluation grid, even for small samples.
            if max(len(x0), len(x1)) > X0.shape[0]:
                pad = ((0, max(len(x0), len(x1)) - X0.shape[0]), (0, 0))
                X0, X1, YHAT0, YHAT1 = (
                    np.pad(a, pad, constant_values=np.nan) for a in (X0, X1, YHAT0, YHAT1))
            X0[:len(x0), count] = x0
            X1[:len(x1), count] = x1
            YHAT0[:len(yhat0), count] = yhat0
            YHAT1[:len(yhat1), count] = yhat1

            if ci is not None:
                ci_l = aux.vars_bins.iloc[:, 7].to_numpy()[complete]
                ci_r = aux.vars_bins.iloc[:, 8].to_numpy()[complete]
                CI_l[:len(ci_l), count] = ci_l
                CI_r[:len(ci_r), count] = ci_r
        finally:
            count += 1


    if count_fail == cnum:
        raise ValueError("rdplot failed at every cutoff") from last_error

    Xmean = pd.DataFrame(XMEAN)
    Ymean = pd.DataFrame(YMEAN)
    X0 = pd.DataFrame(X0)
    X1 = pd.DataFrame(X1)
    Yhat0 = pd.DataFrame(YHAT0)
    Yhat1 = pd.DataFrame(YHAT1)
    CI_l = pd.DataFrame(CI_l)
    CI_r = pd.DataFrame(CI_r)

    Xmean.columns = [f"Xmean{i + 1}" for i in range(Xmean.shape[1])]
    Ymean.columns = [f"Ymean{i + 1}" for i in range(Ymean.shape[1])]
    X0.columns = [f"X0_{i + 1}" for i in range(X0.shape[1])]
    X1.columns = [f"X1_{i + 1}" for i in range(X1.shape[1])]
    Yhat0.columns = [f"Yhat0_{i + 1}" for i in range(Yhat0.shape[1])]
    Yhat1.columns = [f"Yhat1_{i + 1}" for i in range(Yhat1.shape[1])]

    if ci is not None:
        CI_l.columns = [f"CI_l_{i + 1}" for i in range(CI_l.shape[1])]
        CI_r.columns = [f"CI_r_{i + 1}" for i in range(CI_r.shape[1])]

    #################################################################
    # Plots
    #################################################################
    
    # Matplotlib does not know the R names gray50, khaki4, brown3, darkgoldenrod4 and cyan4.
    colorlist = ['darkblue', 'darkred', 'darkgreen', 'darkorange', '#7F7F7F', '#8B864E', '#CD3333', 'blue', '#8B6508', '#008B8B']

    if col_bins is None:
        col_bins = colorlist

    if pch_bins is None:
        pch_bins = ['o'] * cnum

    if col_poly is None:
        col_poly = colorlist

    if lty_poly is None:
        lty_poly = ['solid'] * cnum

    if col_xline is None:
        col_xline = colorlist

    if lty_xline is None:
        lty_xline = ['dashed'] * cnum

    if nodraw:
        rdmc_plot = Figure().add_subplot(111)
    else:
        rdmc_plot = plt.figure().gca()
    rdmc_plot.set_xlabel('Running variable')
    rdmc_plot.set_ylabel('Outcome')

    if not nobins:
        for c in range(cnum):
            color = col_bins[c % len(col_bins)]
            rdmc_plot.plot(Xmean.iloc[:, c].values,
                            Ymean.iloc[:, c].values,
                            marker=pch_bins[c % len(pch_bins)],
                            mfc='none',
                            color=color,
                            linestyle='None')

    if ci is not None:
        for c in range(cnum):
            color = col_bins[c % len(col_bins)]
            if shade:
                x = Xmean.iloc[:, c].to_numpy()
                for side in (x < clist[c], x >= clist[c]):
                    rdmc_plot.fill_between(x[side], CI_l.iloc[side, c], CI_r.iloc[side, c],
                                           color=color, alpha=.2)
                continue
            yerr = [
                Ymean.iloc[:, c].values - CI_l.iloc[:, c].values,
                CI_r.iloc[:, c].values - Ymean.iloc[:, c].values
            ]
            rdmc_plot.errorbar(Xmean.iloc[:, c].values,
                                Ymean.iloc[:, c].values,
                                yerr=yerr,
                                color=color,
                                linestyle='None',
                                elinewidth=1)

    if not nopoly:
        for c in range(cnum):
            color = col_poly[c % len(col_poly)]
            rdmc_plot.plot(X0.iloc[:, c].values,
                            Yhat0.iloc[:, c].values,
                            color=color,
                            linestyle=lty_poly[c % len(lty_poly)])
            rdmc_plot.plot(X1.iloc[:, c].values,
                            Yhat1.iloc[:, c].values,
                            color=color,
                            linestyle=lty_poly[c % len(lty_poly)])

    if not noxline:
        for c in range(cnum):
            rdmc_plot.axvline(x=clist[c],
                              color=col_xline[c % len(col_xline)],
                              linestyle=lty_xline[c % len(lty_xline)])

    if not nodraw:
        plt.show()

    if count_fail > 0:
        print("rdplot() could not run in one or more cutoffs.")

    #################################################################
    # Return values
    #################################################################

    if ci is None:
        output = {
            'clist': clist,
            'cnum': cnum,
            'X0': X0,
            'X1': X1,
            'Yhat0': Yhat0,
            'Yhat1': Yhat1,
            'Xmean': Xmean,
            'Ymean': Ymean,
            'rdmc_plot': rdmc_plot,
            'cfail': Cfail
        }
    else:
        output = {
            'clist': clist,
            'cnum': cnum,
            'X0': X0,
            'X1': X1,
            'Yhat0': Yhat0,
            'Yhat1': Yhat1,
            'Xmean': Xmean,
            'Ymean': Ymean,
            'rdmc_plot': rdmc_plot,
            'CI_l': CI_l,
            'CI_r': CI_r,
            'cfail': Cfail
        }
    return output
