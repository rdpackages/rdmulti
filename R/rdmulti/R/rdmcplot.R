###################################################################
# rdmcplot: data-driven RD plots for multi-cutoff designs
# !version 2.1.0 29-Dec-2026
# Authors: Matias Cattaneo, Rocio Titiunik, Gonzalo Vazquez-Bare
###################################################################

#' Data-driven RD plots for multi-cutoff designs
#'
#' \code{rdmcplot()} implements data-driven Regression Discontinuity (RD) plots
#' for designs with multiple cutoffs.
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
#' Cattaneo, M.D., R. Titiunik and G. Vazquez-Bare. (2020). \href{https://rdpackages.github.io/references/Cattaneo-Titiunik-VazquezBare_2020_Stata.pdf}{Analysis of Regression Discontinuity Designs with Multiple Cutoffs or Multiple Scores}. \emph{Stata Journal}, forthcoming.
#'
#'
#' @param Y outcome variable.
#' @param X running variable.
#' @param C cutoff variable.
#' @param nbinsmat matrix of cutoff-specific number of bins. See \code{rdplot()}
#'   for details.
#' @param binselectvec vector of cutoff-specific bins selection method. See
#'   \code{rdplot()} for details.
#' @param scalevec vector of cutoff-specific scale factors. See \code{rdplot()}
#'   for details.
#' @param supportmat matrix of cutoff-specific support conditions. See
#'   \code{rdplot()} for details.
#' @param pvec vector of cutoff-specific polynomial orders. See \code{rdplot()}
#'   for details.
#' @param hmat matrix of cutoff-specific bandwidths. See \code{rdplot()} for
#'   details.
#' @param kernelvec vector of cutoff-specific kernels. See \code{rdplot()} for
#'   details.
#' @param weightsvec variable names or numeric weights, with one column shared by all cutoffs
#'   or one per cutoff. Supply weights before applying \code{subset}.
#' @param covs_mat matrix of covariates. See \code{rdplot()} for
#'   details.
#' @param covs_list list of covariates to be used in each cutoff.
#' @param covs_evalvec vector indicating the evaluation point for additional
#'   covariates. See \code{rdrobust()} for details.
#' @param covs_dropvec vector indicating whether collinear covariates should be
#'   dropped at each cutoff. See \code{rdrobust()} for details.
#' @param ginv.tolvec vector of cutoff-specific tolerances for generalized
#'   inverse calculations. See \code{rdplot()} for details.
#' @param masspointsvec vector indicating how to handle repeated values at each
#'   cutoff. See \code{rdplot()} for details.
#' @param ci adds confidence intervals of the specified level to the plot. See
#'   \code{rdrobust()} for details.
#' @param shade draw shaded intervals separately on each side when \code{ci} is supplied.
#' @param col_bins vector of colors for bins.
#' @param pch_bins vector of characters (pch) type for bins.
#' @param col_poly vector of colors for polynomial curves.
#' @param lty_poly vector of lty for polynomial curves.
#' @param col_xline vector of colors for vertical lines.
#' @param lty_xline vector of lty for vertical lines.
#' @param nobins omits bins plot.
#' @param nopoly omits polynomial curve plot.
#' @param noxline omits vertical lines indicating the cutoffs.
#' @param nodraw omits plot.
#' @param subset optional subset of observations to use.
#' @param data optional data frame for resolving string variable names.
#'
#'
#' @return
#' \item{clist}{list of cutoffs}
#' \item{cnum}{number of cutoffs}
#' \item{X0}{matrix of X values for control units}
#' \item{X1}{matrix of X values for treated units}
#' \item{Yhat0}{estimated polynomial for control units}
#' \item{Yhat1}{estimated polynomial for treated units}
#' \item{Xmean}{bin average of X values}
#' \item{Ymean}{bin average for Y values}
#' \item{CI_l}{lower end of confidence intervals}
#' \item{CI_r}{upper end of confidence intervals}
#' \item{cfail}{Cutoffs where rdrobust() encountered problems}

#'
#'
#' @examples
#' # Toy dataset
#' X <- runif(1000,0,100)
#' C <- c(rep(33,500),rep(66,500))
#' Y <- (1 + X + (X>=C))*(C==33)+(.5 + .5*X + .8*(X>=C))*(C==66) + rnorm(1000)
#' # rdmcplot with standard syntax
#' tmp <- rdmcplot(Y,X,C)
#'
#'
#' @export

rdmcplot <- function(Y,X,C,nbinsmat=NULL,binselectvec=NULL,scalevec=NULL,
                     supportmat=NULL,pvec=NULL,hmat=NULL,kernelvec=NULL,
                     weightsvec=NULL,covs_mat=NULL,covs_list=NULL,covs_evalvec=NULL,
                     covs_dropvec=NULL,ginv.tolvec=NULL,masspointsvec=NULL,
                     ci=NULL,shade=FALSE,col_bins=NULL,pch_bins=NULL,
                     col_poly=NULL,lty_poly=NULL,col_xline=NULL,lty_xline=NULL,
                     nobins=FALSE,nopoly=FALSE,noxline=FALSE,nodraw=FALSE,
                     subset=NULL,data=NULL){

  #################################################################
  # Setup and error checking
  #################################################################

  if (!is.null(data)){
    if (is.character(Y) && length(Y)==1) Y <- data[[Y]]
    if (is.character(X) && length(X)==1) X <- data[[X]]
    if (is.character(C) && length(C)==1) C <- data[[C]]
    if (!is.null(covs_mat) && is.character(covs_mat)) covs_mat <- data[,covs_mat,drop=FALSE]
  }

  n.orig <- length(Y)
  inputs <- list(X, C, covs_mat)
  if (any(vapply(inputs, function(x) !is.null(x) && NROW(x) != n.orig, logical(1))))
    stop("Observation vectors must have one value per observation")
  if (!is.null(subset)){
    Y <- Y[subset]
    X <- X[subset]
    C <- C[subset]
    if (!is.null(covs_mat) && nrow(as.matrix(covs_mat))==n.orig) covs_mat <- as.matrix(covs_mat)[subset,,drop=FALSE]
  }

  if (!is.numeric(C)){stop('C has to be numeric')}
  if (!any(is.finite(C))) stop("No nonmissing cutoffs")
  if (max(C,na.rm=TRUE)>=max(X,na.rm=TRUE) | min(C,na.rm=TRUE)<=min(X,na.rm=TRUE)){stop('cutoff variable outside range of running variable')}

  clist <- sort(unique(C))
  cnum <- length(clist)
  weightsvec <- .rd_weights(weightsvec, data, parent.frame(), subset, n.orig, cnum)

  pvec <- .rd_per_cutoff(pvec, cnum, 4)
  hmat <- .rd_sides(hmat, cnum)
  haux <- if (is.null(hmat)) matrix(Inf,cnum,2) else hmat
  nbinsmat <- .rd_sides(nbinsmat, cnum)
  supportmat <- .rd_sides(supportmat, cnum)
  if (is.null(supportmat)) supportmat <- matrix(NA, cnum, 2)
  binselectvec <- .rd_per_cutoff(binselectvec, cnum, 'esmv')
  scalevec <- .rd_per_cutoff(scalevec, cnum, 1)
  kernelvec <- .rd_per_cutoff(kernelvec, cnum, 'uni')
  covs_evalvec <- .rd_per_cutoff(covs_evalvec, cnum, 'mean')
  covs_dropvec <- .rd_per_cutoff(covs_dropvec, cnum, TRUE)
  ginv.tolvec <- .rd_per_cutoff(ginv.tolvec, cnum, 1e-20)
  masspointsvec <- .rd_per_cutoff(masspointsvec, cnum, 'adjust')
  if (!is.null(covs_mat)){
    covs_mat <- as.matrix(covs_mat)
    if (!is.null(covs_list)){
      if (length(covs_list)!=cnum) stop('Elements in covs_list should equal number of cutoffs')
    }
  }

  # The polynomial grid can be longer than the estimation sample.
  X0 <- X1 <- YHAT0 <- YHAT1 <- vector("list", cnum)
  XMEAN <- YMEAN <- CI_l <- CI_r <- vector("list", cnum)
  Cfail <- numeric()


  #################################################################
  # Construct variables for plots
  #################################################################

  count <- 1
  count_fail <- 0
  for (c in clist){

    use <- which(C==c & X<=c+haux[count,2] & X>=c-haux[count,1])
    yc <- Y[use]
    xc <- X[use]

    if (!is.null(covs_mat)){
      covs_mat_c <- covs_mat[use,,drop=FALSE]
      if (!is.null(covs_list)){
        covs_aux <- covs_mat_c[,covs_list[[count]],drop=FALSE]
      } else{
        covs_aux <- covs_mat_c
      }
    } else {
      covs_aux <- NULL
    }

    weightsc <- if (!is.null(weightsvec)) weightsvec[use,count]

    aux <- try(rdrobust::rdplot(yc,xc,c=c,
                                nbins=nbinsmat[count,],
                                binselect=binselectvec[count],
                                scale=scalevec[count],
                                p=pvec[count],
                                h=hmat[count,],
                                kernel=kernelvec[count],
                                weights=weightsc,
                                covs=covs_aux,
                                covs_eval=covs_evalvec[count],
                                covs_drop=covs_dropvec[count],
                                ginv.tol=ginv.tolvec[count],
                                support=if (all(is.na(supportmat[count,]))) NULL else supportmat[count,],
                                masspoints=masspointsvec[count],
                                ci=ci,
                                shade=shade,
                                hide=TRUE),
               silent=TRUE)

    if (!inherits(aux,'try-error')){
      bins <- aux$vars_bins
      keep <- is.finite(bins[,2]) & is.finite(bins[,3])
      XMEAN[[count]] <- bins[keep,2]
      YMEAN[[count]] <- bins[keep,3]
      if (!is.null(ci)) {
        CI_l[[count]] <- bins[keep,8]
        CI_r[[count]] <- bins[keep,9]
      }
      grid <- aux$vars_poly
      X0[[count]] <- grid[grid[,1]<c,1]
      X1[[count]] <- grid[grid[,1]>c,1]
      YHAT0[[count]] <- grid[grid[,1]<c,2]
      YHAT1[[count]] <- grid[grid[,1]>c,2]
    } else{
      Cfail <- c(Cfail,c)
      count_fail <- count_fail + 1
    }

    count <- count + 1

  }

  if (count_fail == cnum) stop("rdplot failed at every cutoff: ", as.character(aux))
  as_frame <- function(columns, prefix) {
    nr <- max(lengths(columns))
    values <- lapply(columns, function(x) {
      if (is.null(x)) return(rep(NA_real_, nr))
      length(x) <- nr
      x
    })
    names(values) <- paste0(prefix, seq_len(cnum))
    as.data.frame(values)
  }
  Xmean <- as_frame(XMEAN, "Xmean")
  Ymean <- as_frame(YMEAN, "Ymean")
  X0 <- as_frame(X0, "X0_")
  X1 <- as_frame(X1, "X1_")
  Yhat0 <- as_frame(YHAT0, "Yhat0_")
  Yhat1 <- as_frame(YHAT1, "Yhat1_")
  if (!is.null(ci)) {
    CI_l <- as_frame(CI_l, "CI_l_")
    CI_r <- as_frame(CI_r, "CI_r_")
  }

  #################################################################
  # Plots
  #################################################################

  colorlist <- c('darkblue','darkred','darkgreen','darkorange','gray50','khaki4','brown3','blue','darkgoldenrod4','cyan4')

  if (is.null(col_bins)){
    col_bins <- colorlist
  }
  if (is.null(pch_bins)){
    pch_bins <- rep(1,cnum)
  }
  if (is.null(col_poly)){
    col_poly <- colorlist
  }
  if (is.null(lty_poly)){
    lty_poly <- rep('solid',cnum)
  }
  if (is.null(col_xline)){
    col_xline <- colorlist
  }
  if (is.null(lty_xline)){
    lty_xline <- rep('dashed',cnum)
  }

  col_bins <- rep_len(col_bins, cnum)
  col_poly <- rep_len(col_poly, cnum)
  col_xline <- rep_len(col_xline, cnum)
  pch_bins <- rep_len(pch_bins, cnum)
  lty_poly <- rep_len(lty_poly, cnum)
  lty_xline <- rep_len(lty_xline, cnum)

  rdmc_plot <- ggplot() + theme_bw() + labs(x='Running variable', y='Outcome')

  if (nobins==FALSE){
    for (c in 1:cnum){
      plot_data <- data.frame(x=Xmean[,c], y=Ymean[,c])
      rdmc_plot <- rdmc_plot + geom_point(data=plot_data, aes(x=.data$x,y=.data$y), col=col_bins[c], shape=pch_bins[c], na.rm=TRUE)
    }
  }
  if (!is.null(ci)){
    for (c in 1:cnum){
      ci_data <- data.frame(x=Xmean[,c], ymin=CI_l[,c], ymax=CI_r[,c])
      if (shade) {
        ci_data$side <- ci_data$x >= clist[c]
        rdmc_plot <- rdmc_plot + geom_ribbon(data=ci_data,
          aes(x=.data$x, ymin=.data$ymin, ymax=.data$ymax, group=.data$side),
          fill=col_bins[c], alpha=.2, na.rm=TRUE)
      } else {
        rdmc_plot <- rdmc_plot + geom_errorbar(data=ci_data,
          aes(x=.data$x, ymin=.data$ymin, ymax=.data$ymax), col=col_bins[c], na.rm=TRUE)
      }
    }
  }
  if (nopoly==FALSE){
    for (c in 1:cnum){
      poly_l <- data.frame(x=X0[,c], y=Yhat0[,c])
      poly_r <- data.frame(x=X1[,c], y=Yhat1[,c])
      rdmc_plot <- rdmc_plot + geom_line(data=poly_l, aes(x=.data$x,y=.data$y), col=col_poly[c], linetype=lty_poly[c], na.rm=TRUE) +
        geom_line(data=poly_r, aes(x=.data$x,y=.data$y), col=col_poly[c], linetype=lty_poly[c], na.rm=TRUE)
    }
  }
  if (noxline==FALSE){
    for (c in 1:cnum){
      rdmc_plot <- rdmc_plot + geom_vline(xintercept=clist[c],col=col_xline[c],linetype=lty_xline[c])
    }
  }

  if (nodraw==FALSE){
    print(rdmc_plot)
  }

  if (count_fail>0){
    warning("rdplot() could not run in one or more cutoffs.")
  }

  #################################################################
  # Return values
  #################################################################

  if (is.null(ci)){
    output <- list(clist = clist,
                  cnum = cnum,
                  X0 = X0,
                  X1 = X1,
                  Yhat0 = Yhat0,
                  Yhat1 = Yhat1,
                  Xmean = Xmean,
                  Ymean = Ymean,
                  rdmc_plot = rdmc_plot,
                  cfail = Cfail)
  }  else {
    output <- list(clist = clist,
                  cnum = cnum,
                  X0 = X0,
                  X1 = X1,
                  Yhat0 = Yhat0,
                  Yhat1 = Yhat1,
                  Xmean = Xmean,
                  Ymean = Ymean,
                  rdmc_plot = rdmc_plot,
                  CI_l = CI_l,
                  CI_r = CI_r,
                  cfail = Cfail)
  }


  return(output)
}
