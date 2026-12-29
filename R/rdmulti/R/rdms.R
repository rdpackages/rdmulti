###################################################################
# rdms: point estimation and robust bias-corrected inference for multi-score designs
# !version 2.1.0 29-Dec-2026
# Authors: Matias Cattaneo, Rocio Titiunik, Gonzalo Vazquez-Bare
###################################################################

#' Point estimation and robust bias-corrected inference for multi-score designs
#'
#' \code{rdms()} implements point estimation and robust bias-corrected inference
#' for Regression Discontinuity (RD) designs with multiple scores, including
#' cumulative-cutoff designs and designs with two running variables.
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
#' @param C vector of cutoffs.
#' @param X2 if specified, second running variable.
#' @param zvar if X2 is specified, treatment indicator.
#' @param C2 second cutoff coordinate. When \code{C} and \code{C2} name data columns,
#'   complete pairs are deduplicated in order of first appearance.
#' @param rangemat lower and upper bounds per cutoff, on the original running variable for
#'   one score or on signed distance for two scores.
#' @param xnorm normalized running variable to estimate pooled effect.
#' @param fuzzy specifies a fuzzy design. See \code{rdrobust()} for details.
#' @param derivvec vector of cutoff-specific order of derivatives. See
#'   \code{rdrobust()} for details.
#' @param pooled_opt named options for the pooled \code{rdrobust()} call, supplied as a string
#'   of literals such as \code{"h=20, level=99"} or a named list. The pooled
#'   fit inherits \code{level} and \code{cluster} unless overridden. Use a
#'   list for computed values and supply observation vectors before applying
#'   \code{subset}.
#' @param pvec vector of cutoff-specific polynomial orders. See
#'   \code{rdrobust()} for details.
#' @param qvec vector of cutoff-specific polynomial orders for bias estimation.
#'   See \code{rdrobust()} for details.
#' @param hmat matrix of cutoff-specific bandwidths. See \code{rdrobust()} for
#'   details.
#' @param bmat matrix of cutoff-specific bandwidths for bias estimation. See
#'   \code{rdrobust()} for details.
#' @param rhovec vector of cutoff-specific values of rho. See \code{rdrobust()}
#'   for details.
#' @param covs_mat matrix of covariates. See \code{rdplot()} for details.
#' @param covs_list list of covariates to be used in each cutoff.
#' @param covs_dropvec vector indicating whether collinear covariates should be
#'   dropped at each cutoff. See \code{rdrobust()} for details.
#' @param kernelvec vector of cutoff-specific kernels. See \code{rdrobust()} for
#'   details.
#' @param weightsvec variable names or numeric weights, with one column shared by all cutoffs
#'   or one per cutoff. Supply weights before applying \code{subset}.
#' @param bwselectvec vector of cutoff-specific bandwidth selection methods. See
#'   \code{rdrobust()} for details.
#' @param scaleparvec vector of cutoff-specific scale parameters. See
#'   \code{rdrobust()} for details.
#' @param scaleregulvec vector of cutoff-specific scale regularization
#'   parameters. See \code{rdrobust()} for details.
#' @param masspointsvec vector indicating how to handle repeated values at each
#'   cutoff. See \code{rdrobust()} for details.
#' @param bwcheckvec vector indicating the value of bwcheck at each cutoff. See
#'   \code{rdrobust()} for details.
#' @param bwrestrictvec vector indicating whether computed bandwidths are
#'   restricted to the range of the running variable at each cutoff. See \code{rdrobust()} for
#'   details.
#' @param stdvarsvec vector indicating whether variables are standardized at
#'   each cutoff. See \code{rdrobust()} for details.
#' @param vcevec vector of cutoff-specific variance-covariance estimation
#'   methods. See \code{rdrobust()} for details.
#' @param nnmatchvec vector of cutoff-specific nearest neighbors for variance
#'   estimation. See \code{rdrobust()} for details.
#' @param cluster cluster ID variable for cutoff-specific and pooled fits. Use
#'   \code{pooled_opt = list(cluster = NULL)} for an unclustered pooled fit.
#' @param ginv.tolvec vector of cutoff-specific tolerances for generalized
#'   inverse calculations. See \code{rdrobust()} for details.
#' @param sharpbwvec vector indicating whether fuzzy RD bandwidth selection
#'   uses the sharp RD model at each cutoff. See \code{rdrobust()} for details.
#' @param level confidence level for confidence intervals. See \code{rdrobust()}
#'   for details.
#' @param plot plots cutoff-specific and pooled estimates.
#' @param conventional reports conventional, instead of robust-bias corrected,
#'   p-values and confidence intervals.
#' @param subset optional subset of observations to use.
#' @param data optional data frame for resolving string variable names.
#'
#'
#' @return \item{B}{vector of bias-corrected coefficients}
#' \item{V}{vector of robust variances} \item{Coefs}{vector of
#' conventional coefficients} \item{Nh}{vector of sample sizes within bandwidth
#' at each cutoff} \item{CI}{bias corrected confidence intervals}
#' \item{H}{bandwidth used at each cutoff} \item{Pv}{vector of robust p-values}
#' \item{V_cl}{conventional variances}
#' \item{CI_cl}{conventional confidence intervals}
#' \item{Pv_cl}{conventional p-values}
#' \item{Bbw}{bias bandwidths to the left and right of each cutoff}
#'
#'
#' @examples
#' # Toy dataset: cumulative cutoffs
#' X <- runif(1000,0,100)
#' C <- c(33,66)
#' Y <- (1+X)*(X<C[1])+(0.8+0.8*X)*(X>=C[1]&X<C[2])+(1.2+1.2*X)*(X>=C[2]) + rnorm(1000)
#' # rdms with default options
#' tmp <- rdms(Y,X,C)
#'
#'
#' @export

rdms <- function(Y,X,C,X2=NULL,zvar=NULL,C2=NULL,rangemat=NULL,xnorm=NULL,
                 fuzzy=NULL,derivvec=NULL,pooled_opt=NULL,pvec=NULL,qvec=NULL,
                 hmat=NULL,bmat=NULL,rhovec=NULL,covs_mat=NULL,covs_list=NULL,
                 covs_dropvec=NULL,kernelvec=NULL,weightsvec=NULL,
                 bwselectvec=NULL,scaleparvec=NULL,scaleregulvec=NULL,
                 masspointsvec=NULL,bwcheckvec=NULL,bwrestrictvec=NULL,
                 stdvarsvec=NULL,vcevec=NULL,nnmatchvec=NULL,cluster=NULL,
                 ginv.tolvec=NULL,sharpbwvec=NULL,level=95,plot=FALSE,
                 conventional=FALSE,subset=NULL,data=NULL){

  #################################################################
  # Setup and error checking
  #################################################################

  if (!is.null(data)){
    if (is.character(Y) && length(Y)==1) Y <- data[[Y]]
    if (is.character(X) && length(X)==1) X <- data[[X]]
    if (is.character(C) && is.character(C2)) {
      pairs <- unique(na.omit(data[,c(C,C2),drop=FALSE]))
      C <- pairs[[1]]
      C2 <- pairs[[2]]
    } else {
      if (is.character(C) && length(C)==1) C <- unique(na.omit(data[[C]]))
      if (is.character(C2) && length(C2)==1) C2 <- unique(na.omit(data[[C2]]))
    }
    if (!is.null(X2) && is.character(X2) && length(X2)==1) X2 <- data[[X2]]
    if (!is.null(zvar) && is.character(zvar) && length(zvar)==1) zvar <- data[[zvar]]
    if (!is.null(xnorm) && is.character(xnorm) && length(xnorm)==1) xnorm <- data[[xnorm]]
    if (!is.null(fuzzy) && is.character(fuzzy) && length(fuzzy)==1) fuzzy <- data[[fuzzy]]
    if (!is.null(cluster) && is.character(cluster) && length(cluster)==1) cluster <- data[[cluster]]
    if (!is.null(covs_mat) && is.character(covs_mat)) covs_mat <- data[,covs_mat,drop=FALSE]
  }

  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 100)
    stop("level must be between 0 and 100")
  n.orig <- length(Y)
  inputs <- list(X, X2, zvar, xnorm, fuzzy, cluster, covs_mat)
  if (any(vapply(inputs, function(x) !is.null(x) && NROW(x) != n.orig, logical(1))))
    stop("Observation vectors must have one value per observation")
  if (!is.null(subset)){
    Y <- Y[subset]
    X <- X[subset]
    if (!is.null(X2) && length(X2)==n.orig) X2 <- X2[subset]
    if (!is.null(zvar) && length(zvar)==n.orig) zvar <- zvar[subset]
    if (!is.null(xnorm) && length(xnorm)==n.orig) xnorm <- xnorm[subset]
    if (!is.null(fuzzy) && length(fuzzy)==n.orig) fuzzy <- fuzzy[subset]
    if (!is.null(cluster) && length(cluster)==n.orig) cluster <- cluster[subset]
    if (!is.null(covs_mat) && nrow(as.matrix(covs_mat))==n.orig) covs_mat <- as.matrix(covs_mat)[subset,,drop=FALSE]
  }

  if (!is.null(X2) & is.null(zvar)) stop('Need to specify zvar when X2 is specified')
  if (!is.null(X2) & is.null(C2)) stop('Need to specify C2 if X2 is specified')

  if (is.null(X2) && (!is.null(C2) || !is.null(zvar))) stop("C2 and zvar require X2")
  if (!is.null(zvar) && any(!is.na(zvar) & !zvar %in% c(0,1)))
    stop("zvar must be a binary treatment indicator")
  cnum <- length(C)
  if (!cnum || any(!is.finite(C)) || any(!is.finite(C2)))
    stop("Supply at least one finite cutoff")
  if (!is.null(C2) && cnum != length(C2)) stop("Cutoff coordinates incorrectly specified")

  weightsvec <- .rd_weights(weightsvec, data, parent.frame(), subset, n.orig, cnum)
  if (is.null(rangemat)) {
    rangemat <- cbind(rep(-Inf,cnum),rep(Inf,cnum))
  } else {
    if (length(rangemat) != 2L*cnum) stop("Supply two range bounds per cutoff")
    rangemat <- .rd_sides(rangemat, cnum)
    if (anyNA(rangemat) || any(rangemat[,1] > rangemat[,2]))
      stop("rangemat needs an ordered lower and upper bound per cutoff")
  }

  hmat <- .rd_sides(hmat, cnum)
  bmat <- .rd_sides(bmat, cnum)
  derivvec <- .rd_per_cutoff(derivvec, cnum)
  pvec <- .rd_per_cutoff(pvec, cnum)
  qvec <- .rd_per_cutoff(qvec, cnum)
  rhovec <- .rd_per_cutoff(rhovec, cnum)
  bwcheckvec <- .rd_per_cutoff(bwcheckvec, cnum)
  covs_dropvec <- .rd_per_cutoff(covs_dropvec, cnum, TRUE)
  kernelvec <- .rd_per_cutoff(kernelvec, cnum, 'tri')
  bwselectvec <- .rd_per_cutoff(bwselectvec, cnum, 'mserd')
  vcevec <- .rd_per_cutoff(vcevec, cnum, 'nn')
  nnmatchvec <- .rd_per_cutoff(nnmatchvec, cnum, 3)
  scaleparvec <- .rd_per_cutoff(scaleparvec, cnum, 1)
  scaleregulvec <- .rd_per_cutoff(scaleregulvec, cnum, 1)
  masspointsvec <- .rd_per_cutoff(masspointsvec, cnum, 'adjust')
  bwrestrictvec <- .rd_per_cutoff(bwrestrictvec, cnum, TRUE)
  stdvarsvec <- .rd_per_cutoff(stdvarsvec, cnum, FALSE)
  ginv.tolvec <- .rd_per_cutoff(ginv.tolvec, cnum, 1e-20)
  sharpbwvec <- .rd_per_cutoff(sharpbwvec, cnum, FALSE)
  if (!is.null(covs_mat)){
    covs_mat <- as.matrix(covs_mat)
    if (!is.null(covs_list)){
      if (length(covs_list)!=cnum) stop('Elements in covs_list should equal number of cutoffs')
    }
  }

  B <- matrix(NA,nrow=1,ncol=cnum+1)
  V <- matrix(NA,nrow=1,ncol=cnum+1)
  Coefs <- matrix(NA,nrow=1,ncol=cnum+1)
  V_cl <- matrix(NA,nrow=1,ncol=cnum+1)
  Nh <- matrix(NA,nrow=2,ncol=cnum+1)
  CI <- matrix(NA,nrow=2,ncol=cnum+1)
  CI_cl <- matrix(NA,nrow=2,ncol=cnum+1)
  Pv <- matrix(NA,nrow=1,ncol=cnum+1)
  Pv_cl <- matrix(NA,nrow=1,ncol=cnum+1)
  H <- matrix(NA,nrow=2,ncol=cnum+1)
  Bbw <- matrix(NA,nrow=2,ncol=cnum+1)

  c.disp <- NULL

  #################################################################
  # Calculate cutoff-specific estimates
  #################################################################

  for (c in seq_len(cnum)) {
    if (is.null(X2)) {
      xc.full <- X - C[c]
      in.range <- X
      c.disp <- c(c.disp,round(C[c],2))
    } else {
      xc.full <- sqrt((X-C[c])^2+(X2-C2[c])^2)*(2*zvar-1)
      in.range <- xc.full
      c.disp <- c(c.disp,paste0('(',round(C[c],2),',',round(C2[c],2),')'))
    }
    use <- which(in.range>=rangemat[c,1] & in.range<=rangemat[c,2])
    yc <- Y[use]
    xc <- xc.full[use]

    if (!is.null(cluster)){
      cc <- cluster[use]
    } else {
      cc <- NULL
    }

    weightsc <- if (!is.null(weightsvec)) weightsvec[use,c]

    if (!is.null(covs_mat)){
      covs_mat_c <- covs_mat[use,,drop=FALSE]
      if (!is.null(covs_list)){
        covs_aux <- covs_mat_c[,covs_list[[c]],drop=FALSE]
      } else{
        covs_aux <- covs_mat_c
      }
    } else {
      covs_aux <- NULL
    }
    if (!is.null(fuzzy)){
      fuzzyc <- fuzzy[use]
    } else {
      fuzzyc <- NULL
    }

    rdr.tmp <- rdrobust::rdrobust(yc,xc,
                                 fuzzy=fuzzyc,
                                 deriv=derivvec[c],
                                 p=pvec[c],
                                 q=qvec[c],
                                 h=hmat[c,],
                                 b=bmat[c,],
                                 rho=rhovec[c],
                                 covs=covs_aux,
                                 covs_drop=covs_dropvec[c],
                                 ginv.tol=ginv.tolvec[c],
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
                                 level=level)

    B[1,c] <- rdr.tmp$Estimate[2]
    V[1,c] <- rdr.tmp$se[3]^2
    Coefs[1,c] <- rdr.tmp$Estimate[1]
    V_cl[1,c] <- rdr.tmp$se[1]^2
    CI[,c] <- rdr.tmp$ci[3,]
    CI_cl[,c] <- rdr.tmp$ci[1,]
    H[,c] <- rdr.tmp$bws[1,]
    Bbw[,c] <- rdr.tmp$bws[2,]
    Nh[,c] <- rdr.tmp$N_h
    Pv[1,c] <- rdr.tmp$pv[3]
    Pv_cl[1,c] <- rdr.tmp$pv[1]
  }

  #################################################################
  # Calculate pooled estimates
  #################################################################

  if (!is.null(xnorm)){

    pooled <- .rd_pooled(pooled_opt, level, cluster, data, subset, n.orig)
    rdr <- do.call(rdrobust::rdrobust, c(list(Y, xnorm, fuzzy=fuzzy), pooled))

    B[1,cnum+1] <- rdr$Estimate[2]
    V[1,cnum+1] <- rdr$se[3]^2
    Coefs[1,cnum+1] <- rdr$Estimate[1]
    V_cl[1,cnum+1] <- rdr$se[1]^2
    CI[,cnum+1] <- rdr$ci[3,]
    CI_cl[,cnum+1] <- rdr$ci[1,]
    H[,cnum+1] <- rdr$bws[1,]
    Bbw[,cnum+1] <- rdr$bws[2,]
    Nh[,cnum+1] <- rdr$N_h
    Pv[1,cnum+1] <- rdr$pv[3]
    Pv_cl[1,cnum+1] <- rdr$pv[1]

  }


  #################################################################
  # Display results
  #################################################################

  cat('\n')
  cat(paste0(rep('=',80),collapse='')); cat('\n')
  cat(format('Cutoff',             width=17))
  cat(format('Coef.',              width=9))
  cat(format('P-value',            width=17))
  cat(format(paste0(level,'% CI'), width=16))
  cat(format('hl',                 width=9))
  cat(format('hr',                 width=10))
  cat(format('Nh',                 width=10)); cat('\n')
  cat(paste0(rep('=',80),collapse='')); cat('\n')

  if(conventional==FALSE){
    for (k in 1:cnum){
      if (is.null(C2)){
        cat(format(sprintf('%4.2f',c.disp[k]),       width=17))
      } else {
        cat(paste0('(',format(sprintf('%4.2f',C[k])),',',format(sprintf('%4.2f',C2[k])),format(')',width=5)))
      }
      cat(format(sprintf('%7.3f',Coefs[k]),        width=10))
      cat(format(sprintf('%1.3f',Pv[k]),           width=10))
      cat(format(sprintf('%4.3f',CI[1,k]),         width=10))
      cat(format(sprintf('%4.3f',CI[2,k]),         width=10))
      cat(format(sprintf('%4.3f',H[1,k]),          width=9))
      cat(format(sprintf('%4.3f',H[2,k]),          width=10))
      cat(format(sprintf('%4.0f',Nh[1,k]+Nh[2,k]), width=10))
      cat('\n')
    }

    if (!is.null(xnorm)){
      cat(paste0(rep('-',80),collapse='')); cat('\n')
      cat(format('Pooled',                                   width=17))
      cat(format(sprintf('%7.3f',Coefs[cnum+1]),             width=10))
      cat(format(sprintf('%1.3f',Pv[cnum+1]),                width=10))
      cat(format(sprintf('%4.3f',CI[1,cnum+1]),              width=10))
      cat(format(sprintf('%4.3f',CI[2,cnum+1]),              width=10))
      cat(format(sprintf('%4.3f',H[1,cnum+1]),               width=9))
      cat(format(sprintf('%4.3f',H[2,cnum+1]),               width=10))
      cat(format(sprintf('%4.0f',Nh[1,cnum+1]+Nh[2,cnum+1]), width=10))

      cat('\n')
    }
  } else{
    for (k in 1:cnum){
      if (is.null(C2)){
        cat(format(sprintf('%4.2f',c.disp[k]),       width=17))
      } else {
        cat(paste0('(',format(sprintf('%4.2f',C[k])),',',format(sprintf('%4.2f',C2[k])),format(')',width=5)))
      }
      cat(format(sprintf('%7.3f',Coefs[k]),        width=10))
      cat(format(sprintf('%1.3f',Pv_cl[k]),        width=10))
      cat(format(sprintf('%4.3f',CI_cl[1,k]),      width=10))
      cat(format(sprintf('%4.3f',CI_cl[2,k]),      width=10))
      cat(format(sprintf('%4.3f',H[1,k]),          width=9))
      cat(format(sprintf('%4.3f',H[2,k]),          width=10))
      cat(format(sprintf('%4.0f',Nh[1,k]+Nh[2,k]), width=10))
      cat('\n')
    }

    if (!is.null(xnorm)){
      cat(paste0(rep('-',80),collapse='')); cat('\n')
      cat(format('Pooled',                                   width=17))
      cat(format(sprintf('%7.3f',Coefs[cnum+1]),             width=10))
      cat(format(sprintf('%1.3f',Pv_cl[cnum+1]),             width=10))
      cat(format(sprintf('%4.3f',CI_cl[1,cnum+1]),           width=10))
      cat(format(sprintf('%4.3f',CI_cl[2,cnum+1]),           width=10))
      cat(format(sprintf('%4.3f',H[1,cnum+1]),               width=9))
      cat(format(sprintf('%4.3f',H[2,cnum+1]),               width=10))
      cat(format(sprintf('%4.0f',Nh[1,cnum+1]+Nh[2,cnum+1]), width=10))

      cat('\n')
    }
  }

  cat(paste0(rep('=',80),collapse='')); cat('\n')


  #################################################################
  # Return values
  #################################################################

  if (!is.null(xnorm) && pooled$level != level)
    cat("Pooled CI uses ", pooled$level, "%.\n", sep="")
  if (plot) {
    intervals <- if (conventional) CI_cl else CI
    x <- seq_len(cnum)
    plot(x, Coefs[1,x], ylim=range(c(0,intervals,Coefs),finite=TRUE),
         xaxt="n", type="n", xlab="Cutoff", ylab="Treatment effect")
    graphics::axis(1, at=x, labels=c.disp)
    if (!is.null(xnorm)) {
      bounds <- par("usr")[1:2]
      polygon(bounds[c(1,1,2,2)], intervals[c(1,2,2,1),cnum+1], col="gray87", border=NA)
      abline(h=Coefs[1,cnum+1],col="gray34")
    }
    points(x, Coefs[1,x], col="darkblue", pch=16)
    arrows(x,intervals[1,x],x,intervals[2,x],length=0.05,angle=90,code=3)
    mtext(paste0("Cutoffs: ", level, "% CI.",
                 if (!is.null(xnorm)) paste0(" Pooled estimate: ", pooled$level, "% CI.")))
  }

  colnames(B) <- c(1:cnum,"pooled")
  colnames(V_cl) <- colnames(B)
  colnames(V) <- c(1:cnum,"pooled")
  colnames(Coefs) <- c(1:cnum,"pooled")
  colnames(CI_cl) <- colnames(Pv_cl) <- colnames(Bbw) <- colnames(B)
  colnames(CI) <- c(1:cnum,"pooled")
  colnames(Nh) <- c(1:cnum,"pooled")
  colnames(H) <- c(1:cnum,"pooled")
  colnames(Pv) <- c(1:cnum,"pooled")

  rownames(Nh) <- c("left","right")
  rownames(Bbw) <- c("left","right")
  rownames(H) <- c("left","right")

  output <- list(B = B,
                V = V,
                Coefs = Coefs,
                V_cl = V_cl,
                Nh = Nh,
                CI = CI,
                CI_cl = CI_cl,
                H = H,
                Bbw = Bbw,
                Pv = Pv,
                Pv_cl = Pv_cl)

  return(output)

}
