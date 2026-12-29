###################################################################
# rdmc: point estimation and robust bias-corrected inference for multi-cutoff designs
# !version 2.1.0 29-Dec-2026
# Authors: Matias Cattaneo, Rocio Titiunik, Gonzalo Vazquez-Bare
###################################################################

#' Point estimation and robust bias-corrected inference for multi-cutoff designs
#'
#' \code{rdmc()} implements point estimation and robust bias-corrected inference
#' for Regression Discontinuity (RD) designs with multiple cutoffs.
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
#' @param fuzzy specifies a fuzzy design. See \code{rdrobust()} for details.
#' @param derivvec vector of cutoff-specific order of derivatives. See
#'   \code{rdrobust()} for details.
#' @param pooled_opt named options for the pooled \code{rdrobust()} call, supplied as a string
#'   of literals such as \code{"h=20, level=99"} or a named list. The pooled
#'   fit inherits \code{level} and \code{cluster} unless overridden. Use a
#'   list for computed values and supply observation vectors before applying
#'   \code{subset}.
#' @param verbose displays the output from \code{rdrobust} for estimating the
#'   pooled estimand.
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
#' @param covs_mat matrix of covariates. See \code{rdrobust()}
#'   for details.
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
#' @param cluster cluster ID variable for cutoff-specific and pooled fits. Weighted
#'   standard errors assume independent cutoff estimates. A warning is issued
#'   when clusters span cutoffs. Use \code{pooled_opt = list(cluster = NULL)}
#'   for an unclustered pooled fit.
#' @param ginv.tolvec vector of cutoff-specific tolerances for generalized
#'   inverse calculations. See \code{rdrobust()} for details.
#' @param sharpbwvec vector indicating whether fuzzy RD bandwidth selection
#'   uses the sharp RD model at each cutoff. See \code{rdrobust()} for details.
#' @param level confidence level for confidence intervals. See \code{rdrobust()}
#'   for details.
#' @param plot plots cutoff-specific estimates and weights.
#' @param conventional reports conventional, instead of robust-bias corrected,
#'   p-values and confidence intervals.
#' @param subset optional subset of observations to use.
#' @param data optional data frame for resolving string variable names.
#'
#'
#' @return
#' \item{tau}{pooled estimate}
#' \item{se.rb}{robust bias corrected standard error for pooled estimate}
#' \item{pv.rb}{robust bias corrected p-value for pooled estimate}
#' \item{ci.rb.l}{left limit of robust bias corrected CI for pooled estimate}
#' \item{ci.rb.r}{right limit of robust bias corrected CI for pooled estimate}
#' \item{hl}{bandwidth to the left of the cutoff for pooled estimate}
#' \item{hr}{bandwidth to the right of the cutoff for pooled estimate}
#' \item{Nhl}{sample size within bandwidth to the left of the cutoff for pooled estimate}
#' \item{Nhr}{sample size within bandwidth to the right of the cutoff for pooled estimate}
#' \item{B}{vector of bias-corrected estimates}
#' \item{V}{vector of robust variances of the estimates}
#' \item{Coefs}{vector of conventional estimates}
#' \item{W}{vector of weights for each cutoff-specific estimate}
#' \item{Nh}{vector of sample sizes within bandwidth}
#' \item{CI}{robust bias-corrected confidence intervals}
#' \item{H}{matrix of bandwidths}
#' \item{Pv}{vector of robust p-values}
#' \item{V_cl}{conventional variances}
#' \item{CI_cl}{conventional confidence intervals}
#' \item{Pv_cl}{conventional p-values}
#' \item{Bbw}{bias bandwidths to the left and right of each cutoff}
#' \item{rdrobust.results}{results from rdrobust for pooled estimate}
#' \item{cfail}{Cutoffs where rdrobust() encountered problems}
#'
#'
#' @examples
#' # Toy dataset
#' X <- runif(1000,0,100)
#' C <- c(rep(33,500),rep(66,500))
#' Y <- (1 + X + (X>=C))*(C==33)+(.5 + .5*X + .8*(X>=C))*(C==66) + rnorm(1000)
#' # rdmc with standard syntax
#' tmp <- rdmc(Y,X,C)
#'
#'
#' @export

rdmc <- function(Y,X,C,fuzzy=NULL,derivvec=NULL,pooled_opt=NULL,verbose=FALSE,
                pvec=NULL,qvec=NULL,hmat=NULL,bmat=NULL,rhovec=NULL,
                covs_mat=NULL,covs_list=NULL,covs_dropvec=NULL,kernelvec=NULL,weightsvec=NULL,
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
    if (is.character(C) && length(C)==1) C <- data[[C]]
    if (!is.null(fuzzy) && is.character(fuzzy) && length(fuzzy)==1) fuzzy <- data[[fuzzy]]
    if (!is.null(cluster) && is.character(cluster) && length(cluster)==1) cluster <- data[[cluster]]
    if (!is.null(covs_mat) && is.character(covs_mat)) covs_mat <- data[,covs_mat,drop=FALSE]
  }

  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 100)
    stop("level must be between 0 and 100")
  n.orig <- length(Y)
  inputs <- list(X, C, fuzzy, cluster, covs_mat)
  if (any(vapply(inputs, function(x) !is.null(x) && NROW(x) != n.orig, logical(1))))
    stop("Observation vectors must have one value per observation")
  if (!is.null(subset)){
    Y <- Y[subset]
    X <- X[subset]
    C <- C[subset]
    if (!is.null(fuzzy) && length(fuzzy)==n.orig) fuzzy <- fuzzy[subset]
    if (!is.null(cluster) && length(cluster)==n.orig) cluster <- cluster[subset]
    if (!is.null(covs_mat) && nrow(as.matrix(covs_mat))==n.orig) covs_mat <- as.matrix(covs_mat)[subset,,drop=FALSE]
  }

  if (!is.numeric(C)){stop('C has to be numeric')}
  if (!any(is.finite(C))) stop("No nonmissing cutoffs")
  if (max(C,na.rm=TRUE)>=max(X,na.rm=TRUE) | min(C,na.rm=TRUE)<=min(X,na.rm=TRUE)){stop('cutoff variable outside range of running variable')}

  clist <- sort(unique(C))
  cnum <- length(clist)
  weightsvec <- .rd_weights(weightsvec, data, parent.frame(), subset, n.orig, cnum)

  Xc <- X - C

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

  B <- matrix(NA,nrow=1,ncol=cnum+2)
  V <- matrix(NA,nrow=1,ncol=cnum+2)
  V_cl <- matrix(NA,nrow=1,ncol=cnum+2)
  Coefs <- matrix(NA,nrow=1,ncol=cnum+2)
  Nh <- matrix(NA,nrow=2,ncol=cnum+2)
  CI <- matrix(NA,nrow=2,ncol=cnum+2)
  CI_cl <- matrix(NA,nrow=2,ncol=cnum+2)
  Pv <- matrix(NA,nrow=1,ncol=cnum+2)
  Pv_cl <- matrix(NA,nrow=1,ncol=cnum+2)
  H <- matrix(NA,nrow=2,ncol=cnum+2)
  Bbw <- matrix(NA,nrow=2,ncol=cnum+2)
  W <- matrix(NA,nrow=1,ncol=cnum)
  Cfail <- numeric()

  #################################################################
  # Calculate pooled estimate
  #################################################################

  pooled <- .rd_pooled(pooled_opt, level, cluster, data, subset, n.orig)
  rdr <- do.call(rdrobust::rdrobust, c(list(Y, Xc, fuzzy=fuzzy), pooled))

  hl <- rdr$bws[1,1]
  hr <- rdr$bws[1,2]
  Nhl <- rdr$N_h[1]
  Nhr <- rdr$N_h[2]

  B[1,cnum+2] <- rdr$Estimate[2]
  V[1,cnum+2] <- rdr$se[3]^2
  Coefs[1,cnum+2] <- rdr$Estimate[1]
  V_cl[1,cnum+2] <- rdr$se[1]^2
  CI[,cnum+2] <- rdr$ci[3,]
  CI_cl[,cnum+2] <- rdr$ci[1,]
  H[,cnum+2] <- rdr$bws[1,]
  Bbw[,cnum+2] <- rdr$bws[2,]
  Nh[,cnum+2] <- rdr$N_h
  Pv[1,cnum+2] <- rdr$pv[3]
  Pv_cl[1,cnum+2] <- rdr$pv[1]

  #################################################################
  # Calculate cutoff-specific estimates and weights
  #################################################################

  count <- 1
  count_fail <- 0
  for (c in clist){

    use <- which(C == c)
    yc <- Y[use]
    xc <- Xc[use]
    if (!is.null(fuzzy)){
      fuzzyc <- fuzzy[use]
    } else {
      fuzzyc <- NULL
    }
    if (!is.null(cluster)){
      cc <- cluster[use]
    } else {
      cc <- NULL
    }

    weightsc <- if (!is.null(weightsvec)) weightsvec[use,count]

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

    rdr.tmp <- try(rdrobust::rdrobust(yc,xc,
                                      fuzzy=fuzzyc,
                                      deriv=derivvec[count],
                                      p=pvec[count],
                                      q=qvec[count],
                                      h=hmat[count,],
                                      b=bmat[count,],
                                      rho=rhovec[count],
                                      covs=covs_aux,
                                      covs_drop=covs_dropvec[count],
                                      ginv.tol=ginv.tolvec[count],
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
                                      level=level),
                   silent=TRUE)

    if (!inherits(rdr.tmp,'try-error')){
      B[1,count] <- rdr.tmp$Estimate[2]
      V[1,count] <- rdr.tmp$se[3]^2
      Coefs[1,count] <- rdr.tmp$Estimate[1]
      V_cl[1,count] <- rdr.tmp$se[1]^2
      CI[,count] <- rdr.tmp$ci[3,]
      CI_cl[,count] <- rdr.tmp$ci[1,]
      H[,count] <- rdr.tmp$bws[1,]
      Bbw[,count] <- rdr.tmp$bws[2,]
      Nh[,count] <- rdr.tmp$N_h
      Pv[1,count] <- rdr.tmp$pv[3]
      Pv_cl[1,count] <- rdr.tmp$pv[1]
    } else{
      Cfail <- c(Cfail,c)
      count_fail <- count_fail + 1
    }

    count <- count + 1

  }

  # Weights

  sizes <- Nh[,seq_len(cnum),drop=FALSE]
  totals <- colSums(sizes, na.rm=TRUE)
  valid <- which(totals > 0)
  if (!length(valid)) stop("rdrobust failed at every cutoff: ", as.character(rdr.tmp))
  W[1,] <- totals/sum(totals)
  if (!is.null(cluster)) {
    keep <- !is.na(cluster) & C %in% clist[valid]
    membership <- unique(data.frame(id=cluster[keep], cutoff=C[keep]))
    if (anyDuplicated(membership$id))
      warning("Clusters span cutoffs. Weighted standard errors assume independent cutoff estimates.")
  }

  w <- W[1,valid]
  B[1,cnum+1] <- sum(B[1,valid]*w)
  V[1,cnum+1] <- sum(V[1,valid]*w^2)
  Coefs[1,cnum+1] <- sum(Coefs[1,valid]*w)
  V_cl[1,cnum+1] <- sum(V_cl[1,valid]*w^2)
  Nh[,cnum+1] <- rowSums(sizes[,valid,drop=FALSE])

  CI[1,cnum+1] <- B[1,cnum+1]-sqrt(V[1,cnum+1])*qnorm(1-(1-level/100)/2)
  CI[2,cnum+1] <- B[1,cnum+1]+sqrt(V[1,cnum+1])*qnorm(1-(1-level/100)/2)
  Pv[1,cnum+1] <- 2*pnorm(-abs(B[1,cnum+1]/sqrt(V[1,cnum+1])))

  CI_cl[1,cnum+1] <- Coefs[1,cnum+1]-sqrt(V_cl[1,cnum+1])*qnorm(1-(1-level/100)/2)
  CI_cl[2,cnum+1] <- Coefs[1,cnum+1]+sqrt(V_cl[1,cnum+1])*qnorm(1-(1-level/100)/2)
  Pv_cl[1,cnum+1] <- 2*pnorm(-abs(Coefs[1,cnum+1]/sqrt(V_cl[1,cnum+1])))

  #################################################################
  # Display results
  #################################################################

  if (verbose==TRUE){
    print(summary(rdr))
    cat('\n')
  }

  if (conventional==FALSE){
    cat('\n')
    cat('Cutoff-specific RD estimation with robust bias-corrected inference'); cat('\n')
    cat(paste0(rep('=',80),collapse='')); cat('\n')
    cat(format('Cutoff',             width=11))
    cat(format('Coef.',              width=8))
    cat(format('P-value',            width=16))
    cat(format(paste0(level,'% CI'), width=16))
    cat(format('hl',                 width=9))
    cat(format('hr',                 width=9))
    cat(format('Nh',                 width=5))
    cat(format('Weight',             width=5))
    cat('\n')
    cat(paste0(rep('=',80),collapse=''))
    cat('\n')

    for (k in 1:cnum){
      cat(format(sprintf('%4.3f',clist[k]),        width=11))
      cat(format(sprintf('%7.3f',Coefs[k]),        width=9))
      cat(format(sprintf('%1.3f',Pv[k]),           width=9))
      cat(format(sprintf('%4.3f',CI[1,k]),         width=10))
      cat(format(sprintf('%4.3f',CI[2,k]),         width=10))
      cat(format(sprintf('%4.3f',H[1,k]),          width=9))
      cat(format(sprintf('%4.3f',H[2,k]),          width=9))
      cat(format(sprintf('%4.0f',Nh[1,k]+Nh[2,k]), width=8))
      cat(format(sprintf('%1.3f',W[k]),            width=5))
      cat('\n')
    }
    cat(paste0(rep('-',80),collapse='')); cat('\n')

    cat(format('Weighted',                                 width=11))
    cat(format(sprintf('%7.3f',Coefs[1,cnum+1]),           width=9))
    cat(format(sprintf('%1.3f',Pv[1,cnum+1]),              width=9))
    cat(format(sprintf('%4.3f',CI[1,cnum+1]),              width=10))
    cat(format(sprintf('%4.3f',CI[2,cnum+1]),              width=13))
    cat(format('  .',                                      width=9))
    cat(format('  .',                                      width=6))
    cat(format(sprintf('%4.0f',Nh[1,cnum+1]+Nh[2,cnum+1]), width=11))
    cat(format(' .',                                       width=5))
    cat('\n')

    cat(format('Pooled',                                   width=11))
    cat(format(sprintf('%7.3f',Coefs[1,cnum+2]),           width=9))
    cat(format(sprintf('%1.3f',Pv[cnum+2]),                width=9))
    cat(format(sprintf('%4.3f',CI[1,cnum+2]),              width=10))
    cat(format(sprintf('%4.3f',CI[2,cnum+2]),              width=10))
    cat(format(sprintf('%4.3f',H[1,cnum+2]),               width=9))
    cat(format(sprintf('%4.3f',H[2,cnum+2]),               width=9))
    cat(format(sprintf('%4.0f',Nh[1,cnum+2]+Nh[2,cnum+2]), width=11))
    cat(format(' .',                                       width=5))
    cat('\n')
    cat(paste0(rep('=',80),collapse='')); cat('\n')
  } else{
    cat('\n')
    cat('Cutoff-specific RD estimation with conventional inference'); cat('\n')
    cat(paste0(rep('=',80),collapse='')); cat('\n')
    cat(format('Cutoff',  width=11))
    cat(format('Coef.',   width=8))
    cat(format('P-value', width=16))
    cat(format(paste0(level, '% CI'), width=16))
    cat(format('hl',      width=9))
    cat(format('hr',      width=9))
    cat(format('Nh',      width=5))
    cat(format('Weight',  width=5))
    cat('\n')
    cat(paste0(rep('=',80),collapse=''))
    cat('\n')

    for (k in 1:cnum){
      cat(format(sprintf('%4.3f',clist[k]),        width=11))
      cat(format(sprintf('%7.3f',Coefs[k]),        width=9))
      cat(format(sprintf('%1.3f',Pv_cl[k]),        width=9))
      cat(format(sprintf('%4.3f',CI_cl[1,k]),      width=10))
      cat(format(sprintf('%4.3f',CI_cl[2,k]),      width=10))
      cat(format(sprintf('%4.3f',H[1,k]),          width=9))
      cat(format(sprintf('%4.3f',H[2,k]),          width=9))
      cat(format(sprintf('%4.0f',Nh[1,k]+Nh[2,k]), width=8))
      cat(format(sprintf('%1.3f',W[k]),            width=5))
      cat('\n')
    }
    cat(paste0(rep('-',80),collapse='')); cat('\n')

    cat(format('Weighted',                                 width=11))
    cat(format(sprintf('%7.3f',Coefs[1,cnum+1]),           width=9))
    cat(format(sprintf('%1.3f',Pv_cl[1,cnum+1]),           width=9))
    cat(format(sprintf('%4.3f',CI_cl[1,cnum+1]),           width=10))
    cat(format(sprintf('%4.3f',CI_cl[2,cnum+1]),           width=13))
    cat(format('  .',                                      width=9))
    cat(format('  .',                                      width=6))
    cat(format(sprintf('%4.0f',Nh[1,cnum+1]+Nh[2,cnum+1]), width=11))
    cat(format(' .',                                       width=5))
    cat('\n')

    cat(format('Pooled',                                   width=11))
    cat(format(sprintf('%7.3f',Coefs[cnum+2]),             width=9))
    cat(format(sprintf('%1.3f',Pv_cl[cnum+2]),             width=9))
    cat(format(sprintf('%4.3f',CI_cl[1,cnum+2]),           width=10))
    cat(format(sprintf('%4.3f',CI_cl[2,cnum+2]),           width=10))
    cat(format(sprintf('%4.3f',H[1,cnum+2]),               width=9))
    cat(format(sprintf('%4.3f',H[2,cnum+2]),               width=9))
    cat(format(sprintf('%4.0f',Nh[1,cnum+2]+Nh[2,cnum+2]), width=11))
    cat(format(' .',                                       width=5))
    cat('\n')
    cat(paste0(rep('=',80),collapse='')); cat('\n')
  }

  if (pooled$level != level) cat("Pooled CI uses ", pooled$level, "%.\n", sep="")
  if (count_fail>0){
    warning("rdrobust() could not run in one or more cutoffs.")
  }

  #################################################################
  # Plots
  #################################################################

  if (plot==TRUE){

    intervals <- if (conventional) CI_cl else CI
    ylim <- range(c(0, intervals, Coefs), finite=TRUE)
    xlim <- range(clist)
    if (cnum == 1L) xlim <- xlim + c(-.5,.5)
    old.par <- par(c("mfrow","mar","cex","mex"))
    par(mfrow=c(1,2))
    on.exit(par(old.par), add=TRUE)

    plot(NA,ylim=ylim,xlim=xlim,ylab='Treatment effect',xlab='Cutoff')

    for (j in c(cnum+2,cnum+1)) {
      polygon(x=xlim[c(1,1,2,2)], y=intervals[c(1,2,2,1),j], border=NA,
              col=if (j == cnum+2) 'gray87' else rgb(139/255,0,0,0.2))
    }
    points(clist,Coefs[1:cnum],col='darkblue',pch=16)
    arrows(clist,intervals[1,1:cnum],clist,intervals[2,1:cnum],length=0.05,angle=90,code=3)

    abline(h=Coefs[1,cnum+2],col='gray34')
    abline(h=Coefs[1,cnum+1],col='darkred')
    abline(h=0,lty='dotted')

    legend('bottomright',legend=c('Estimates','Weighted estimate','Pooled estimate'),pch=c(16,NA,NA),lty=c(NA,1,1),
           col=c('darkblue','darkred','gray34'),bty='n',cex=0.75)

    mtext(paste0("Cutoffs and weighted estimate: ", level, "% CI. Pooled estimate: ",
                 pooled$level, "% CI."), cex=0.8)

    barplot(W,xlab='Cutoff',ylab='Weight',names.arg=clist,space=1.5)

  }

  #################################################################
  # Return values
  #################################################################

  colnames(B) <- c(1:cnum,"weighted","pooled")
  colnames(V_cl) <- colnames(B)
  colnames(V) <- c(1:cnum,"weighted","pooled")
  colnames(Coefs) <- c(1:cnum,"weighted","pooled")
  colnames(CI) <- c(1:cnum,"weighted","pooled")
  colnames(CI_cl) <- c(1:cnum,"weighted","pooled")
  colnames(Nh) <- c(1:cnum,"weighted","pooled")
  colnames(H) <- c(1:cnum,"weighted","pooled")
  colnames(Bbw) <- c(1:cnum,"weighted","pooled")
  colnames(Pv) <- c(1:cnum,"weighted","pooled")
  colnames(Pv_cl) <- c(1:cnum,"weighted","pooled")

  rownames(Nh) <- c("left","right")
  rownames(Bbw) <- c("left","right")
  rownames(H) <- c("left","right")

  output <- list(tau = rdr$Estimate[1],
                se.rb = rdr$se[3],
                pv.rb = rdr$pv[3],
                ci.rb.l = rdr$ci[3,1],
                ci.rb.r = rdr$ci[3,2],
                hl = rdr$bws[1,1],
                hr = rdr$bws[1,2],
                Nhl = rdr$N_h[1],
                Nhr = rdr$N_h[2],
                B = B,
                V = V,
                Coefs = Coefs,
                V_cl = V_cl,
                W = W,
                Nh = Nh,
                CI = CI,
                CI_cl = CI_cl,
                H = H,
                Bbw = Bbw,
                Pv = Pv,
                Pv_cl = Pv_cl,
                rdrobust.results = rdr,
                cfail = Cfail)

  return(output)

}
