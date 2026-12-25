#' Functional principal component analysis with fast covariance estimation
#'
#' A fast implementation of the sandwich smoother (Xiao et al., 2013)
#' for covariance matrix smoothing. Pooled generalized cross validation
#' at the data level is used for selecting the smoothing parameter.
#' @param Y a numeric matrix of functions observed on a common grid, one
#' function per row. Missing values (\code{NA}) are allowed and are imputed,
#' see Details.
#' @param ydata not supported: \code{fpca.face} only handles functions
#' observed on a common grid, and supplying \code{ydata} is an error. The
#' argument is kept so that the \code{fpca.*} functions share one interface.
#' For sparse or irregularly observed functions use \code{\link{fpca.sc}}, or
#' \code{face::face.sparse} in the \pkg{face} package.
#' @param Y.pred if desired, a matrix of functions to be approximated using
#' the FPC decomposition. It must be observed on the same grid as \code{Y} and
#' must not contain missing values.
#' @param argvals numeric vector of length \code{ncol(Y)}; the grid on which
#' the functions are observed. Defaults to the midpoints of \code{ncol(Y)}
#' intervals of equal length in \eqn{[0, 1]}. See Details for the (limited)
#' role it plays.
#' @param pve proportion of variance explained: used to choose the number of
#' principal components.
#' @param var logical; should the error variance and an estimate of the
#' covariance of the fitted curves be returned? See Details.
#' @param simul logical; if \code{TRUE} curves will we simulated using
#' Monte Carlo to obtain an estimate of the \code{sim.alpha} quantile at each
#' \code{argval}; ignored if \code{var == FALSE}
#' @param sim.alpha numeric; if \code{simul==TRUE}, quantile to estimate at
#' each \code{argval}; ignored if \code{var == FALSE}
#' @param npc number of principal components to return. If \code{NULL} (the
#' default), the number is chosen by \code{pve}.
#' @param center logical; center \code{Y} by subtracting a smooth estimate of
#' the mean function? Defaults to \code{TRUE}
#' @param p integer; the degree of B-splines functions to use
#' @param m integer; the order of difference penalty to use
#' @param knots either the number of equally wide knot intervals spanning the
#' range of \code{argvals} (giving \code{knots + p} basis functions), or the
#' complete vector of knots, including the \code{p} outer knots needed on
#' each side; defaults to 35. \code{knots + p} must be smaller than
#' \code{ncol(Y)}.
#' @param lambda smoothing parameter; if not specified smoothing parameter is
#' chosen by generalized cross validation, using a grid search or
#' \code{\link[stats]{optim}} (see \code{search.grid})
#' @param alpha numeric; tuning parameter for GCV; see parameter \code{gamma}
#' in \code{\link[mgcv]{gam}}
## @param maxiter how many iterations of the power algorithm to perform at
## most (defaults to 15)
## @param tol convergence tolerance for power algorithm (defaults to 1e-4)
## @param diffpen difference penalty order controlling the desired smoothness
## of the right singular vectors, defaults to 3 (i.e., deviations from local
## quadratic polynomials).
## @param gridsearch use \code{\link[stats]{optimize}} or a grid search to
## find GCV-optimal smoothing parameters? defaults to \code{TRUE}.
## @param alphagrid grid of smoothing parameter values for grid search
## @param lower.alpha lower limit for for smoothing parameter if
## \code{!gridsearch}
## @param upper.alpha upper limit for smoothing parameter if
## \code{!gridsearch}
## @param verbose generate graphical summary of progress and diagnostic
## messages?  defaults to \code{FALSE}
## @param score.method character; method to use to estimate scores; one of
## \code{"blup"} or \code{"int"} (default)
#' @param search.grid logical; should a grid search be used to find \code{lambda}?
#'  Otherwise, \code{\link[stats]{optim}} is used
#' @param search.length integer; length of grid to use for grid search for
#' \code{lambda}; ignored if \code{search.grid} is \code{FALSE}
#' @param method method to use; see \code{\link[stats]{optim}}
#' @param lower see \code{\link[stats]{optim}}
#' @param upper see \code{\link[stats]{optim}}
#' @param control see \code{\link[stats]{optim}}
#' @param periodicity Option for a periodic spline basis. Defaults to FALSE.
#' @details
#' \strong{Data.} \code{Y} is an \eqn{I \times J} matrix whose \eqn{i}th row
#' holds the function \eqn{Y_i(t_j) = \mu(t_j) + X_i(t_j) + \epsilon_{ij}}{Y_i(t_j) = mu(t_j) + X_i(t_j) + e_ij}
#' evaluated on the grid \code{argvals}, with i.i.d. errors of variance
#' \eqn{\sigma^2}{sigma^2}. Sparse or irregularly observed functions in the
#' \code{ydata} format of \code{\link{fpca.sc}} are not handled.
#'
#' \strong{What is estimated.} If \code{center = TRUE} the mean function is
#' estimated by a smoothing spline (\code{\link[stats]{smooth.spline}}) through
#' the column means of \code{Y} and subtracted. The sample covariance matrix
#' of the centered data is then smoothed with the sandwich smoother of Xiao et
#' al. (2013, 2016), i.e. it is replaced by \eqn{S \hat K S}{S K S}, where \eqn{S} is
#' the smoother matrix of a penalized B-spline (P-spline) fit along the grid.
#' The smoothed covariance is never formed explicitly: all computations
#' are done on the \code{knots + p} spline coefficients, which is what makes
#' the method fast for large \eqn{J}. \code{efunctions} and \code{evalues}
#' are the leading eigenvectors and eigenvalues of that smoothed covariance
#' matrix.
#'
#' \strong{Smoothing.} \code{knots} and \code{p} define the B-spline basis,
#' \code{m} is the order of the difference penalty on its coefficients, and
#' \code{lambda} is the single smoothing parameter. If \code{lambda} is
#' \code{NULL} it minimizes the pooled generalized cross validation criterion
#' of Xiao et al. (2016), either over the grid
#' \code{exp(seq(lower, upper, length = search.length))} (\code{search.grid =
#' TRUE}, the default) or with \code{\link[stats]{optim}} started at
#' \code{lambda = 1}. \code{alpha} inflates the effective degrees of freedom
#' in that criterion; values above 1 give smoother estimates.
#'
#' \strong{Number of components.} With \code{npc = NULL}, the smallest number
#' of components whose eigenvalues add up to more than the proportion
#' \code{pve} of the sum of all positive eigenvalues of the smoothed
#' covariance is returned. A non-\code{NULL} \code{npc} overrides \code{pve}.
#'
#' \strong{Scores and fitted curves.} With the error variance
#' \eqn{\sigma^2}{sigma^2} estimated as the mean square of the centered data minus the
#' average variance of the smoothed covariance (truncated at zero), the scores
#' are the best linear unbiased predictors \eqn{\hat\xi_{ik} = \hat\lambda_k
#' / (\hat\lambda_k + \hat\sigma^2) \, \phi_k^\top (Y_i - \hat\mu)}{xi_ik =
#' lambda_k / (lambda_k + sigma^2) * phi_k' (Y_i - mu)}, where
#' \eqn{\phi_k}{phi_k} and \eqn{\hat\lambda_k}{lambda_k} are the returned
#' \code{efunctions} and \code{evalues}, and \code{Yhat} is \code{mu} plus
#' \code{scores \%*\% t(efunctions)}.
#'
#' \strong{Missing data.} Missing values in \code{Y} are first imputed curve
#' by curve with a smoothing spline (using the mean of the curve's observed
#' values outside the range of its observed points, and limited to the range of
#' its observed values), so every curve needs enough observed points for
#' \code{\link[stats]{smooth.spline}}. The imputed values are then replaced by
#' their predictions from the fitted FPCA model and the model is refitted, until
#' the smoothed data change by at most 2\% in Frobenius norm or 100 iterations
#' are reached; the smoothing parameter is kept at its value from the first
#' iteration.
#'
#' This works well for values missing at random points and for short gaps, but
#' not for long gaps: the iterations change the initial imputations only slowly
#' and stop early, so the covariance is partly estimated from arbitrary values.
#' In simulations with contiguous gaps in half of the curves, the mean squared
#' error of the fitted curves in the gaps was about 0.4 times the variance of
#' the curves for gaps of 30\% of the grid, and larger than that variance (i.e.
#' worse than imputing the mean function) for gaps of 60\%. There is a warning
#' if more than 10\% of the curves have gaps longer than 40\% of the grid, if
#' the fitted model has a variance that is more than 25\% larger than that of the
#' observed data, or if the iterations do not
#' converge. Use \code{\link{fpca.sc}} or \code{face::face.sparse} (package
#' \pkg{face}) for such data, which only use the observed values.
#'
#' \strong{Variability estimates.} If \code{var = TRUE}, \code{VarMats}
#' contains the conditional covariance of each fitted curve given its observed
#' values, \eqn{\hat\sigma^2 \Phi (\Phi_i^\top\Phi_i + \hat\sigma^2
#' \Lambda^{-1})^{-1} \Phi^\top}{sigma^2 Phi (Phi_i'Phi_i + sigma^2
#' Lambda^-1)^-1 Phi'}, with \eqn{\Lambda}{Lambda} the diagonal matrix of
#' \code{evalues} and \eqn{\Phi_i}{Phi_i} the rows of \code{efunctions} at
#' the grid points where the \eqn{i}th curve was observed, as in
#' \code{\link{fpca.sc}}. This matrix is the same for all completely observed
#' curves, and has larger variances for curves with missing values. If
#' \code{Y.pred} is given, it is the covariance for a completely observed
#' curve, since \code{Y.pred} has no missing values. \code{VarMats} treats the estimated
#' mean, eigenfunctions, eigenvalues and error variance as known, and is too
#' small if these are estimated poorly, e.g. if most values are missing.
#' If additionally \code{simul = TRUE}, \code{crit.val} holds critical values
#' for simultaneous bands of the form \code{Yhat +/- crit.val *
#' sqrt(diag.var)}, obtained from 2500 draws from that covariance.
#'
#' \strong{Scaling.} \code{argvals} is used to place the knots and to smooth
#' the mean function, but not as a quadrature grid: the columns of
#' \code{efunctions} are orthonormal \emph{vectors} (\code{crossprod(efunctions)}
#' is the identity) and \code{evalues} are eigenvalues of the \eqn{J \times J}
#' covariance \emph{matrix}, whatever the values in \code{argvals}. Other
#' FPCA functions use other conventions, see the section on scaling.
#'
#' @inheritSection fpca.sc Scaling of eigenfunctions, eigenvalues and scores
#' @return An object of class \code{fpca}, a list with components
#' \enumerate{
#' \item \code{Yhat} - If \code{Y.pred} is specified, the smooth version of
#' \code{Y.pred}.   Otherwise, if \code{Y.pred=NULL}, the smooth version of \code{Y}.
#' \item \code{Y} - the data used for the fit: \code{Y} after subtracting the
#' estimated mean function and imputing missing values (unlike
#' \code{\link{fpca.sc}}, which returns the data as supplied)
#' \item \code{scores} - matrix of scores, one row per row of \code{Yhat}
#' \item \code{mu} - estimated mean function, a vector of zeros if
#' \code{center = FALSE}
#' \item \code{efunctions} - matrix of eigenvectors, one per column, scaled
#' so that \code{crossprod(efunctions)} is the identity matrix
#' \item \code{evalues} - vector of eigenvalues of the smoothed covariance
#' matrix; these are the variances of the scores before shrinkage
#' \item \code{npc} - number of principal components
#' \item \code{argvals} - the grid on which the functions were observed
#' \item \code{pve} - The proportion of variance explained by the returned number of PCs
#' }
#' if \code{var == TRUE} additional components are returned
#' \enumerate{
#' \item \code{sigma2} - estimate of the error variance
#' \item \code{VarMats} - list with the estimated covariance matrix of the
#' fitted curve for each row of \code{Y}
#' \item \code{diag.var} - matrix containing the diagonals of each matrix in
#' \code{VarMats}, one row per row of \code{Y}
#' \item \code{crit.val} - vector of estimated quantiles; only returned if
#' \code{simul == TRUE}
#' }
#' @author Luo Xiao
#' @seealso   \code{\link{fpca.sc}}  for another covariance-estimate based
#' smoothing of \code{Y}; \code{\link{fpca2s}} and \code{\link{fpca.ssvd}}
#' for two SVD-based smoothings.
#' @references Xiao, L., Li, Y., and Ruppert, D. (2013).
#' Fast bivariate \emph{P}-splines: the sandwich smoother,
#' \emph{Journal of the Royal Statistical Society: Series B}, 75(3), 577-599.
#'
#' Xiao, L., Ruppert, D., Zipunnikov, V., and Crainiceanu, C. (2016).
#' Fast covariance estimation for high-dimensional functional data.
#' \emph{Statistics and Computing}, 26, 409-421.
#' DOI: 10.1007/s11222-014-9485-x.
#' @examples
#' #### settings
#' I <- 50 # number of subjects
#' J <- 3000 # dimension of the data
#' t <- (1:J)/J # a regular grid on [0,1]
#' N <- 4 #number of eigenfunctions
#' sigma <- 2 ##standard deviation of random noises
#' lambdaTrue <- c(1,0.5,0.5^2,0.5^3) # True eigenvalues
#'
#' case = 1
#' ### True Eigenfunctions
#'
#' if(case==1) phi <- sqrt(2)*cbind(sin(2*pi*t),cos(2*pi*t),
#'                                 sin(4*pi*t),cos(4*pi*t))
#' if(case==2) phi <- cbind(rep(1,J),sqrt(3)*(2*t-1),
#'                           sqrt(5)*(6*t^2-6*t+1),
#'                          sqrt(7)*(20*t^3-30*t^2+12*t-1))
#'
#' ###################################################
#' ########     Generate Data            #############
#' ###################################################
#' xi <- matrix(rnorm(I*N),I,N);
#' xi <- xi %*% diag(sqrt(lambdaTrue))
#' X <- xi %*% t(phi); # of size I by J
#' Y <- X + sigma*matrix(rnorm(I*J),I,J)
#'
#' results <- fpca.face(Y,center = TRUE, argvals=t,knots=100,pve=0.99)
#'
#' # calculate percent variance explained by each PC: results$pve is the
#' # proportion explained by all returned PCs together
#'  evalues = results$evalues
#'  pve_vec = 100 * results$pve * evalues/sum(evalues)
#'
#' ###################################################
#' ####               FACE                ########
#' ###################################################
#' Phi <- results$efunctions
#' eigenvalues <- results$evalues
#'
#' for(k in 1:N){
#'   if(Phi[,k] %*% phi[,k]< 0)
#'     Phi[,k] <- - Phi[,k]
#' }
#'
#' ### plot eigenfunctions
#' par(mfrow=c(N/2,2))
#' seq <- (1:(J/10))*10
#' for(k in 1:N){
#'   plot(t[seq],Phi[seq,k]*sqrt(J),type="l",lwd = 3,
#'        ylim = c(-2,2),col = "red",
#'        ylab = paste("Eigenfunction ",k,sep=""),
#'        xlab="t",main="FACE")
#'
#'   lines(t[seq],phi[seq,k],lwd = 2, col = "black")
#' }
#' @export
#' @importFrom stats smooth.spline optim
#' @importFrom Matrix as.matrix
#' @importFrom MASS mvrnorm
fpca.face <-
function(Y=NULL,ydata=NULL,Y.pred = NULL,argvals=NULL,pve = 0.99, npc  = NULL,
         var = FALSE, simul = FALSE, sim.alpha = 0.95,
         center=TRUE,knots=35,p=3,m=2,lambda=NULL,alpha = 1,
         search.grid=TRUE,search.length=100,
         method="L-BFGS-B", lower=-20,upper=20, control=NULL,
         periodicity = FALSE){

  ## data: Y, I by J data matrix, functions on rows
  ## argvals:  vector of J
  ## knots: to specify either the number of knots or the vectors of knots;
  ##        defaults to 35;
  ## p: the degree of B-splines;
  ## m: the order of difference penalty
  ## lambda: user-selected smoothing parameter
  ## method: see R function "optim"
  ## lower, upper, control: see R function "optim"
  #require(Matrix)
  #source("pspline.setting.R")
  if (!is.null(ydata)) {
    stop(
      "fpca.face: <ydata> (sparse or irregularly observed functions) is not ",
      "supported. Supply a matrix <Y> of functions observed on a common grid, ",
      "or use fpca.sc(ydata = ) or face::face.sparse() from the 'face' package."
    )
  }
  if (is.null(Y)) {
    stop("fpca.face: <Y>, a matrix of functions on a common grid, is required.")
  }
  stopifnot(is.matrix(Y))
  data_dim <- dim(Y)
  I <- data_dim[1] ## number of subjects
  J <- data_dim[2] ## number of obs per function

  if(is.null(argvals))  argvals <- (1:J)/J-1/2/J ## if NULL, assume equally spaced

  meanX <- rep(0,J)
  if(center) {##center the functions
    meanX <- colMeans(Y, na.rm=TRUE)
    meanX <- smooth.spline(argvals,meanX,all.knots =TRUE)$y
    Y <- t(t(Y)- meanX)
  }

  ## specify the B-spline basis: knots
  p.p <- p
  m.p <- m
  if(length(knots)==1){
    if(knots+p.p>=J) cat("Too many knots!\n")
    stopifnot(knots+p.p<J)

    K.p <- knots
    knots <- seq(-p.p,K.p+p.p,length=K.p+1+2*p.p)/K.p
    knots <- knots*(max(argvals)-min(argvals)) + min(argvals)
  }
  if(length(knots)>1) K.p <- length(knots)-2*p.p-1
  if(K.p>=J) cat("Too many knots!\n")
  stopifnot(K.p <J)
  c.p <- K.p + p.p

  ######### precalculation for smoothing #############
  List <- pspline.setting(argvals,knots,p.p,m.p, periodicity=periodicity)
  B <- List$B
  Bt <- Matrix(t(as.matrix(B)))
  s <- List$s
  Sigi.sqrt <- List$Sigi.sqrt
  U <- List$U
  A0 <- Sigi.sqrt%*%U
  MM <- function(A,s,option=1){
    if(option==2)
      return(A*(s%*%t(rep(1,dim(A)[2]))))
    if(option==1)
      return(A*(rep(1,dim(A)[1])%*%t(s)))
  }

  ######## precalculation for missing data ########
  imputation <- FALSE
  Niter.miss <- 1

  Index.miss <- is.na(Y)
  if(sum(Index.miss)>0){
    num.miss <- rowSums(is.na(Y))
    for(i in 1:I){
      if(num.miss[i]>0){
        y <- Y[i,]
        seq <- (1:J)[!is.na(y)]
        seq2 <-(1:J)[is.na(y)]
        t1 <- argvals[seq]
        t2 <- argvals[seq2]
        fit <- smooth.spline(t1,y[seq])
        temp <- predict(fit,t2,all.knots=TRUE)$y
        if(max(t2)>max(t1)) temp[t2>max(t1)] <- mean(y[seq])#y[seq[length(seq)]]
        if(min(t2)<min(t1)) temp[t2<min(t1)] <- mean(y[seq])#y[seq[1]]
        ## interpolating splines can take huge values in long gaps
        temp <- pmin(pmax(temp, min(y[seq])), max(y[seq]))
        Y[i,seq2] <- temp
      }
    }
    Y0 <- matrix(NA,c.p,I)
    imputation <- TRUE
    Niter.miss <- 100
  }
  convergence.vector <- rep(0,Niter.miss);
  iter.miss <- 1
  totalmiss <- mean(Index.miss)

  while(iter.miss <= Niter.miss&&convergence.vector[iter.miss]==0) {
    ###################################################
    ######## Transform the Data           #############
    ###################################################
    Ytilde <- as.matrix(t(A0)%*%as.matrix(Bt%*%t(Y)))
    C_diag <- rowSums(Ytilde^2)
    if(iter.miss==1) Y0 = Ytilde
    ###################################################
    ########  Select Smoothing Parameters #############
    ###################################################
    Y_square <- sum(Y^2)
    Ytilde_square <- sum(Ytilde^2)
    face_gcv <- function(x) {
      lambda <- exp(x)
      lambda_s <- (lambda*s)^2/(1 + lambda*s)^2
      gcv <- sum(C_diag*lambda_s) - Ytilde_square + Y_square
      trace <- sum(1/(1+lambda*s))
      gcv <- gcv/(1-alpha*trace/J/(1-totalmiss))^2
      return(gcv)
    }

    if(is.null(lambda)) {
      if(!search.grid){
        fit <- optim(0,face_gcv,method=method,lower=lower,upper=upper,control=control)
        if(fit$convergence>0) {
          expression <- paste("Smoothing failed! The code is:",fit$convergence)
          print(expression)
        }

        lambda <- exp(fit$par)
      } else {
        Lambda <- seq(lower,upper,length=search.length)
        Length <- length(Lambda)
        Gcv <- rep(0,Length)
        for(i in 1:Length)
          Gcv[i] <- face_gcv(Lambda[i])
        i0 <- which.min(Gcv)
        lambda <- exp(Lambda[i0])
      }
    }
    YS <- MM(Ytilde,1/(1+lambda*s),2)

    ###################################################
    ####  Eigendecomposition of Smoothed Data #########
    ###################################################
    if(c.p <= I){
      temp <- YS%*%t(YS)/I
      Eigen <- eigen(temp,symmetric=TRUE)
      A <- Eigen$vectors
      Sigma <- Eigen$values/J
    } else {
      temp <- t(YS)%*%YS/I
      Eigen <- eigen(temp,symmetric=TRUE)
      Sigma <- Eigen$values/J
      #N <- sum(Sigma>0.0000001)
      A <- YS%*%(Eigen$vectors%*%diag(1/sqrt(Eigen$values)))/sqrt(I)
    }
    if(iter.miss>1&&iter.miss< Niter.miss) {
      diff <- norm(YS-YS.temp,"F")/norm(YS,"F")
      if(diff <= 0.02)
        convergence.vector[iter.miss+1] <- 1
    }

    YS.temp <- YS
    iter.miss <- iter.miss + 1
    N <- min(I,c.p)
    d <- Sigma[1:N]
    d <- d[d>0]
    per <- cumsum(d)/sum(d)

    N <- ifelse (is.null(npc), min(which(per>pve)), min(npc, length(d)))

    #print(c(iter.miss,convergence.vector[iter.miss+1],lambda,diff))
    #########################################
    #######     Principal  Scores   #########
    ########   data imputation      #########
    #########################################

    if(imputation) {
      A.N <- A[,1:N,drop=FALSE]
      d <- Sigma[1:N]
      sigmahat2  <-  max(mean(Y[!Index.miss]^2) -sum(Sigma),0)
      Xi <- t(A.N)%*%Ytilde
      Xi <- t(as.matrix(B%*%(A0%*%((A.N%*%diag(d/(d+sigmahat2/J),N))%*%Xi))))
      Y <- Y*(1-Index.miss) + Xi*Index.miss
      if(sum(is.na(Y))>0)
        print("error")
    }
    #if(iter.miss%%10==0) print(iter.miss)
  } ## end of while loop

  if(imputation) {
    ## imputed values in long gaps are not reliable, and are used for estimating
    ## the covariance
    gaps <- apply(Index.miss, 1, function(miss) max(0, with(rle(miss), lengths[values])))
    problem <- if(mean(gaps > 0.4*J) > 0.1) {
      "more than 10% of the functions have gaps longer than 40% of the grid"
    } else if(sum(Sigma) > 1.25*mean(rowMeans(replace(Y, Index.miss, NA)^2, na.rm=TRUE))) {
      ## all curves have the same weight in both variances
      "the variance of the estimated FPCA model exceeds that of the observed data"
    } else if(iter.miss > Niter.miss) {
      paste("the imputation did not converge in", Niter.miss, "iterations")
    }
    if(!is.null(problem))
      warning("fpca.face: results are not reliable due to missing values: ", problem,
              ". fpca.sc() and face::face.sparse() are better suited for such data.",
              call. = FALSE)
  }

  ### now calculate scores
  has.pred <- !is.null(Y.pred)
  if(!has.pred) Y.pred = Y
  else {Y.pred = t(t(as.matrix(Y.pred))-meanX)}

  N <- ifelse (is.null(npc), min(which(per>pve)), npc)
  if (N>ncol(A)) {
    warning(paste0("The requested npc of ", npc,
                   " is greater than the maximum allowable value of ",
                   ncol(A), ". Using ", ncol(A), "."))
    N <- ncol(A)
  }

  npc <- N

  Ytilde <- as.matrix(t(A0)%*%(Bt%*%t(Y.pred)))
  sigmahat2 <- max(mean(Y[!Index.miss]^2) -sum(Sigma),0)
  Xi <- t(Ytilde)%*%(matrix(A[,1:N], ncol = N)/sqrt(J))
  Xi <- MM(Xi,Sigma[1:N]/(Sigma[1:N] + sigmahat2/J))

  eigenvectors = as.matrix(B%*%(A0%*% matrix(A[,1:N], ncol = N)))
  eigenvalues = Sigma[1:N]

  Yhat <- t(matrix(A[,1:N], ncol = N))%*%Ytilde
  if(N > 1){
    Yhat <- as.matrix(B %*%( A0%*%matrix(A[,1:N], ncol = N) %*% diag(eigenvalues/(eigenvalues+sigmahat2/J))%*%Yhat ) )
  }else{
    Yhat <- as.matrix(B %*%( A0 %*% matrix(A[,1:N], ncol = N)  %*% Yhat * eigenvalues/(eigenvalues+sigmahat2/J)))
  }
  Yhat <- t(Yhat + meanX)


  scores <- sqrt(J)*Xi[,1:N, drop = FALSE]
  mu <- meanX
  efunctions <- eigenvectors[,1:N, drop = FALSE]
  evalues <- J*eigenvalues[1:N]
  pve  <- per[N]

  ret.objects <- c("Yhat", "Y", "scores", "mu", "efunctions", "evalues", "npc", "argvals", "pve")
  if(var) {
    sigma2 = sigmahat2
    VarMats = vector("list",I)
    diag.var = matrix(NA, nrow=I,ncol=J)
    crit.val = rep(0,I)
    ## conditional covariance sigma2 * Phi (Phi'Phi + sigma2 * Lambda^-1)^-1 Phi',
    ## where Lambda = diag(evalues) holds the variances of the returned scores.
    ## As Phi'Phi = I, no inverse is needed and evalues may be (numerically) zero
    keep = evalues > 0
    Phi = efunctions[, keep, drop = FALSE]
    cov.complete = Phi %*% (sigma2*evalues[keep]/(evalues[keep] + sigma2) * t(Phi))
    ## The same for a curve with missing values: the inner Phi'Phi uses only the
    ## rows of Phi at its observed points. With A = Phi Lambda^(1/2) and
    ## A_obs'A_obs = Q diag(h) Q', it is A Q diag(sigma2 / (h + sigma2)) Q' A'
    A.var = t(t(Phi) * sqrt(evalues[keep]))
    cov.incomplete = function(observed) {
      eig = eigen(crossprod(A.var[observed, , drop = FALSE]), symmetric = TRUE)
      h = pmax(eig$values, 0)
      AQ = A.var %*% eig$vectors
      AQ %*% (ifelse(h + sigma2 > 0, sigma2/(h + sigma2), 0) * t(AQ))
    }
    for(i.subj in 1:I){
      ## Y.pred has no missing values
      temp = if (has.pred || !any(Index.miss[i.subj, ])) cov.complete else
        cov.incomplete(!Index.miss[i.subj, ])
      VarMats[[i.subj]] = temp
      diag.var[i.subj,] = diag(temp)
      if (simul & sigma2 != 0) {
        norm.samp = mvrnorm(2500, mu = rep(0, J), Sigma = VarMats[[i.subj]])/matrix(sqrt(diag(VarMats[[i.subj]])),
                                                  nrow = 2500, ncol = J, byrow = TRUE)
        crit.val[i.subj] = quantile(apply(abs(norm.samp), 1, max), sim.alpha)
      }
    }
    ret.objects = c(ret.objects,"sigma2","diag.var","VarMats")
    if (simul) {
      #require(MASS)
      ret.objects = c(ret.objects, "crit.val")
    }
  }
  ret = lapply(1:length(ret.objects), function(u) get(ret.objects[u]))
  names(ret) = ret.objects
  class(ret) = "fpca"
  return(ret)

}
