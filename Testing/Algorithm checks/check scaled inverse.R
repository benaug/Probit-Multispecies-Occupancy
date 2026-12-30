#Run from the MSOcc project. Check the R and compiled covariance calculations.
source("prepMSOcc.R")
compiled <- compileNimble(scaledInverse)
check.inverse <- function(invert){
  #Compare with an independent inverse before introducing unequal marginal SDs.
  set.seed(974)
  for(S in c(2,5,20,40)){
    R <- cov2cor(crossprod(matrix(rnorm(2*S*S),2*S,S)))
    s <- 10^seq(-120,120,length.out=S)
    A <- R*outer(s,s)
    V <- invert(A)
    err <- max(abs(V*outer(s,s)-solve(R)))
    stopifnot(all(is.finite(V)),all(V==t(V)),err<1e-10)
    cat("S =",S,"maximum standardized error",err,"\n")
  }

  #A nearly singular correlation matrix with roundoff in one triangle.
  S <- 40
  R <- matrix(0.99999,S,S)
  diag(R) <- 1
  A <- R
  A[2,1] <- A[2,1]+1e-12
  V <- invert(A)
  stopifnot(all(V==t(V)),max(abs(((A+t(A))/2)%*%V-diag(S)))<1e-7)

  #Do not clip invalid variances, add jitter or pass a failed factorization on.
  check.error <- function(A,msg){
    error <- tryCatch({
      invert(A)
      ""
    },error=function(e){
      conditionMessage(e)
    })
    if(!grepl(msg,error,fixed=TRUE)) stop("Unexpected result for invalid input ",error)
  }
  for(x in c(0,-1,NA_real_,NaN,Inf,-Inf)){
    check.error(diag(c(1,x)),"positive finite")
  }
  for(x in c(1,1.1,Inf,NaN)){
    check.error(matrix(c(1,x,x,1),2,2),"positive definite")
  }
  cat("All invalid inputs stopped as expected.\n")
}
check.inverse(scaledInverse)
check.inverse(compiled)
