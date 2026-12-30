#Run from the MSOcc project. Add "compiled" to check the compiled draw.
source("prepMSOcc.R")
draw <- speciesCov
if("compiled" %in% commandArgs(TRUE)){
  draw <- compileNimble(speciesCov)
}

#Use explicit submatrices and full prior densities to check the optimized sweep.
checkCov <- function(S,P,seed){
  set.seed(seed)
  J <- 25
  df <- J+S+1
  B <- matrix(rnorm(S*P),S,P)
  sd.beta <- seq_len(P)
  rate <- crossprod(matrix(rnorm(S*J),J,S))+diag(S)
  Sig <- crossprod(matrix(rnorm(S*S),S,S))/S+diag(S)
  V <- solve(rate)
  logPrior <- function(Sigma){
    sum(dnorm(B,0,outer(sqrt(diag(Sigma)),sd.beta),log=TRUE))
  }
  set.seed(1000+seed)
  out <- draw(Sig,rate,df,B,sd.beta)
  #Recover the same normal innovations. Check their conditional covariance separately.
  set.seed(1000+seed)
  accepted <- numeric(S)
  for(i in 1:S){
    M <- solve(rate[-i,-i,drop=FALSE])
    m <- drop(M%*%rate[-i,i])
    r <- rate[i,i]-sum(m*rate[-i,i])
    L <- t(chol(V))
    H <- L[-i,,drop=FALSE]+outer(m,L[i,])
    stopifnot(max(abs(tcrossprod(H)-M))<1e-10)
    v <- r/rgamma(1,shape=df/2,rate=0.5)
    b <- m+sqrt(v)*drop(H%*%rnorm(S))
    cand <- Sig
    cand[-i,i] <- cand[i,-i] <- drop(Sig[-i,-i,drop=FALSE]%*%b)
    cand[i,i] <- v+sum(cand[-i,i]*b)
    if(log(runif(1))<logPrior(cand)-logPrior(Sig)){
      Sig <- cand
      accepted[i] <- 1
    }
  }
  stopifnot(max(abs(out[,1:S]-Sig))<1e-8,all(out[,S+1]==accepted),
            all(is.finite(chol(out[,1:S]))))
  return(sum(accepted))
}

for(S in c(2,5,20,40)){
  for(P in c(1,3)){
    n <- sum(sapply(1:10,function(seed){
      checkCov(S,P,seed)
    }))
    cat("S =",S,"P =",P,"accepted",n,"of",S*10,"proposals\n")
  }
}
