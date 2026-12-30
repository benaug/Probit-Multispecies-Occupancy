#Scale to unit diagonal before inverting a covariance, precision or Wishart rate.
#If M=D C D, then inverse(M)=inverse(D) inverse(C) inverse(D).
scaledInverse <- nimbleFunction(
  run = function(M=double(2)){
    returnType(double(2))
    S <- dim(M)[1]
    s <- numeric(S)
    L <- matrix(0,S,S)
    Id <- matrix(0,S,S)
    for(i in 1:S){
      x <- M[i,i]
      if(is.na(x) | is.nan(x) | x<=0 | x>=Inf){
        nimStop("MSOcc requires positive finite variances and precision or rate diagonals.")
      }
      s[i] <- sqrt(x)
      Id[i,i] <- 1
    }
    #Check every Cholesky pivot before its square root. Average the two triangles
    #on the standardized scale so a rejected species cannot retain asymmetry.
    for(j in 1:S){
      for(i in j:S){
        x <- 1
        if(i!=j){
          x <- 0.5*(M[i,j]/s[i]/s[j]+M[j,i]/s[j]/s[i])
        }
        if(j>1){
          for(k in 1:(j-1)){
            x <- x-L[i,k]*L[j,k]
          }
        }
        if(i==j){
          if(is.na(x) | is.nan(x) | x<=0 | x>=Inf){
            nimStop("MSOcc matrix is not positive definite on the correlation scale.")
          }
          L[i,j] <- sqrt(x)
        }else{
          L[i,j] <- x/L[j,j]
        }
      }
    }
    U <- backsolve(t(L),Id)
    V <- U %*% t(U)
    for(j in 1:S){
      for(i in j:S){
        x <- V[i,j]/s[i]/s[j]
        if(is.na(x) | is.nan(x) | abs(x)>=Inf){
          nimStop("MSOcc matrix inverse contains a nonfinite entry.")
        }
        if(i==j & x<=0){
          nimStop("MSOcc matrix inverse has a nonpositive diagonal.")
        }
        V[i,j] <- x
        V[j,i] <- x
      }
    }
    return(V)
  })

#sample N(mu,sd^2) truncated above or below 0. side=1 for w>0, -1 for w<0
drawTrunc <- nimbleFunction(
  run = function(mu=double(0),sd=double(0),side=double(0)){
    returnType(double(0))
    lower <- -side*mu/sd
    if(lower<=0){
      x <- rnorm(1,0,1)
      while(x<=lower){
        x <- rnorm(1,0,1)
      } 
      return(side*sd*(x-lower))
    }
    #exponential rejection in the tail. work with the excess over lower
    rate <- (lower+sqrt(lower*lower+4))/2
    excess <- rexp(1,rate=rate)
    while(log(runif(1,0,1)) > -0.5*(excess-1/rate)^2){
      excess <- rexp(1,rate=rate)
    }
    return(side*sd*excess)
  })
