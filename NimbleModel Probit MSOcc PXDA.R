#X.psi and X.p have covariates in rows.
NimModel <- nimbleCode({
  nu <- 2
  for(i in 1:S){
    a[i] ~ dgamma(shape=0.5,rate=1/st^2)
    A[i,i] <- 2*nu*a[i] #off diagonals supplied as zeros
  }
  #R is inverse scale in nimble
  Omega[1:S,1:S] ~ dwish(R=A[1:S,1:S],df=nu+S-1)
  Sigma[1:S,1:S] <- scaledInverse(Omega[1:S,1:S])
  for(i in 1:S){
    for(k in 1:S){
      R[i,k] <- Sigma[i,k]/sqrt(Sigma[i,i])/sqrt(Sigma[k,k])
    }
  }

  #Independent normal priors on beta.derived. Scale B by the residual SD of each species.
  for(b in 1:P){
    for(i in 1:S){
      if(P==1){
        B[i,b] ~ dnorm(0,sd=sd.beta*sqrt(Sigma[i,i]))
      }else{
        B[i,b] ~ dnorm(0,sd=sd.beta[b]*sqrt(Sigma[i,i]))
      }
      beta.derived[i,b] <- B[i,b]/sqrt(Sigma[i,i])
    }
  }
  if(P==1){
    for(j in 1:J){
      mu.w[1:S,j] <- B[1:S,1]*X.psi[1,j]
    } 
  }else{
    mu.w[1:S,1:J] <- B[1:S,1:P] %*% X.psi[1:P,1:J]
  }
  for(j in 1:J){
    w[1:S,j] ~ dmnorm(mu.w[1:S,j],prec=Omega[1:S,1:S])
    for(i in 1:S){
      z[i,j] <- step(w[i,j])
    }
  }

  #h indexes binomial counts or individual visits, site[h] indexes w
  if(beta.p){
    for(i in 1:S){
      p[i] ~ dbeta(1,1)
      for(h in 1:N){
        eta[i,h] <- log(1-p[i]) #log nondetection for constant p
        y[i,h] ~ dbinom(p[i]*z[i,site[h]],K[h])
      }
    }
  }else{
    for(i in 1:S){
      for(b in 1:Q){
        if(Q==1){
          alpha[i,b] ~ dnorm(0,sd=sd.alpha)
        }else{
          alpha[i,b] ~ dnorm(0,sd=sd.alpha[b])
        }
      }
      for(h in 1:N){
        if(Q==1){
          eta[i,h] <- alpha[i,1]*X.p[1,h]
        }else{
          eta[i,h] <- inprod(alpha[i,1:Q],X.p[1:Q,h])
        }
        if(probit.p){
          probit(p[i,h]) <- eta[i,h]
        }else{
          logit(p[i,h]) <- eta[i,h]
        }
        y[i,h] ~ dbinom(p[i,h]*z[i,site[h]],K[h])
      }
    }
  }
})

#Log probability of no detections, conditional on presence. Shared by both MH steps and Gibbs.
logMissMSOcc <- nimbleFunction(
  run = function(eta=double(2),K=integer(1),site=integer(1),J=integer(0),
                 beta.p=logical(0),probit.p=logical(0)){
    returnType(double(2))
    S <- dim(eta)[1]
    N <- length(site)
    logq <- matrix(0,S,J)
    for(i in 1:S){
      for(h in 1:N){
        logmiss <- eta[i,h]
        if(!beta.p){
          if(probit.p){
            logmiss <- pnorm(-eta[i,h],0,1,log.p=TRUE)
          }else{
            x <- eta[i,h]
            logmiss <- -max(x,0)-log(1+exp(-abs(x)))
          }
        }
        logq[i,site[h]] <- logq[i,site[h]]+K[h]*logmiss
      }
    }
    return(logq)
  })

#conjugate update for detection with no covariates
pSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    S <- control$S
    J <- control$J
    detected <- control$detected
    effort <- control$effort
    calcNodes <- model$getDependencies(target)
  },
  run = function(){
    for(i in 1:S){
      n <- 0
      for(j in 1:J){
        n <- n+model$z[i,j]*effort[j]
      }
      model$p[i] <<- rbeta(1,1+detected[i],1+n-detected[i])
    }
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list(reset = function() {})
)

#Albert-Chib update for probit detection, augment only at occupied sites
alphaSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    S <- control$S
    X <- control$X.p
    Q <- nrow(X)
    N <- ncol(X)
    K <- control$K
    site <- control$site
    prior <- diag(1/control$sd.alpha^2,Q)
    calcNodes <- model$getDependencies(target)
  },
  run = function(){
    for(i in 1:S){
      prec <- prior
      rhs <- numeric(Q)
      for(h in 1:N){
        if(model$z[i,site[h]]==1){
          total <- 0
          for(k in 1:K[h]){
            side <- -1
            if(k<=model$y[i,h]){
              side <- 1
            } 
            total <- total+drawTrunc(model$eta[i,h],1,side)
          }
          for(b in 1:Q){
            rhs[b] <- rhs[b]+X[b,h]*total
            for(l in 1:Q){
              prec[b,l] <- prec[b,l]+K[h]*X[b,h]*X[l,h]
            } 
          }
        }
      }
      U <- chol(prec)
      alpha.new <- backsolve(U,forwardsolve(t(U),rhs)+rnorm(Q,0,1))
      for(b in 1:Q){
        model$alpha[i,b] <<- alpha.new[b]
      } 
    }
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list(reset = function() {})
)
