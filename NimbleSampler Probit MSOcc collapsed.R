#Rows 1 and 2 give the conditional mean of w and probability of presence.
#Keep log(q) for undetected sites in row 3. Rows 4 and 5 hold the total log likelihood
#and the detection contribution from sites where the species was detected.
collapsedOcc <- nimbleFunction(
  run = function(theta=double(1),sig=double(0),sd.w=double(0),offset=double(1),
                 X=double(2),seen=double(1),logq=double(1),det.ll=double(0)){
    returnType(double(2))
    J <- length(offset)
    P <- dim(X)[1]
    out <- matrix(0,5,J)
    out[3,1:J] <- logq
    out[5,1] <- det.ll
    ll <- det.ll
    for(j in 1:J){
      mu <- 0
      for(k in 1:P){
        mu <- mu+theta[k]*X[k,j]
      }
      out[1,j] <- sig*mu+offset[j]
      u <- out[1,j]/sd.w
      if(seen[j]==1){
        out[2,j] <- 1
        ll <- ll+pnorm(u,0,1,log.p=TRUE)
      }else{
        small <- pnorm(-abs(u),0,1)
        if(u>0){
          absent <- small
          present <- (1-small)*exp(out[3,j])
        }else{
          absent <- 1-small
          present <- small*exp(out[3,j])
        }
        prob <- absent+present
        if(prob>1e-280){
          out[2,j] <- present/prob
          ll <- ll+log(prob)
        }else{
          #Both terms can underflow for large u and very low q.
          log0 <- pnorm(-u,0,1,log.p=TRUE)
          log1 <- pnorm(u,0,1,log.p=TRUE)+out[3,j]
          out[2,j] <- ilogit(log1-log0)
          ll <- ll+max(log0,log1)+log(1+exp(-abs(log1-log0)))
        }
      }
    }
    out[4,1] <- ll
    return(out)
  })

collapsedSites <- nimbleFunction(
  run = function(theta=double(1),sig=double(0),sd.w=double(0),offset=double(1),
                 X=double(2),Xp=double(2),y=double(1),K=integer(1),site=integer(1),
                 seen=double(1),probit.p=logical(0),current=logical(0),
                 eta.old=double(1),p.old=double(1)){
    returnType(double(2))
    J <- length(offset)
    P <- dim(X)[1]
    Q <- dim(Xp)[1]
    logq <- numeric(J)
    ll <- 0
    for(h in 1:length(site)){
      j <- site[h]
      if(current){
        eta <- eta.old[h]
      }else{
        eta <- 0
        for(k in 1:Q){
          eta <- eta+theta[P+k]*Xp[k,h]
        }
      }
      #Use the model probability only where subtraction is safe. Evaluate
      #the smaller tail directly elsewhere, including when p rounds to 1.
      if(probit.p){
        if(current & eta>=-4 & eta<=0){
          hit <- log(p.old[h])
          miss <- log(1-p.old[h])
        }else if(abs(eta)<8){
          small <- pnorm(-abs(eta),0,1)
          if(eta>0){
            miss <- log(small)
            hit <- log(1-small)
          }else{
            miss <- log(1-small)
            hit <- log(small)
          }
        }else{
          miss <- pnorm(-eta,0,1,log.p=TRUE)
          hit <- pnorm(eta,0,1,log.p=TRUE)
        }
      }else{
        x <- log(1+exp(-abs(eta)))
        miss <- -max(eta,0)-x
        hit <- -max(-eta,0)-x
      }
      if(seen[j]==1){
        #Include all visits at detected sites. Binomial coefficients cancel.
        ll <- ll+(K[h]-y[h])*miss+y[h]*hit
      }else{
        logq[j] <- logq[j]+K[h]*miss
      }
    }
    return(collapsedOcc(theta,sig,sd.w,offset,X,seen,logq,ll))
  })

#One joint random walk per species on the identifiable beta and alpha scales.
#Use the design matrices to start the proposal covariance, then learn it during burnin.
collapsedSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    S <- control$S
    J <- control$J
    X <- control$X.psi
    Xp <- control$X.p
    P <- nrow(X)
    Q <- nrow(Xp)
    D <- P+Q
    site <- control$site
    K <- control$K
    seen <- control$seen
    probit.p <- control$probit.p
    prior <- 1/c(control$sd.beta,control$sd.alpha)^2
    V0 <- matrix(0,D,D)
    V0[1:P,1:P] <- chol2inv(chol(tcrossprod(X)+diag(prior[1:P],P)))
    V0[P+1:Q,P+1:Q] <- chol2inv(chol(tcrossprod(Xp*rep(sqrt(K),each=Q))+diag(prior[P+1:Q],Q)))
    U0 <- chol(V0)
    U <- array(U0,c(D,D,S))
    avg <- matrix(0,D,S)
    scatter <- array(0,c(D,D,S))
    scale0 <- 2.38/sqrt(D)
    scales <- rep(scale0,S)
    accepted <- numeric(S)
    iter <- 0
    n.update <- 0
    adapt <- control$adapt
    collapsed.slopes <- isTRUE(control$collapsed.slopes)
    slope.scale0 <- control$slope.scale
    slope.v.scale <- control$slope.v.scale
    move.v <- slope.v.scale>0
    slope.scales <- rep(slope.scale0,S)
    slope.accepted <- numeric(S)
    combined <- isTRUE(control$combined)
    rest <- interweaveSampler(model,mvSaved,target,control)
    iw.rate <- numeric(S)
    cov.rate <- numeric(S)
    npc <- control$pc.w
    pc.stats <- matrix(0,S,4)
    calcNodes <- model$getDependencies(target)
  },
  run = function(){
    iter <<- iter+1
    #Start fresh acceptance counts on the first iteration after adaptation.
    if(iter==adapt+1){
      accepted <<- numeric(S)
      slope.accepted <<- numeric(S)
      n.update <<- 0
    }
    n.update <<- n.update+1
    Om <- model$Omega
    Sig <- model$Sigma
    W <- model$w
    mu <- model$mu.w
    E <- W-mu
    logq <- matrix(0,S,J)
    eta <- model$eta
    p <- model$p
    B <- model$B
    alpha <- model$alpha
    theta <- numeric(D)
    prop <- numeric(D)
    offset <- numeric(J)
    if(collapsed.slopes){
      a <- model$a
      b <- numeric(S)
      slope <- numeric(S)
      cov.new <- numeric(S)
      offset.new <- numeric(J)
    }
    for(i in 1:S){
      if(is.na(Sig[i,i]) | is.nan(Sig[i,i]) | Sig[i,i]<=0 | Sig[i,i]>=Inf){
        nimStop("MSOcc marginal variance in the collapsed update must be positive and finite.")
      }
      if(is.na(Om[i,i]) | is.nan(Om[i,i]) | Om[i,i]<=0 | Om[i,i]>=Inf){
        nimStop("MSOcc precision diagonal in the collapsed update must be positive and finite.")
      }
      sig <- sqrt(Sig[i,i])
      sd.w <- 1/sqrt(Om[i,i])
      for(k in 1:P){
        theta[k] <- B[i,k]/sig
      }
      for(k in 1:Q){
        theta[P+k] <- alpha[i,k]
      }
      #Only the other species enter the offset. Reuse it for both likelihoods and w.
      for(j in 1:J){
        x <- 0
        for(k in 1:S){
          if(k!=i){
            x <- x-Om[i,k]*E[k,j]
          }
        }
        offset[j] <- x/Om[i,i]
      }
      noise <- rnorm(D,0,1)
      logMHR <- 0
      for(k in 1:D){
        x <- 0
        for(l in 1:k){
          x <- x+U[l,k,i]*noise[l]
        }
        prop[k] <- theta[k]+scales[i]*x
        logMHR <- logMHR-0.5*prior[k]*(prop[k]^2-theta[k]^2)
      }
      curr <- collapsedSites(theta,sig,sd.w,offset,X,Xp,model$y[i,],K,site,seen[i,],
                             probit.p,TRUE,eta[i,],p[i,])
      cand <- collapsedSites(prop,sig,sd.w,offset,X,Xp,model$y[i,],K,site,seen[i,],
                             probit.p,FALSE,eta[i,],p[i,])
      logMHR <- logMHR+cand[4,1]-curr[4,1]
      accept <- 0
      if(log(runif(1,0,1))<logMHR){
        accept <- 1
        theta <- prop
        curr <- cand
        for(k in 1:P){
          B[i,k] <- sig*theta[k]
        }
        for(k in 1:Q){
          alpha[i,k] <- theta[P+k]
        }
      }
      #Integrate out this species' w again. Hold C, beta and alpha fixed.
      if(collapsed.slopes){
        v <- 1/Om[i,i]
        v.new <- v
        v.mid <- v
        sd.new <- sd.w
        logMHR <- 0
        if(move.v){
          #Use the geometric mean of the variances for a symmetric slope proposal.
          step.v <- rnorm(1,0,slope.v.scale)
          v.new <- v*exp(step.v)
          if(is.na(v.new) | is.nan(v.new) | v.new<=0 | v.new>=Inf){
            nimStop("MSOcc proposed conditional variance must be positive and finite.")
          }
          v.mid <- v*exp(step.v/2)
          sd.new <- sqrt(v.new)
          #The log variance Jacobian changes the determinant term from -(S+1) to -S.
          logMHR <- -S*step.v-2*a[i]*(1/v.new-1/v)
        }
        var.new <- v.new
        b[i] <- 0
        slope[i] <- 0
        for(k in 1:S){
          if(k!=i){
            b[k] <- -v*Om[i,k]
            slope[k] <- b[k]+slope.scales[i]*rnorm(1,0,sqrt(v.mid/Sig[k,k]))
            #Keep the original calculation and random draws when the variance is fixed.
            if(move.v){
              logMHR <- logMHR-2*a[k]*(slope[k]^2/v.new-b[k]^2/v)
            }else{
              logMHR <- logMHR-2*a[k]*(slope[k]^2-b[k]^2)/v
            }
          }
        }
        for(k in 1:S){
          if(k!=i){
            cov.new[k] <- 0
            for(l in 1:S){
              cov.new[k] <- cov.new[k]+Sig[k,l]*slope[l]
            }
            var.new <- var.new+slope[k]*cov.new[k]
          }
        }
        if(is.na(var.new) | is.nan(var.new) | var.new<=0 | var.new>=Inf){
          nimStop("MSOcc proposed variance in the collapsed slope update must be positive and finite.")
        }
        sig.new <- sqrt(var.new)
        for(j in 1:J){
          x <- 0
          for(k in 1:S){
            x <- x+slope[k]*E[k,j]
          }
          offset.new[j] <- x
        }
        #Reuse the retained detection likelihood and log(q) without revisiting the observations.
        cand <- collapsedOcc(theta,sig.new,sd.new,offset.new,X,seen[i,],curr[3,],curr[5,1])
        logMHR <- logMHR+cand[4,1]-curr[4,1]
        moved <- 0
        if(log(runif(1,0,1))<logMHR){
          moved <- 1
          curr <- cand
          offset <- offset.new
          sd.w <- sd.new
          if(move.v){
            Om[i,i] <- 1/v.new
          }
          for(k in 1:P){
            B[i,k] <- sig.new*theta[k]
          }
          #Update both matrices before conditioning the next species on this one.
          for(k in 1:S){
            if(k!=i){
              for(l in 1:S){
                if(l!=i){
                  if(move.v){
                    Om[k,l] <- Om[k,l]+slope[k]*slope[l]/v.new-b[k]*b[l]/v
                  }else{
                    Om[k,l] <- Om[k,l]+(slope[k]*slope[l]-b[k]*b[l])/v
                  }
                }
              }
              Om[i,k] <- -slope[k]/v.new
              Om[k,i] <- Om[i,k]
              Sig[i,k] <- cov.new[k]
              Sig[k,i] <- cov.new[k]
            }
          }
          Sig[i,i] <- var.new
        }
        slope.accepted[i] <<- slope.accepted[i]+moved
        if(iter<=adapt){
          gain <- (iter+5)^(-0.6)
          slope.scales[i] <<- max(1e-8,slope.scales[i]*exp(gain*(moved-0.3)))
        }
      }
      #Restore w after the MH decisions before using this species in the next offset.
      for(j in 1:J){
        side <- 1
        if(seen[i,j]==0){
          if(runif(1,0,1)>curr[2,j]){
            side <- -1
          }
        }
        W[i,j] <- drawTrunc(curr[1,j],sd.w,side)
        mu[i,j] <- curr[1,j]-offset[j]
        E[i,j] <- W[i,j]-mu[i,j]
        logq[i,j] <- curr[3,j]
      }
      if(iter<=adapt){
        #Update the running covariance. Keep a contribution from V0 for stability.
        diff <- theta-avg[,i]
        avg[,i] <<- avg[,i]+diff/iter
        for(k in 1:D){
          for(l in 1:D){
            scatter[k,l,i] <<- scatter[k,l,i]+((iter-1)/iter)*diff[k]*diff[l]
          }
        }
        if(iter%%50==0){
          U[,,i] <<- chol((scatter[,,i]+50*V0)/(iter+49))
        }
        gain <- (iter+5)^(-0.6)
        scales[i] <<- max(1e-8,scales[i]*exp(gain*(accept-0.3)))
      }
      accepted[i] <<- accepted[i]+accept
    }
    model$alpha <<- alpha
    if(combined){
      #finishOcc draws a new B and saves all dependencies, including alpha.
      rest$finishOcc(W,mu,logq,Om,Sig)
      iw.rate <<- rest$getAcceptance()
      cov.rate <<- rest$getCovAcceptance()
      if(npc>0){
        pc.stats <<- rest$getPCStats()
      }
    }else{
      #Run just the collapsed sweep for the independent reference check.
      if(collapsed.slopes){
        model$Omega <<- Om
      }
      model$w <<- W
      model$B <<- B
      model$calculate(calcNodes)
      copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
    }
  },
  methods = list(
    reset = function(){
      rest$reset()
      iw.rate <<- numeric(S)
      cov.rate <<- numeric(S)
      pc.stats <<- matrix(0,S,4)
      iter <<- 0
      n.update <<- 0
      for(i in 1:S){
        U[,,i] <<- U0
        avg[,i] <<- numeric(D)
        scatter[,,i] <<- matrix(0,D,D)
      }
      scales <<- rep(scale0,S)
      slope.scales <<- rep(slope.scale0,S)
      accepted <<- numeric(S)
      slope.accepted <<- numeric(S)
    },
    getAcceptance = function(){
      returnType(double(1))
      return(accepted/max(1,n.update))
    })
)
