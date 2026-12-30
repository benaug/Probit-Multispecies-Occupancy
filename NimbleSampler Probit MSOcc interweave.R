#Update the occupancy nodes together before updating detection.
addOccSamplers <- function(conf,control){
  control$combined <- TRUE
  if(isTRUE(control$collapsed)){
    control$sweeps <- control$sweeps-1
    control$gibbs <- control$sweeps>0
    conf$addSampler(target=c("w","Omega","B","a","alpha"),type=collapsedSampler,control=control)
  }else{
    conf$addSampler(target=c("w","Omega","B","a"),type=interweaveSampler,control=control)
  }
  invisible(NULL)
}

#Update one row and column of Sigma at a time given w, B and a.
#The last column records which species proposals were accepted.
speciesCov <- nimbleFunction(
  run = function(Sig=double(2),rate=double(2),df=double(0),B=double(2),sd.beta=double(1)){
    returnType(double(2))
    S <- dim(Sig)[1]
    P <- dim(B)[2]
    V <- scaledInverse(rate)
    L <- t(chol(V))
    out <- matrix(0,S,S+1)
    out[1:S,1:S] <- Sig
    b <- numeric(S)
    cov.new <- numeric(S)
    for(i in 1:S){
      #v is the conditional variance. The Schur complement of rate is 1/V[i,i].
      v <- 1/(V[i,i]*rgamma(1,shape=df/2,rate=0.5))

      if(is.na(v) | is.nan(v) | v<=0 | v>=Inf){
        nimStop("MSOcc conditional variance in the covariance proposal must be positive and finite.")
      }
      #Condition x ~ N(0,V) on component i to draw the other S-1 slopes.
      #Their mean is -V[-i,i]/V[i,i] and covariance is v*inverse(rate[-i,-i]).
      x <- L %*% rnorm(S,0,1)
      for(k in 1:S){
        m <- -V[k,i]/V[i,i]
        b[k] <- m+sqrt(v)*(x[k,1]+m*x[i,1])
      }
      b[i] <- 0

      #Use the current covariance of the other species, including earlier accepted rows.
      var.new <- v
      for(k in 1:S){
        cov.new[k] <- 0
        for(l in 1:S){
          cov.new[k] <- cov.new[k]+out[k,l]*b[l]
        }
        var.new <- var.new+b[k]*cov.new[k]
      }
      if(is.na(var.new) | is.nan(var.new) | var.new<=0 | var.new>=Inf){
        nimStop("MSOcc proposed marginal variance must be positive and finite.")
      }
      ss <- 0
      for(k in 1:P){
        ss <- ss+(B[i,k]/sd.beta[k])^2
      }
      #Only species i changes its marginal variance in this proposal.
      logMHR <- 0.5*(P*log(out[i,i]/var.new)+ss*(1/out[i,i]-1/var.new))
      if(log(runif(1,0,1))<logMHR){
        out[1:S,i] <- cov.new
        out[i,1:S] <- cov.new
        out[i,i] <- var.new
        out[i,S+1] <- 1
      }
    }
    return(out)
  })

#Update w, B, Omega and a locally and optionally interweave before updating the model.
#Without control$combined the sampler still runs the interweaving step alone.
interweaveSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    combined <- isTRUE(control$combined)
    S <- control$S
    J <- control$J
    X <- control$X.psi
    P <- nrow(X)
    site <- control$site
    K <- control$K
    seen <- control$seen
    beta.p <- control$beta.p
    probit.p <- control$probit.p
    gibbs <- control$gibbs
    sweeps <- control$sweeps
    rate0 <- 1/control$st^2
    calc.w <- !identical(control$calc.w,FALSE)
    cov.accepted <- numeric(S)

    #Rotate the occupancy design once for the block Gibbs update of B.
    sd.beta <- as.array(as.numeric(control$sd.beta))
    rot <- rotateX(X,control$sd.beta)
    H <- rot$H
    Xrot <- rot$Xrot
    lambda <- as.array(rot$lambda)

    #put sites with detections first for each species
    site.order <- matrix(0L,S,J)
    n.seen <- rowSums(seen)
    for(i in 1:S){
      site.order[i,] <- c(which(seen[i,]==1),which(seen[i,]==0))
    }
    interweave <- control$interweave!="none"
    tries <- control$iw.tries
    scale0 <- control$iw.scale
    scales <- rep(scale0,S)
    accepted <- numeric(S)
    npc <- control$pc.w
    pc.stats <- matrix(0,S,4)
    iter <- 0
    n.update <- 0
    adapt <- control$adapt
    calcNodes <- model$getDependencies(target)
    #Keep z, y and all other dependencies current, including for logit RW_block.
    wNodes <- model$expandNodeNames("w")
    fastNodes <- setdiff(calcNodes,wNodes)
    if(!calc.w && length(intersect(calcNodes,wNodes))!=J) stop("Check the w nodes")
  },
  run = function(){
    logq <- logMissMSOcc(model$eta,K,site,J,beta.p,probit.p)
    W <- model$w
    mu.start <- model$mu.w
    Om <- model$Omega
    Sig <- model$Sigma
    finishOcc(W,mu.start,logq,Om,Sig)
  },
  methods = list(
    #Use the current covariance and precision, including any accepted collapsed slopes.
    finishOcc = function(W=double(2),mu.start=double(2),logq=double(2),Om=double(2),Sig=double(2)){
      iter <<- iter+1
      #Keep diagnostics during adaptation, then count only subsequent updates.
      if(iter==adapt+1){
        cov.accepted <<- numeric(S)
        pc.stats <<- matrix(0,S,4)
        accepted <<- numeric(S)
        n.update <<- 0
      }
      n.update <<- n.update+1
      gain <- 0
      if(iter<=adapt){
        gain <- (iter+5)^(-0.6)
      }
      for(i in 1:S){
        if(is.na(Sig[i,i]) | is.nan(Sig[i,i]) | Sig[i,i]<=0 | Sig[i,i]>=Inf){
          nimStop("MSOcc marginal variance must be positive and finite.")
        }
        if(is.na(Om[i,i]) | is.nan(Om[i,i]) | Om[i,i]<=0 | Om[i,i]>=Inf){
          nimStop("MSOcc precision diagonal must be positive and finite.")
        }
      }
      a <- model$a
      if(combined){
        #update w using the parameters from the start of the iteration
        if(gibbs){
          W <- gibbsW(W,mu.start,Om,seen,logq,sweeps)
        }
        if(npc>0){
          pc.out <- pcW(W,mu.start,Sig,seen,logq,npc)
          W <- pc.out[1:S,1:J]
          for(r in 1:npc){
            for(k in 1:4){
              pc.stats[r,k] <<- pc.stats[r,k]+pc.out[1,J+4*(r-1)+k]
            }
          }
        }
        #Update the expanded coefficients before the species-wise covariance proposals.
        B <- drawIndependentB(W,Om,Sig,Xrot,lambda,H)
        mu <- B %*% X
        E <- W-mu
        rate <- E %*% t(E)
        for(i in 1:S){
          rate[i,i] <- rate[i,i]+4*a[i]
        }
        draw <- speciesCov(Sig,rate,J+S+1,B,sd.beta)
        Sig <- draw[1:S,1:S]
        Om <- scaledInverse(Sig)
        moved <- draw[1:S,S+1]
        cov.accepted <<- cov.accepted+moved
        #Given R and the standardized state, a and 2*a*Omega[i,i] are independent.
        #Draw them together for nu=2. This replaces the conditional update of a.
        g <- numeric(S)
        for(i in 1:S){
          a[i] <- rgamma(1,shape=0.5,rate=rate0)
          h <- rgamma(1,shape=(S+1)/2,rate=1)
          g2 <- 2*a[i]*Om[i,i]/h
          if(is.na(g2) | is.nan(g2) | g2<=0 | g2>=Inf){
            nimStop("MSOcc squared scale multiplier must be positive and finite.")
          }
          g[i] <- sqrt(g2)
        }
        #Preserve beta.derived, R, the standardized latent values and their signs.
        for(i in 1:S){
          for(k in 1:S){
            factor.ik <- g[i]*g[k]
            Sig[i,k] <- Sig[i,k]*factor.ik
            Om[i,k] <- Om[i,k]/factor.ik
          }
          if(is.na(Sig[i,i]) | is.nan(Sig[i,i]) | Sig[i,i]<=0 | Sig[i,i]>=Inf){
            nimStop("MSOcc rescaled variance must be positive and finite.")
          }
          if(is.na(Om[i,i]) | is.nan(Om[i,i]) | Om[i,i]<=0 | Om[i,i]>=Inf){
            nimStop("MSOcc rescaled precision diagonal must be positive and finite.")
          }
          for(k in 1:P){
            B[i,k] <- B[i,k]*g[i]
          }
          for(j in 1:J){
            W[i,j] <- W[i,j]*g[i]
            mu[i,j] <- mu[i,j]*g[i]
            E[i,j] <- E[i,j]*g[i]
          }
        }
      }else{
        B <- model$B
        mu <- model$mu.w
        E <- W-mu
      }

      #hold C=Sig[-i,-i], v=1/Om[i,i], beta.derived and conditional residuals fixed
      if(interweave){
        b <- numeric(S)
        prop <- numeric(S)
        delta <- numeric(S)
        cov.new <- numeric(S)
        w.new <- numeric(J)
        for(i in 1:S){
          nacc <- 0
          v <- 1/Om[i,i]
          if(is.na(v) | is.nan(v) | v<=0 | v>=Inf){
            nimStop("MSOcc conditional variance during interweaving must be positive and finite.")
          }
          for(k in 1:S){
            b[k] <- -v*Om[i,k]
          }
          b[i] <- 0
          prop[i] <- 0
          delta[i] <- 0
          for(h in 1:tries){
            logMHR <- 0
            var.new <- v
            for(k in 1:S){
              if(k!=i){
                #symmetric on the fixed conditional and predictor scales
                prop[k] <- b[k]+scales[i]*rnorm(1,0,sqrt(v/Sig[k,k]))
                logMHR <- logMHR-2*a[k]*(prop[k]^2-b[k]^2)/v
              }
              delta[k] <- prop[k]-b[k]
            }

            #new off-diagonal covariances C %*% prop and marginal variance
            for(k in 1:S){
              if(k!=i){
                cov.new[k] <- 0
                for(l in 1:S){
                  cov.new[k] <- cov.new[k]+Sig[k,l]*prop[l]
                }
                var.new <- var.new+cov.new[k]*prop[k]
              }
            }
            if(is.na(var.new) | is.nan(var.new) | var.new<=0 | var.new>=Inf){
              nimStop("MSOcc proposed variance during interweaving must be positive and finite.")
            }
            mult <- sqrt(var.new/Sig[i,i])

            #The change in the B prior cancels the rescaling Jacobian.
            #only changes of sign contribute to the detection likelihood
            #check detections first. Undetected sites stay in their original order
            pos <- 0
            while(pos<J & logMHR > -Inf){
              pos <- pos+1
              j <- site.order[i,pos]
              x <- W[i,j]+(mult-1)*mu[i,j]
              for(k in 1:S){
                x <- x+delta[k]*E[k,j]
              }
              w.new[j] <- x
              if(pos<=n.seen[i]){
                if(x<0){
                  logMHR <- -Inf
                }
              }else if(x<0){
                if(W[i,j]>=0){
                  logMHR <- logMHR-logq[i,j]
                }
              }else{
                if(W[i,j]<0){
                  logMHR <- logMHR+logq[i,j]
                }
              }
            }
            if(log(runif(1,0,1))<logMHR){
              nacc <- nacc+1
              for(j in 1:J){
                W[i,j] <- w.new[j]
                mu[i,j] <- mult*mu[i,j]
                E[i,j] <- w.new[j]-mu[i,j]
              }
              for(l in 1:P){
                B[i,l] <- mult*B[i,l]
              }
              #Omega[-i,-i] = inverse(C) + b %*% t(b)/v
              for(k in 1:S){
                if(k!=i){
                  for(l in 1:S){
                    if(l!=i){
                      Om[k,l] <- Om[k,l]+(prop[k]*prop[l]-b[k]*b[l])/v
                    }
                  }
                  Om[i,k] <- -prop[k]/v
                  Om[k,i] <- Om[i,k]
                  Sig[i,k] <- cov.new[k]
                  Sig[k,i] <- cov.new[k]
                }
              }
              Sig[i,i] <- var.new
              for(k in 1:S){
                b[k] <- prop[k]
              }
            }
          }
          if(iter<=adapt){
            scales[i] <<- max(1e-8,scales[i]*exp(gain*(nacc/tries-0.3)))
          }
          accepted[i] <<- accepted[i]+nacc
        }
      }
      model$w <<- W
      model$B <<- B
      model$Omega <<- Om
      if(combined){
        model$a <<- a
      }
      if(calc.w){
        model$calculate(calcNodes)
        copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
      }else{
        model$calculate(fastNodes)
        copy(from=model,to=mvSaved,row=1,nodes=fastNodes,logProb=TRUE)
        copy(from=model,to=mvSaved,row=1,nodes=wNodes,logProb=FALSE)
      }
    },
    reset = function(){
      iter <<- 0
      n.update <<- 0
      cov.accepted <<- numeric(S)
      pc.stats <<- matrix(0,S,4)
      scales <<- rep(scale0,S)
      accepted <<- numeric(S)
    },
    getPCStats = function(){
      returnType(double(2))
      return(pc.stats)
    },
    getCovAcceptance = function(){
      returnType(double(1))
      return(cov.accepted/max(1,n.update))
    },
    getAcceptance = function(){
      returnType(double(1))
      return(accepted/(tries*max(1,n.update)))
    },
    getScales = function(){
      returnType(double(1))
      return(scales)
    })
)
