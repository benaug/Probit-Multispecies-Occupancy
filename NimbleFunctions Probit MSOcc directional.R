#Log standard normal probability between the two cut points.
#Work from the smaller tail. Use the midpoint density for almost coincident limits.
pcLogMass <- nimbleFunction(
  run = function(lo=double(0),hi=double(0)){
    returnType(double(0))
    if(hi<=lo){
      return(-Inf)
    }
    if(lo>=0){
      a <- pnorm(-lo,0,1,log.p=TRUE)
      b <- pnorm(-hi,0,1,log.p=TRUE)
    }else{
      a <- pnorm(hi,0,1,log.p=TRUE)
      b <- pnorm(lo,0,1,log.p=TRUE)
    }
    if(a-b<1e-7){
      mid <- (lo+hi)/2
      return(log(hi-lo)+dnorm(mid,0,1,log=TRUE))
    }
    return(a+log(1-exp(b-a)))
  })

#Use a uniform envelope for narrow intervals and one-sided draws for wider intervals.
pcTrunc <- nimbleFunction(
  run = function(lo=double(0),hi=double(0)){
    returnType(double(0))
    mode <- max(lo,min(hi,0))
    if((hi-lo)*(1+abs(mode))<2){
      ok <- 0
      while(ok==0){
        x <- runif(1,lo,hi)
        if(log(runif(1,0,1))<0.5*(mode-x)*(mode+x)){
          ok <- 1
        }
      }
    }else{
      ok <- 0
      while(ok==0){
        if(lo>0){
          x <- lo+drawTrunc(-lo,1,1)
        }else if(hi<0){
          x <- hi-drawTrunc(hi,1,1)
        }else{
          x <- rnorm(1,0,1)
        }
        if(x>=lo & x<=hi){
          ok <- 1
        }
      }
    }
    return(x)
  })

#Redraw one or more standardized PC scores at each site, allowing z to change.
#The last four columns per component store totals over sites for diagnostics.
pcW <- nimbleFunction(
  run = function(W=double(2),mu=double(2),Sig=double(2),seen=double(2),
                 logq=double(2),npc=integer(0)){
    returnType(double(2))
    S <- dim(W)[1]
    J <- dim(W)[2]
    out <- matrix(0,S,J+4*npc)
    out[1:S,1:J] <- W
    s <- sqrt(diag(Sig))
    R <- matrix(0,S,S)
    for(i in 1:S){
      for(k in 1:S){
        R[i,k] <- Sig[i,k]/(s[i]*s[k])
      }
    }
    eig <- eigen(R,symmetric=TRUE)
    loading <- numeric(S)
    score <- numeric(S)
    cut <- numeric(S+2)
    change <- numeric(S+2)
    mass <- numeric(S+1)
    for(r in 1:npc){
      if(is.na(eig$values[r]) | is.nan(eig$values[r]) | eig$values[r]<=0 | eig$values[r]>=Inf){
        nimStop("MSOcc latent component variance must be positive and finite.")
      }
      root <- sqrt(eig$values[r])
      for(i in 1:S){
        loading[i] <- s[i]*root*eig$vectors[i,r]
        score[i] <- eig$vectors[i,r]/(s[i]*root)
      }
      col <- J+4*(r-1)
      for(j in 1:J){
        f <- 0
        for(i in 1:S){
          f <- f+score[i]*(out[i,j]-mu[i,j])
        }
        #Detected species must stay above zero.
        lo <- -Inf
        hi <- Inf
        for(i in 1:S){
          if(seen[i,j]==1){
            if(loading[i]>0){
              lo <- max(lo,f-out[i,j]/loading[i])
            }else if(loading[i]<0){
              hi <- min(hi,f-out[i,j]/loading[i])
            }
          }
        }

        #Insert the thresholds inside (lo,hi) in order. Only species that
        #switch sides in this interval contribute to the relative weights.
        cut[1] <- lo
        n <- 1
        loglik <- 0
        for(i in 1:S){
          if(seen[i,j]==0 & loading[i]!=0){
            t0 <- f-out[i,j]/loading[i]
            if(t0>lo & t0<hi){
              n <- n+1
              h <- n
              while(h>2 & cut[h-1]>t0){
                cut[h] <- cut[h-1]
                change[h] <- change[h-1]
                h <- h-1
              }
              cut[h] <- t0
              change[h] <- logq[i,j]
              if(loading[i]<0){
                loglik <- loglik+logq[i,j]
                change[h] <- -logq[i,j]
              }
            }
          }
        }
        cut[n+1] <- hi
        best <- -Inf
        for(h in 1:n){
          if(h>1){
            loglik <- loglik+change[h]
          }
          mass[h] <- pcLogMass(cut[h],cut[h+1])+loglik
          best <- max(best,mass[h])
        }
        total <- 0
        for(h in 1:n){
          total <- total+exp(mass[h]-best)
          mass[h] <- total
        }
        pick <- runif(1,0,total)
        h <- 1
        while(h<n & pick>=mass[h]){
          h <- h+1
        }
        step.f <- pcTrunc(cut[h],cut[h+1])-f
        flips <- 0
        for(i in 1:S){
          prev <- out[i,j]
          out[i,j] <- prev+loading[i]*step.f
          if((prev>=0)!=(out[i,j]>=0)){
            flips <- flips+1
          }
        }
        out[1,col+1] <- out[1,col+1]+step.f*step.f
        out[1,col+2] <- out[1,col+2]+n
        out[1,col+3] <- out[1,col+3]+flips
        if(flips>0){
          out[1,col+4] <- out[1,col+4]+1
        }
      }
    }
    return(out)
  })
