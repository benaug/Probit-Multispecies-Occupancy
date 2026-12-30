#Gibbs. Update z and w together, one species at a time within each site
gibbsW <- nimbleFunction(
  run = function(w=double(2),mu=double(2),Omega=double(2),
                 seen=double(2),logq=double(2),sweeps=integer(0)){
    returnType(double(2))
    S <- dim(w)[1]
    J <- dim(w)[2]
    sd.w <- numeric(S)
    C <- matrix(0,S,S)
    for(i in 1:S){
      sd.w[i] <- 1/sqrt(Omega[i,i])
      for(k in 1:S){
        if(i!=k){
          C[i,k] <- -Omega[i,k]/Omega[i,i]
        } 
      }
    }
    for(j in 1:J){
      for(b in 1:sweeps){
        for(i in 1:S){
          m <- mu[i,j]
          for(k in 1:S){
            m <- m + C[i,k]*(w[k,j]-mu[k,j])
          } 
          side <- 1
          if(seen[i,j]==0){
            #log odds of occupancy given w[-i,j] and no detections
            u <- m/sd.w[i]
            odds <- pnorm(u,0,1,log.p=TRUE)-pnorm(-u,0,1,log.p=TRUE)+logq[i,j]
            if(runif(1,0,1)>ilogit(odds)){
              side <- -1
            }
          }
          w[i,j] <- drawTrunc(m,sd.w[i],side)
        }
      }
    }
    return(w)
  })
