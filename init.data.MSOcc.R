#Initialize either sampler using only the observations and survey design.
#Supply data$constants and data$capture as in sim.MSOcc. Simulated truth is never used.
#Optional inits$B and inits$alpha are coefficient matrices with species in rows.
#For intercept-only beta detection, use det.link="beta" and optionally supply inits$p.
#st is the Huang-Wand prior scale for the expanded standard deviations.
init.data.MSOcc <- function(data,inits=list(),st=10){
  y <- data$capture$y
  S <- nrow(y)
  N <- ncol(y)
  K <- data$constants$K
  site <- data$constants$site
  if(is.null(site)){
    site <- seq_len(N)
  }
  if(length(K)==1){
    K <- rep(K,N)
  }
  stopifnot(is.matrix(y),is.numeric(y),S>=2,N>=2,all(is.finite(y)),all(y>=0),all(y==floor(y)),
            length(K)==N,all(is.finite(K)),all(K>=1),all(K==floor(K)),all(y<=rep(K,each=S)),
            length(site)==N,all(site %in% seq_len(N)),all(tabulate(site)>0),max(site)>=2,
            length(st)==1,is.finite(st),st>0)
  J <- max(site)
  X.psi <- data$constants$X.psi
  X.p <- data$constants$X.p
  if(is.null(X.psi)){
    X.psi <- matrix(1,1,J)
  }
  if(is.null(X.p)){
    X.p <- matrix(1,1,N)
  }
  stopifnot(is.matrix(X.psi),ncol(X.psi)==J,nrow(X.psi)>0,all(is.finite(X.psi)),
            is.matrix(X.p),ncol(X.p)==N,nrow(X.p)>0,all(is.finite(X.p)))

  #Start a species as present at any site where it was detected.
  z.init <- matrix(0,S,J)
  effort <- numeric(J)
  for(h in 1:N){
    effort[site[h]] <- effort[site[h]]+K[h]
    z.init[,site[h]] <- 1*(z.init[,site[h]]+y[,h]>0)
  }
  B.init <- inits$B
  if(is.null(B.init)){
    B.init <- matrix(0,S,nrow(X.psi))
    for(i in 1:S){
      #Use observed occurrence to start the probit regression.
      #For constant or separated responses start with a smoothed intercept and zero slopes.
      n <- sum(z.init[i,])
      if(all(X.psi[1,]==1)){
        B.init[i,1] <- qnorm((n+0.5)/(J+1))
      }
      if(n>0 && n<J){
        fit <- try(suppressWarnings(glm(z.init[i,] ~ t(X.psi)-1,family=binomial(link="probit"))),
                   silent=TRUE)
        if(!inherits(fit,"try-error") && fit$converged && all(is.finite(fit$coefficients)) &&
           max(abs(fit$linear.predictors))<8){
          B.init[i,] <- fit$coefficients
        }
      }
    }
  }

  #Use all visits to sites with detections to start the detection intercept.
  det.link <- data$constants$det.link
  if(is.null(det.link)){
    det.link <- "probit"
  }
  if(!det.link %in% c("beta","probit","logit")) stop("Check detection link")
  p.init <- (rowSums(y)+0.5)/(as.numeric(z.init%*%effort)+1)
  if(det.link=="beta"){
    if(nrow(X.p)!=1 || !all(X.p==1)) stop("Beta detection requires an intercept only")
    if(!is.null(inits$alpha)) stop("Use inits$p for beta detection")
    if(!is.null(inits$p)){
      p.init <- inits$p
    }
    stopifnot(is.numeric(p.init),length(p.init)==S,all(p.init>0),all(p.init<1))
  }else{
    if(!is.null(inits$p)) stop("Use inits$alpha for detection regression")
    alpha.init <- inits$alpha
    if(is.null(alpha.init)){
      alpha.init <- matrix(0,S,nrow(X.p))
      if(all(X.p[1,]==1)){
        if(det.link=="logit"){
          alpha.init[,1] <- qlogis(p.init)
        }else{
          alpha.init[,1] <- qnorm(p.init)
        }
      }
    }
    stopifnot(is.matrix(alpha.init),nrow(alpha.init)==S,ncol(alpha.init)==nrow(X.p),
              all(is.finite(alpha.init)))
  }
  stopifnot(is.matrix(B.init),nrow(B.init)==S,ncol(B.init)==nrow(X.psi),all(is.finite(B.init)))

  #Start with independent unit variance residuals and draw w on the correct side of zero.
  mu.init <- B.init%*%X.psi
  w.init <- matrix(0,S,J)
  for(i in 1:S){
    for(j in 1:J){
      if(z.init[i,j]==1){
        w.init[i,j] <- truncnorm::rtruncnorm(1,mean=mu.init[i,j],sd=1,a=0)
      }else{
        w.init[i,j] <- truncnorm::rtruncnorm(1,mean=mu.init[i,j],sd=1,b=0)
      }
    }
  }

  #Initialize the Huang-Wand auxiliaries and precision matrix given the starting residuals.
  nu <- 2
  a.init <- rgamma(S,shape=(nu+S)/2,rate=1/st^2+nu)
  crossProdMat <- crossprod(t(w.init-mu.init))
  Omega.init <- rWishart(1,df=nu+S-1+J,
                         Sigma=chol2inv(chol(2*nu*diag(a.init)+crossProdMat)))[,,1]
  out <- list(y=y,z=z.init,effort=effort,B=B.init,w=w.init,a=a.init,Omega=Omega.init)
  if(det.link=="beta"){
    out$p <- p.init
  }else{
    out$alpha <- alpha.init
  }
  return(out)
}
