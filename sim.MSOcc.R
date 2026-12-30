#Simulate correlated probit occupancy and binomial detections.
#beta and alpha have species in rows. Their columns match the rows of X.psi and X.p.
#R is the correlation matrix of latent occupancy residuals after accounting for X.psi.
#K gives visits per count. Use K=1 and repeat site numbers for visit-specific X.p.
#Include at least one observation for every site from 1 to J.
sim.MSOcc <- function(J,K,beta,alpha,R,X.psi=matrix(1,1,J),site=seq_len(J),
                      X.p=matrix(1,1,length(site)),sds=rep(1,nrow(R)),det.link="probit"){
  S <- nrow(R)
  N <- length(site)
  if(length(K)==1){
    K <- rep(K,N)
  }
  if(is.null(dim(beta))){
    beta <- matrix(beta,ncol=1)
  }
  if(is.null(dim(alpha))){
    alpha <- matrix(alpha,ncol=1)
  }
  if(!det.link %in% c("probit","logit")) stop("Use probit or logit detection.")
  stopifnot(is.matrix(R),S>=2,ncol(R)==S,all(is.finite(R)),isSymmetric(unname(R)),
            all(abs(diag(R)-1)<1e-8),length(sds)==S,all(is.finite(sds)),all(sds>0),
            length(J)==1,is.finite(J),J>=2,J==floor(J),N>=J,
            is.numeric(site),all(site %in% seq_len(J)),
            length(K)==N,all(is.finite(K)),all(K>=1),all(K==floor(K)),
            is.matrix(beta),is.matrix(alpha),nrow(beta)==S,nrow(alpha)==S,
            is.matrix(X.psi),ncol(X.psi)==J,nrow(X.psi)==ncol(beta),nrow(X.psi)>0,
            is.matrix(X.p),ncol(X.p)==N,nrow(X.p)==ncol(alpha),nrow(X.p)>0,
            all(is.finite(beta)),all(is.finite(alpha)),all(is.finite(X.psi)),all(is.finite(X.p)))
  if(any(tabulate(site,nbins=J)==0)) stop("Include at least one observation for each site from 1 to J.")
  if(inherits(try(chol(R),silent=TRUE),"try-error")) stop("R must be positive definite.")

  #sds change the scale of w and B together, leaving occupancy probabilities unchanged
  D <- diag(sds)
  Sigma <- D%*%R%*%D
  B <- beta*sds
  mu.w <- B%*%X.psi
  psi <- pnorm(mu.w/sds)
  w <- z <- matrix(0,S,J)
  for(j in 1:J){
    w[,j] <- mvtnorm::rmvnorm(1,mean=mu.w[,j],sigma=Sigma)[1,]
    z[,j] <- 1*(w[,j]>0)
  }

  #p is the probability of detection on one visit given the species is present
  if(det.link=="probit"){
    p <- pnorm(alpha%*%X.p)
  }else{
    p <- plogis(alpha%*%X.p)
  }
  y <- matrix(0,S,N)
  for(i in 1:S){
    for(h in 1:N){
      y[i,h] <- rbinom(1,K[h],z[i,site[h]]*p[i,h])
    }
  }

  constants <- list(S=S,J=J,K=K,site=site,X.psi=X.psi,X.p=X.p,det.link=det.link)
  truth <- list(beta=beta,B=B,alpha=alpha,R=R,sds=sds,Sigma=Sigma,mu.w=mu.w,w=w,z=z)
  capture <- list(y=y)
  summaries <- list(psi=psi,p=p,mean.psi=rowMeans(psi),realized.psi=rowMeans(z))
  out <- list(constants=constants,truth=truth,capture=capture,summaries=summaries)
  return(out)
}
