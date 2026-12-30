library(nimble)
source("init.data.MSOcc.R")
source("NimbleSamplers Probit MSOcc B.R")
source("NimbleFunctions Probit MSOcc.R")
source("NimbleSampler Probit MSOcc Gibbs.R")
source("NimbleSampler Probit MSOcc collapsed.R")
source("NimbleModel Probit MSOcc PXDA.R")
source("NimbleFunctions Probit MSOcc directional.R")
source("NimbleSampler Probit MSOcc interweave.R")

#keep the design matrices in the same orientation as the covariate test script
makeX <- function(form,data,n){
  if(!inherits(form,"formula") || length(form)!=2) stop("Use one-sided formulas")
  if(is.null(data)){
    data <- data.frame(row.names=seq_len(n))
  }
  if(nrow(data)!=n) stop("Wrong number of rows in covariate data")
  mf <- model.frame(form,data=data,na.action=na.fail)
  if(!is.null(model.offset(mf))) stop("Offsets are not supported")
  X <- t(model.matrix(form,mf))
  if(ncol(X)!=n || !nrow(X) || any(!is.finite(X))) stop("Check design matrix")
  X
}

#Independent normal priors. Formulas without an intercept get SD 2 for every coefficient.
priorSD <- function(X,s){
  if(is.null(s)){
    s <- rep(2,nrow(X))
    s[rownames(X)=="(Intercept)"] <- 1
  }else if(length(s)==1){
    s <- rep(s,nrow(X))
  }
  stopifnot(is.numeric(s),length(s)==nrow(X),all(is.finite(s)),all(s>0))
  return(as.numeric(s))
}

#y is S x J counts or S x N observations with site[h] giving the site for observation h
#K is the number of visits in each count. For individual visits use K=1
prepMSOcc <- function(y,K=1,occ.formula=~1,det.formula=~1,occ.data=NULL,det.data=NULL,
                     site=seq_len(ncol(y)),det.link=c("probit","logit","beta","auto"),
                     st=10,sd.beta=NULL,sd.alpha=NULL,nburnin=2000,
                     collapsed=TRUE,sweeps=1,pc.w=min(3,nrow(y)),calc.w=FALSE,
                     interweave=c("RW","none"),iw.scale=0.05,iw.tries=5,inits=list(),
                     collapsed.slopes=collapsed,slope.scale=0.05,slope.v.scale=0){
  stopifnot(is.logical(calc.w),length(calc.w)==1,!is.na(calc.w))
  interweave <- match.arg(interweave)
  stopifnot(is.numeric(iw.scale),length(iw.scale)==1,is.finite(iw.scale),iw.scale>0)
  det.link <- match.arg(det.link)
  stopifnot(is.logical(collapsed),length(collapsed)==1,!is.na(collapsed))
  stopifnot(is.logical(collapsed.slopes),length(collapsed.slopes)==1,!is.na(collapsed.slopes))
  if(collapsed.slopes && !collapsed) stop("Use collapsed=TRUE for the collapsed slope proposal")
  stopifnot(is.numeric(slope.scale),length(slope.scale)==1,is.finite(slope.scale),slope.scale>0)
  stopifnot(is.numeric(slope.v.scale),length(slope.v.scale)==1,is.finite(slope.v.scale),slope.v.scale>=0)
  if(slope.v.scale>0 && !collapsed.slopes) stop("Use collapsed.slopes=TRUE to propose the conditional variance")
  stopifnot(is.matrix(y),nrow(y)>=2,ncol(y)>=2)
  S <- nrow(y)
  N <- ncol(y)
  stopifnot(length(pc.w)==1,pc.w<=S)
  if(length(K)==1){
    K <- rep(K,N)
  }
  stopifnot(length(site)==N,all(site %in% seq_len(N)))
  site <- as.integer(site)
  J <- max(site)
  for(x in list(sweeps,iw.tries,pc.w,nburnin)){
    stopifnot(length(x)==1,is.finite(x),x==floor(x),x>=0)
  }
  stopifnot(length(st)==1,is.finite(st),st>0)
  stopifnot(sweeps>=1,iw.tries>=1)
  X.psi <- makeX(occ.formula,occ.data,J)
  X.p <- makeX(det.formula,det.data,N)
  P <- nrow(X.psi)
  Q <- nrow(X.p)
  sd.beta <- priorSD(X.psi,sd.beta)
  sd.alpha <- priorSD(X.p,sd.alpha)

  #Keep the detection model the same when switching the collapsed proposal on or off.
  if(det.link=="auto"){
    det.link <- "probit"
  }
  beta.p <- det.link=="beta"
  if(beta.p && collapsed) stop("Use collapsed=FALSE for the conjugate beta update of p")
  if(beta.p && !identical(rownames(X.p),"(Intercept)")) stop("Use det.formula=~1 for the beta update")
  if(beta.p && sd.alpha!=1) stop("The beta update has a fixed uniform prior on p")
  probit.p <- det.link!="logit"

  #Initialize from the counts and survey design. Only stochastic nodes go in Niminits.
  design <- list(K=K,site=site,X.psi=X.psi,X.p=X.p,det.link=det.link)
  data <- list(constants=design,capture=list(y=y))
  nimbuild <- init.data.MSOcc(data=data,inits=inits,st=st)
  Niminits <- nimbuild[c("B","w","a","Omega")]
  A.data <- matrix(0,S,S)
  diag(A.data) <- NA
  constants <- list(S=S,J=J,P=P,N=N,K=K,site=site,X.psi=X.psi,
                    st=st,sd.beta=sd.beta,beta.p=beta.p)
  if(beta.p){
    Niminits$p <- nimbuild$p
  }else{
    Niminits$alpha <- nimbuild$alpha
    constants <- c(constants,list(Q=Q,X.p=X.p,sd.alpha=sd.alpha,probit.p=probit.p))
  }

  control <- list(calc.w=calc.w,pc.w=as.integer(pc.w),
                  collapsed.slopes=collapsed.slopes,slope.scale=slope.scale,slope.v.scale=slope.v.scale,
                  collapsed=collapsed,S=S,J=J,K=as.integer(K),site=site,seen=nimbuild$z,
                  effort=nimbuild$effort,
                  detected=rowSums(y),X.psi=X.psi,X.p=X.p,st=st,sd.beta=sd.beta,
                  sd.alpha=sd.alpha,beta.p=beta.p,probit.p=probit.p,
                  gibbs=TRUE,
                  interweave=interweave,iw.scale=iw.scale,iw.tries=as.integer(iw.tries),
                  sweeps=as.integer(sweeps),adapt=nburnin)
  #Retain the formulas and original covariates for predictions outside NIMBLE.
  list(constants=constants,Nimdata=list(y=y,A=A.data),Niminits=Niminits,
       control=control,sampler="gibbs",occ.formula=occ.formula,det.formula=det.formula,
       occ.data=occ.data,det.data=det.data)
}

#Choose the detection sampler from the design and link supplied to prepMSOcc.
addDetSamplers <- function(conf,control){
  if(control$beta.p){
    conf$addSampler(target="p",type=pSampler,control=control)
  }else if(control$probit.p){
    conf$addSampler(target="alpha",type=alphaSampler,control=control)
  }else{
    #Joint random walk for the logit detection coefficients of each species
    X.p <- control$X.p
    Q <- nrow(X.p)
    prec <- tcrossprod(X.p*rep(sqrt(control$K),each=Q))+diag(1/control$sd.alpha^2,Q)
    propCov <- chol2inv(chol(prec))
    for(i in 1:control$S){
      conf$addSampler(target=paste0("alpha[",i,",1:",Q,"]"),type="RW_block",
                      control=list(propCov=propCov),silent=TRUE)
    }
  }
  invisible(NULL)
}
