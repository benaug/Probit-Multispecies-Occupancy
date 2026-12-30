#Run from project directory. Set compile=FALSE for a quick check in R.
source("prepMSOcc.R")
compile <- TRUE
set.seed(1776)
S <- 3
J <- 20
K <- sample(2:4,J,replace=TRUE)
occ.data <- data.frame(x=runif(J,-1,1),habitat=factor(rep(1:2,J/2)))
site <- rep(1:J,K)
det.data <- data.frame(temp=rnorm(sum(K)))
z <- matrix(rbinom(S*J,1,0.6),S,J)
y <- z[,site]*matrix(rbinom(S*sum(K),1,0.4),S)
counts <- t(rowsum(t(y),site))

#Check both the model values and cached log probabilities
checkFit <- function(setup,y,site,P,Q){
  control <- setup$control
  if(control$beta.p){
    parameters <- c("beta.derived","p","R")
  }else{
    parameters <- c("beta.derived","alpha","R")
  }
  Rmodel <- nimbleModel(code=NimModel,constants=setup$constants,data=setup$Nimdata,
                        inits=setup$Niminits)
  if(!is.finite(Rmodel$calculate())) stop("Check initial values")
  conf <- configureMCMC(Rmodel,monitors=parameters,nodes=NULL,enableWAIC=FALSE,print=FALSE)
  addOccSamplers(conf,control)
  addDetSamplers(conf,control)
  Rmcmc <- buildMCMC(conf)
  if(compile){
    m <- compileNimble(Rmodel)
    mc <- compileNimble(Rmcmc,project=Rmodel)
  }else{
    m <- Rmodel
    mc <- Rmcmc
  }
  samples <- runMCMC(mc,niter=150,nburnin=50)
  #NIMBLE saves all entries of R when we monitor the correlation matrix.
  stopifnot(nrow(samples)==100,ncol(samples)==S*P+S*Q+S^2,
            all(is.finite(samples)),all(m$z==1*(m$w>=0)),
            all(m$z[,site][y>0]==1),all(diag(m$A)==4*m$a),
            max(abs(m$Sigma%*%m$Omega-diag(S)))<1e-7,
            max(abs(m$R-cov2cor(m$Sigma)))<1e-7,
            max(abs(m$beta.derived-m$B/sqrt(diag(m$Sigma))))<1e-7)
  if(!control$calc.w){
    m$calculate("w")
  }
  old <- m$getLogProb()
  new <- m$calculate()
  stopifnot(is.finite(new),abs(old-new)<1e-6)
  print(colMeans(samples))
}

#Check the prior SDs for an intercept only, no intercept and user-supplied SDs
stopifnot(identical(priorSD(makeX(~1,NULL,J),NULL),1),
          identical(priorSD(makeX(~0+x,occ.data,J),NULL),2),
          identical(priorSD(makeX(~x,occ.data,J),1),c(1,1)),
          identical(priorSD(makeX(~x,occ.data,J),c(1,0.5)),c(1,0.5)))

#Gibbs, intercepts only
setup <- prepMSOcc(counts,K,det.link="beta",collapsed=FALSE,nburnin=50)
checkFit(setup,counts,1:J,1,1)

#Individual visits with occupancy and detection covariates
setup <- prepMSOcc(y,site=site,occ.formula=~x*habitat,det.formula=~temp,
                   occ.data=occ.data,det.data=det.data,nburnin=50)
stopifnot(identical(setup$control$sd.beta,c(1,2,2,2)),identical(setup$control$sd.alpha,c(1,2)))
checkFit(setup,y,site,4,2)

#Site-level binomial counts with logit detection
setup <- prepMSOcc(counts,K,det.formula=~x,det.data=occ.data,det.link="logit",
                   nburnin=50)
checkFit(setup,counts,1:J,1,2)
