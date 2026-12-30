#Compare the combined occupancy update with the same steps run as separate samplers.
#Run from the project directory. Add "compiled" to check the compiled version.
source("prepMSOcc.R")
source("Testing/Algorithm checks/separate samplers.R")
args <- commandArgs(TRUE)
compiled <- "compiled" %in% args

checkCombined <- function(iw,visits){
  set.seed(163)
  S <- 3
  J <- 12
  y <- matrix(rbinom(S*J*3,1,0.25),S)
  y[1,] <- 0
  y[2,1:J] <- 1
  site <- rep(1:J,3)
  if(visits){
    occ.data <- data.frame(x=rnorm(J))
    det.data <- data.frame(x=rnorm(length(site)))
    a <- prepMSOcc(y,site=site,occ.formula=~x,det.formula=~x,
                   occ.data=occ.data,det.data=det.data,collapsed=FALSE,pc.w=0,
                   interweave=iw,iw.tries=2,calc.w=TRUE,nburnin=5)
  }else{
    counts <- t(rowsum(t(y),site))
    a <- prepMSOcc(counts,K=3,det.link="beta",collapsed=FALSE,pc.w=0,
                   interweave=iw,iw.tries=2,calc.w=TRUE,nburnin=5)
  }
  control <- a$control
  makeChain <- function(combined){
    m <- nimbleModel(NimModel,constants=a$constants,data=a$Nimdata,inits=a$Niminits)
    conf <- configureMCMC(m,monitors=c("w","Omega","a","B","R","z","mu.w"),
                          nodes=NULL,enableWAIC=FALSE,print=FALSE)
    if(combined){
      addOccSamplers(conf,control)
    }else{
      conf$addSampler(target="w",type=wSampler,control=control)
      conf$addSampler(target=c("Omega","B","a","w"),type=independentSampler,control=control)
      if(iw!="none"){
        conf$addSampler(target=c("Omega","B","w"),type=interweaveSampler,control=control)
      }
    }
    addDetSamplers(conf,control)
    mc <- buildMCMC(conf)
    if(compiled){
      cm <- compileNimble(m)
      mc <- compileNimble(mc,project=m)
      m <- cm
    }
    set.seed(3800)
    mc$run(12,reset=TRUE,progressBar=FALSE)
    mc$run(8,reset=FALSE,progressBar=FALSE)
    x <- as.matrix(mc$mvSamples)
    lp <- m$getLogProb()
    stopifnot(nrow(x)==20,all(is.finite(x)),is.finite(lp),abs(lp-m$calculate())<1e-6,
              all(m$z[control$seen==1]==1),all(m$z==(m$w>=0)),
              max(abs(m$Sigma%*%m$Omega-diag(S)))<1e-7)
    #A fresh run must reset the proposal scales.
    set.seed(3800)
    restored <- runMCMC(mc,niter=20,inits=a$Niminits,progressBar=FALSE)
    stopifnot(max(abs(x-restored))<1e-7)
    x
  }
  combined <- makeChain(TRUE)
  separate <- makeChain(FALSE)
  err <- max(abs(combined-separate))
  cat("Gibbs",iw,"visits",visits,"maximum difference",err,"\n")
  stopifnot(err<1e-7)
}
checkCombined("RW",TRUE)
checkCombined("none",FALSE)
