#Check fast and full calculation with a partial run, continuation and reset.
#Small examples include collapsed updates and logit RW_block.
source("prepMSOcc.R")
y <- rbind(c(0,2,1,0,1,0,0,0),c(0,0,1,2,0,0,2,1))
det <- data.frame(x=seq(-1,1,length.out=ncol(y)))
check <- function(link,collapsed,calc.w){
  set.seed(222)
  a <- prepMSOcc(y,K=2,det.formula=~x,det.data=det,det.link=link,
                 collapsed=collapsed,calc.w=calc.w,nburnin=4)
  m <- nimbleModel(NimModel,constants=a$constants,data=a$Nimdata,inits=a$Niminits)
  conf <- configureMCMC(m,nodes=NULL,enableWAIC=FALSE,print=FALSE,
                        monitors=c("w","B","Omega","R","alpha","z","a"))
  addOccSamplers(conf,a$control)
  addDetSamplers(conf,a$control)
  mc <- buildMCMC(conf)
  set.seed(3321)
  #Use the test script's first call and append across the adaptation boundary.
  mc$run(0,reset=TRUE,progressBar=FALSE)
  mc$run(5,reset=FALSE,progressBar=FALSE)
  #Detection log probabilities must be current even when w densities are skipped.
  lp <- m$getLogProb("y")
  stopifnot(is.finite(lp),abs(lp-m$calculate("y"))<1e-8)
  #Continue without refreshing the latent log densities.
  mc$run(7,reset=FALSE,progressBar=FALSE)
  if(!calc.w){
    m$calculate("w")
  }
  lp <- m$getLogProb()
  stopifnot(is.finite(lp),abs(lp-m$calculate())<1e-7,all(diag(m$A)==4*m$a))
  s <- as.matrix(mc$mvSamples)
  stopifnot(nrow(s)==12,all(is.finite(s)))
  set.seed(3321)
  again <- runMCMC(mc,niter=12,inits=a$Niminits,progressBar=FALSE)
  stopifnot(max(abs(s-again))<1e-8)
  s
}
for(link in c("probit","logit")){
  for(collapsed in c(FALSE,TRUE)){
    s <- check(link,collapsed,TRUE)
    fast <- check(link,collapsed,FALSE)
    stopifnot(identical(s,fast))
    cat(link,"collapsed",collapsed,"passed\n")
  }
}
