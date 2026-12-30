#Fit a two-species model using every default, including the cap on the directions of w.
source("prepMSOcc.R")
set.seed(5183)
y <- matrix(rbinom(80,1,0.3),2)
a <- prepMSOcc(y)
control <- a$control
stopifnot(a$sampler=="gibbs",control$collapsed,control$collapsed.slopes,control$gibbs,control$sweeps==1,
          !control$calc.w,control$pc.w==2,control$interweave=="RW",control$iw.tries==5,
          control$iw.scale==0.05,control$slope.scale==0.05,control$slope.v.scale==0,control$probit.p,!control$beta.p,
          control$sd.alpha==1,control$sd.beta==1,control$adapt==2000)
b <- prepMSOcc(rbind(y,y),collapsed=FALSE,sd.alpha=2)
stopifnot(b$control$pc.w==3,!b$control$collapsed,!b$control$collapsed.slopes,
          !b$control$beta.p,b$control$sd.alpha==2)
previous <- prepMSOcc(y,collapsed.slopes=FALSE)
stopifnot(previous$control$collapsed,!previous$control$collapsed.slopes)
m <- nimbleModel(NimModel,constants=a$constants,data=a$Nimdata,inits=a$Niminits)
conf <- configureMCMC(m,nodes=NULL,monitors=c("beta.derived","alpha","R"),print=FALSE)
addOccSamplers(conf,control)
addDetSamplers(conf,control)
mc <- buildMCMC(conf)
compiled <- compileNimble(m,mc)
s <- runMCMC(compiled$mc,niter=10000,nburnin=control$adapt,progressBar=FALSE)
stopifnot(nrow(s)==8000,all(is.finite(s)),all(abs(s[,grep("^R",colnames(s))])<=1+1e-10),
          all(compiled$m$w[y>0]>=0),is.finite(compiled$m$calculate()))
#Check the collapsed slopes, covariance and interweaving moves and both directions of w.
occ <- compiled$mc$samplerFunctions[[1]]
n.update <- valueInCompiledNimbleFunction(occ,"n.update")
slope.rate <- valueInCompiledNimbleFunction(occ,"slope.accepted")/n.update
cov.rate <- valueInCompiledNimbleFunction(occ,"cov.rate")
iw.rate <- valueInCompiledNimbleFunction(occ,"iw.rate")
pc <- valueInCompiledNimbleFunction(occ,"pc.stats")
stopifnot(n.update==nrow(s),length(slope.rate)==2,all(slope.rate>0 & slope.rate<1),
          length(cov.rate)==2,all(cov.rate>0 & cov.rate<=1),
          length(iw.rate)==2,all(iw.rate>0 & iw.rate<1),all(pc[,1]>0),
          all(pc[,2]>=n.update*ncol(y)),all(pc[,4]<=n.update*ncol(y)))
cat("Two-species default fit passed with",nrow(s),"post-burnin draws\n")
