#Multispecies probit occupancy with parameter expansion and a Huang-Wand covariance prior

library(nimble)
library(coda)
source("prepMSOcc.R")
source("sim.MSOcc.R")
source("plot.MSOcc.R")

#Data dimensions
set.seed(1123) #change this for a new set of parameters, covariates and data
S <- 5 #number of species
J <- 250 #number of sites
K <- sample(c(3,4,5),J,replace=TRUE) #number of visits to each site, shared by species

#Occupancy model. For each species, psi = pnorm(B0+B1*x1+B2*x2).
#For example, with B0=0 and B1=0.5, increasing x1 from 0 to 1 at x2=0
#increases the probability of occupancy from 0.50 to about 0.69.
mean.psi <- runif(S,0.2,0.8) #occupancy probability at x1=x2=0
B0 <- qnorm(mean.psi) #intercept on the probit scale
B1 <- rnorm(S,0,0.5) #effect of a 1 SD increase in x1, holding x2 fixed
B2 <- rnorm(S,0,0.5) #effect of a 1 SD increase in x2, holding x1 fixed
beta <- cbind(B0,B1,B2)
x1 <- scale(runif(J,-1,1))[,1] #occupancy covariate 1
x2 <- scale(runif(J,-1,1))[,1] #occupancy covariate 2
occ.formula <- ~x1+x2
occ.data <- data.frame(x1,x2)
X.psi <- makeX(occ.formula,occ.data,J) #covariates in rows, sites in columns

#Residual correlations among species on the latent probit scale, given the covariates
Ustar <- rlkj_corr_cholesky(n=1,eta=1,p=S) #eta=1 samples uniformly over correlation matrices
R <- t(Ustar)%*%Ustar #R[i,k] is the residual correlation between species i and k
sds <- rep(1,S) #residual SDs of w. With unit SDs the expanded B equals beta.

#Detection model. Given presence, p = pnorm(alpha0+alpha1*x3) on each visit.
#x3 is constant across visits to a site, so detection at least once has probability 1-(1-p)^K.
mean.p <- runif(S,0.1,0.7) #per visit detection probability at x3=0 given presence
alpha0 <- qnorm(mean.p) #detection intercept on the probit scale
alpha1 <- rnorm(S,0,0.5) #change in probit detection per 1 SD increase in x3
alpha <- cbind(alpha0,alpha1)
x3 <- scale(runif(J,-1,1))[,1] #single detection covariate
det.formula <- ~x3
det.data <- data.frame(x3)
X.p <- makeX(det.formula,det.data,J)

#Simulate data. A species occupies a site when its latent normal value w is positive.
#To simulate new observations with the same parameters, change the seed here.
#set.seed(123)
data <- sim.MSOcc(J=J,K=K,beta=beta,alpha=alpha,R=R,sds=sds,X.psi=X.psi,X.p=X.p)
data$summaries$mean.psi #expected proportion of sites occupied, averaged over covariates
data$summaries$realized.psi #realized proportion of sites occupied
rowSums(data$capture$y>0) #number of sites where each species was detected

y <- data$capture$y #species by site detection counts

##Fit Model
#model and sampler settings
scale.Sigma <- 10 #Huang-Wand prior scale for the expanded residual SDs
#With probit links, normal intercept priors with mean 0 and SD 1 give each species
#a uniform(0,1) prior on mean.psi at x1=x2=0 and on mean.p at x3=0.
sd.beta <- c(1,2,2) #prior SDs for the occupancy intercept, x1 and x2 on the probit scale
sd.alpha <- c(1,2) #prior SDs for the detection intercept and x3 on the probit scale
adapt <- 2000 #iterations to adapt proposal scales and the collapsed proposal covariance

#Configuration A proposes coefficients and then conditional regression slopes before redrawing w.
collapsed <- TRUE #FALSE uses the ordinary Gibbs sweep without either collapsed proposal
collapsed.slopes <- collapsed #set to FALSE to keep only the joint coefficient proposal
slope.scale <- 0.05 #starting multiplier for slope proposals, tuned separately for each species
slope.v.scale <- 0 #fixed proposal SD for log conditional variance, 0 keeps it fixed in the slope update
sweeps <- 1 #total species-wise sweeps through w per iteration
pc.w <- min(3,S) #leading directions of w to redraw at each site. Use 0 to skip this step.
calc.w <- FALSE #use TRUE to keep logProb_w current at every iteration

#Interweaving moves R and w together, one species at a time.
interweave <- "RW" #use "none" to skip interweaving
iw.scale <- 0.05 #starting RW multiplier, tuned by species during burnin toward 30% acceptance
iw.tries <- 5 #proposals per species per iteration when interweaving is on

#prepMSOcc calls init.data.MSOcc using only the counts and survey design.
#B and alpha start from observed occurrence and detection rates.
#w starts positive at sites with detections and negative elsewhere.
#a and Omega initialize the Huang-Wand auxiliaries and residual precision matrix.
setup <- prepMSOcc(y=y,K=K,occ.formula=occ.formula,det.formula=det.formula,
                   occ.data=occ.data,det.data=det.data,
                   sd.beta=sd.beta,sd.alpha=sd.alpha,st=scale.Sigma,
                   det.link="probit",collapsed=collapsed,sweeps=sweeps,pc.w=pc.w,calc.w=calc.w,
                   collapsed.slopes=collapsed.slopes,slope.scale=slope.scale,slope.v.scale=slope.v.scale,
                   interweave=interweave,iw.scale=iw.scale,iw.tries=iw.tries,
                   nburnin=adapt)
Niminits <- setup$Niminits
Nimdata <- setup$Nimdata
constants <- setup$constants
control <- setup$control

#set parameters to monitor
parameters <- c("beta.derived","alpha")
parameters2 <- c("R","w")

#Build the model, configure the mcmc, and compile
start.time <- Sys.time()
Rmodel <- nimbleModel(code=NimModel,constants=constants,data=Nimdata,
                      inits=Niminits)

thin <- 5 #iterations between saved draws of the occupancy and detection coefficients
thin2 <- 5 #iterations between saved draws of R and w
conf <- configureMCMC(Rmodel,monitors=parameters,thin=thin,
                      monitors2=parameters2,thin2=thin2,nodes=NULL,print=FALSE)

#update w, B, Omega and a together, including optional interweaving
addOccSamplers(conf,control)

#update probit detection coefficients at occupied sites
addDetSamplers(conf,control)

#Build and compile
Rmcmc <- buildMCMC(conf)
#runMCMC(Rmcmc,niter=10) #this will run in R, used for better debugging
Cmodel <- compileNimble(Rmodel)
Cmcmc <- compileNimble(Rmcmc,project=Rmodel)
Cmcmc$run(0) #clear the initial empty row before appending samples with reset=FALSE

#Run the model
start.time2 <- Sys.time()
Cmcmc$run(5000,reset=FALSE) #can rerun this line to add more iterations
end.time <- Sys.time()
end.time-start.time #total time for compilation, replacing samplers, and fitting
end.time-start.time2 #post-compilation run time

#Acceptance rates by species for the current phase of the chain
occ <- Cmcmc$samplerFunctions[[1]]
iter <- valueInCompiledNimbleFunction(occ,"iter")
n.update <- valueInCompiledNimbleFunction(occ,"n.update")
adapting <- iter<=adapt
if(adapting){
  message("Adaptation diagnostics through iteration ",iter," of ",adapt)
}else{
  message("Diagnostics for ",n.update," iterations after adaptation")
}

if(collapsed){
  joint.rate <- valueInCompiledNimbleFunction(occ,"accepted")/n.update
  cov.rate <- valueInCompiledNimbleFunction(occ,"cov.rate")
  print(joint.rate) #joint occupancy and detection coefficient proposals
  if(collapsed.slopes){
    slope.rate <- valueInCompiledNimbleFunction(occ,"slope.accepted")/n.update
    print(slope.rate) #collapsed slope proposals, including variance when slope.v.scale>0
  }
}else{
  cov.rate <- valueInCompiledNimbleFunction(occ,"cov.accepted")/n.update
}
print(cov.rate) #covariance proposals
if(interweave!="none"){
  if(collapsed){
    iw.rate <- valueInCompiledNimbleFunction(occ,"iw.rate")
  }else{
    n.accept <- valueInCompiledNimbleFunction(occ,"accepted")
    iw.rate <- n.accept/(iw.tries*n.update)
  }
  print(iw.rate) #interweaving proposals
}

#Directional w updates are Gibbs draws. Each row summarizes one direction across sites and iterations.
if(pc.w>0){
  totals <- valueInCompiledNimbleFunction(occ,"pc.stats")[seq_len(pc.w),,drop=FALSE]
  colnames(totals) <- c("mean.squared.jump","intervals","n.flips","site.changed")
  pc.stats <- totals/(n.update*ncol(setup$constants$X.psi))
  rownames(pc.stats) <- paste0("PC",seq_len(pc.w))
  print(pc.stats)
}

mvSamples <- as.matrix(Cmcmc$mvSamples)
mvSamples2 <- as.matrix(Cmcmc$mvSamples2)
idx.bd <- grep("beta.derived",colnames(mvSamples))
idx.alpha <- grep("alpha",colnames(mvSamples))
idx.R <- grep("R",colnames(mvSamples2))
idx.w <- grep("w",colnames(mvSamples2))

burnin <- adapt #iterations to discard before summarizing either set of samples
keep <- seq_len(nrow(mvSamples))*thin>burnin
keep2 <- seq_len(nrow(mvSamples2))*thin2>burnin

#During adaptation, plot the traces so far. Keep these draws out of posterior summaries.
plot.rows <- which(keep)
plot.rows2 <- which(keep2)
if(adapting){
  plot.rows <- seq_len(nrow(mvSamples))
  plot.rows2 <- seq_len(nrow(mvSamples2))
}

#Red lines show the simulated values. Use ask=TRUE to pause between pages.
if(length(plot.rows)>=2){
  bd <- mvSamples[plot.rows,idx.bd,drop=FALSE]
  det <- mvSamples[plot.rows,idx.alpha,drop=FALSE]

  #Occupancy at x1=x2=0. Match the intercept for each species by name.
  intercept <- match("(Intercept)",rownames(X.psi))
  pars <- paste0("beta.derived[",seq_len(S),",",intercept,"]")
  idx <- match(pars,gsub(" ","",colnames(bd),fixed=TRUE))
  if(anyNA(idx)) stop("Check the occupancy intercepts.")
  psi <- pnorm(bd[,idx,drop=FALSE])
  colnames(psi) <- paste0("psi[",seq_len(S),"]")

  truth <- list(beta.derived=data$truth$beta,alpha=data$truth$alpha,psi=mean.psi)
  plot.traces(cbind(bd,det,psi),truth=truth,iterations=plot.rows*thin,density=!adapting,ask=FALSE)
}else{
  message("Need at least two saved draws to plot the coefficients.")
}

#look at unique R's and a few w's with and without detections
if(length(plot.rows2)>=2){
  pairs.R <- paste0("R[",row(R)[upper.tri(R)],",",col(R)[upper.tri(R)],"]")
  idx <- match(pairs.R,gsub(" ","",colnames(mvSamples2),fixed=TRUE))
  if(anyNA(idx)) stop("Check the monitored correlations.")
  plot.traces(mvSamples2[plot.rows2,idx,drop=FALSE],truth=list(R=data$truth$R),
              iterations=plot.rows2*thin2,density=!adapting,ask=FALSE)

  #The expanded scale of w changes during sampling, so omit reference lines for w.
  for(sites in list(which(y>0),which(y==0))){
    if(length(sites)>0){
      cols <- idx.w[head(sites,5)]
      plot(mcmc(mvSamples2[plot.rows2,cols,drop=FALSE]),density=!adapting,ask=FALSE)
    }
  }
}else{
  message("Need at least two saved draws to plot R and w.")
}

#get point and interval estimates for correlations, compare to truth
if(!adapting && sum(keep2)>=2){
  ests2 <- matrix(colMeans(mvSamples2[keep2,idx.R]),S,S)
  HPDs2 <- array(HPDinterval(mcmc(mvSamples2[keep2,idx.R])),dim=c(S,S,2))

  par(mfrow=c(1,1),ask=FALSE)
  plot(NA,xlim=c(-1,1),ylim=c(-1,1),pch=16,xlab="True Species Correlations",ylab="Estimated Species Correlations")
  for(s1 in 1:S){
    if(s1<S){
      for(s2 in (s1+1):S){
        points(ests2[s1,s2]~R[s1,s2],pch=16)
        lines(x=c(R[s1,s2],R[s1,s2]),y=c(HPDs2[s1,s2,1],HPDs2[s1,s2,2]))
      }
    }
  }
  abline(0,1)

  #coverage of R upper triangular matrix
  covers <- HPDs2[,,1]<R&HPDs2[,,2]>R
  print(mean(covers[upper.tri(covers)]))
}else{
  message("Correlation summaries need at least two saved draws after burn-in.")
}

#Posterior plots. Select species by row number or use names matching the rows of y.
#Change selected to choose a different set of species.
selected <- seq_len(min(3,S))
if(!adapting && sum(keep)>=2){
  post <- mvSamples[keep,,drop=FALSE]

  #Compare the four methods over the same x1 gradient. Dashed lines use the simulated
  #coefficients and the same covariate settings as the estimates. Omit truth for real data.
  #The simulated x1 and x2 are independent, so some of the curves may be similar.

  #Hold x2 at its sample mean. Use at=list(x2=0) to fix it at zero instead.
  psi.mean <- plot.effects(post,setup,parameter="psi",covariate="x1",species=selected,
                           method="mean",truth=data$truth$beta)

  #Average occupancy over all observed x2 values at each x1 within each posterior draw.
  psi.marginal <- plot.effects(post,setup,parameter="psi",covariate="x1",species=selected,
                               method="marginal",truth=data$truth$beta)

  #Predict x2 from x1 and evaluate occupancy at the fitted x2 value.
  psi.predicted <- plot.effects(post,setup,parameter="psi",covariate="x1",species=selected,
                                method="predicted",truth=data$truth$beta)

  #Average over x2 given x1. The additive probit calculation assumes normal residuals.
  #Use neighbors=20 to average over the sites nearest each x1 instead.
  psi.conditional <- plot.effects(post,setup,parameter="psi",covariate="x1",species=selected,
                                  method="conditional",truth=data$truth$beta)

  #Detection on one visit given occupancy. All four methods agree when x3 is the only covariate.
  p.plot <- plot.effects(post,setup,parameter="p",covariate="x3",species=selected,
                         method="mean",overlay=TRUE,truth=data$truth$alpha)

  #Posterior means and 95% HPD intervals on the probit scale. Crosses show the true values.
  plot.coefs(post,setup,parameter="psi",covariate=c("x1","x2"),truth=data$truth$beta)
  plot.coefs(post,setup,parameter="p",species=selected,truth=data$truth$alpha)
}

#R and w can have a different thinning interval. Keep just the R draws for the heatmap.
if(!adapting && sum(keep2)>=2){
  post.R <- mvSamples2[keep2,idx.R,drop=FALSE]
  R.plot <- plot.correlations(post.R,setup) #outline pairs whose 95% HPD interval excludes zero
  #plot.correlations(post.R,setup,species=selected,highlight=FALSE)
}
