#Run from the project directory. Initialization uses observations and design only.
source("sim.MSOcc.R")
source("prepMSOcc.R")
set.seed(1123)

checkInit <- function(data){
  observed <- data[c("constants","capture")]
  set.seed(145)
  nimbuild <- init.data.MSOcc(data=observed)
  set.seed(145)
  stopifnot(identical(nimbuild,init.data.MSOcc(data=data)))
  seen <- 1*(t(rowsum(t(data$capture$y),data$constants$site))>0)
  stopifnot(all(is.finite(unlist(nimbuild))),all(nimbuild$z==seen),
            all((nimbuild$w>0)==seen),all(nimbuild$a>0),all(diag(chol(nimbuild$Omega))>0))
  return(nimbuild)
}

#Intercepts only, unequal residual SDs and a common number of visits
R <- matrix(c(1,-0.5,-0.5,1),2)
data <- sim.MSOcc(J=30,K=3,beta=qnorm(c(0.3,0.7)),alpha=qnorm(c(0.5,0.2)),
                  R=R,sds=c(1,2))
stopifnot(all(data$capture$y<=3*data$truth$z),
          max(abs(data$summaries$mean.psi-c(0.3,0.7)))<1e-12,
          max(abs(data$summaries$p-c(0.5,0.2)))<1e-12,
          max(abs(cov2cor(data$truth$Sigma)-R))<1e-12)
nimbuild <- checkInit(data)

#One species is never detected and the other is detected at every site.
data$capture$y[1,] <- 0
data$capture$y[2,] <- 3
nimbuild <- checkInit(data)
stopifnot(all(nimbuild$w[1,]<0),all(nimbuild$w[2,]>0))

#The fitted model should use the same starting values and draw them only once.
for(link in c("beta","probit","logit")){
  data$constants$det.link <- link
  set.seed(27)
  direct <- init.data.MSOcc(data)
  seed <- .Random.seed
  set.seed(27)
  setup <- prepMSOcc(data$capture$y,K=3,det.link=link,collapsed=link!="beta")
  stopifnot(identical(seed,.Random.seed),identical(setup$control$seen,direct$z),
            identical(setup$control$effort,direct$effort),
            identical(setup$Niminits,direct[names(setup$Niminits)]))
  if(link=="beta"){
    stopifnot(is.null(setup$Niminits$alpha),all(setup$Niminits$p>0),all(setup$Niminits$p<1))
  }else{
    stopifnot(is.null(setup$Niminits$p),all(is.finite(setup$Niminits$alpha)))
  }
}

#A missing site can occur in the middle or at the end of the site numbers.
for(site in list(c(1,1,3),c(1,1,2))){
  bad <- try(sim.MSOcc(J=3,K=1,beta=c(0,0),alpha=c(0,0),R=R,site=site),silent=TRUE)
  stopifnot(inherits(bad,"try-error"))
}

#Visit-level detection covariates with observations out of site order
J <- 20
site <- sample(rep(1:J,each=3))
X.psi <- rbind(1,rnorm(J))
X.p <- rbind(1,rnorm(length(site)))
beta <- cbind(c(0.5,0),c(0.25,-0.5))
alpha <- cbind(c(-1,0),c(0,1))
data <- sim.MSOcc(J=J,K=1,beta=beta,alpha=alpha,R=R,site=site,
                  X.psi=X.psi,X.p=X.p,det.link="logit")
stopifnot(all(data$capture$y<=data$truth$z[,site]),
          all(data$summaries$p==plogis(alpha%*%X.p)))
nimbuild <- checkInit(data)
inits <- list(B=beta,alpha=alpha)
nimbuild <- init.data.MSOcc(data=data,inits=inits)
stopifnot(identical(nimbuild$B,beta),identical(nimbuild$alpha,alpha))
setup <- prepMSOcc(data$capture$y,site=site,occ.formula=~x,det.formula=~x,
                   occ.data=data.frame(x=X.psi[2,]),det.data=data.frame(x=X.p[2,]),
                   det.link="logit",inits=inits)
stopifnot(identical(setup$Niminits$B,beta),identical(setup$Niminits$alpha,alpha),
          identical(setup$control$seen,nimbuild$z),all(setup$control$effort==3))
cat("Simulation and initialization checks passed\n")
