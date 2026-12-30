#Compare the standardized state before and after the joint scale and a redraw.
source("prepMSOcc.R")
set.seed(50306)
S <- 5
J <- 40
st <- 10
K <- 3
y <- matrix(rbinom(S*J,K,0.25),S)
dat <- data.frame(x1=rnorm(J),x2=rnorm(J),x3=rnorm(J))
setup <- prepMSOcc(y,K,~x1+x2,~x3,dat,dat,collapsed=FALSE,pc.w=0,
                   interweave="none",nburnin=0,st=st)
control <- setup$control
m <- nimbleModel(NimModel,constants=setup$constants,data=setup$Nimdata,inits=setup$Niminits)
conf <- configureMCMC(m,nodes=NULL,monitors="R",enableWAIC=FALSE,print=FALSE)
addOccSamplers(conf,control)
addDetSamplers(conf,control)
mc <- buildMCMC(conf)
m$calculate()
X <- control$X.psi
rot <- rotateX(X,control$sd.beta)
logq <- logMissMSOcc(m$eta,control$K,control$site,J,FALSE,TRUE)
set.seed(811)
W <- gibbsW(m$w,m$mu.w,m$Omega,control$seen,logq,1L)
B <- drawIndependentB(W,m$Omega,m$Sigma,rot$Xrot,rot$lambda,rot$H)
rate <- tcrossprod(W-B%*%X)+diag(4*m$a)
Sigma <- speciesCov(m$Sigma,rate,J+S+1,B,control$sd.beta)[,1:S]
s <- sqrt(diag(Sigma))
old <- c(cov2cor(Sigma),B/s,W/s,(B%*%X)/s,W>0)
set.seed(811)
mc$run(1,reset=TRUE,progressBar=FALSE)
sig <- sqrt(diag(m$Sigma))
new <- c(m$R,m$beta.derived,m$w/sig,m$mu.w/sig,m$z)
err <- max(abs(old-new))
stopifnot(err<1e-8,all(sig!=s),all(m$a!=setup$Niminits$a),
          max(abs(m$Sigma%*%m$Omega-diag(S)))<1e-8,all(m$z[y>0]==1))
cat("Maximum change in standardized values",err,"\n")

#Independent prior check. Draw R first, then redraw the scale of species 1 given R.
#The resulting marginal SD divided by st should follow a half-t with 2 df.
set.seed(1971)
n <- 30000
V <- rWishart(n,S+1,diag(S))
c1 <- vapply(seq_len(n),function(i){
  V[1,1,i]*chol2inv(chol(V[,,i]))[1,1]
},numeric(1))
a <- rgamma(n,shape=0.5,rate=1/st^2)
h <- rgamma(n,shape=(S+1)/2,rate=1)
sd1 <- sqrt(2*c1*a/h)
u <- sort(2*pt(sd1/st,df=2)-1)
err <- max(abs(u-seq_len(n)/n),abs(u-(seq_len(n)-1)/n))
print(err)
stopifnot(err<0.015)
