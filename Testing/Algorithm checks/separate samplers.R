#Separate updates to check the combined occupancy sampler. Source prepMSOcc.R first.
wSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    S <- control$S
    J <- control$J
    site <- control$site
    K <- control$K
    seen <- control$seen
    beta.p <- control$beta.p
    probit.p <- control$probit.p
    sweeps <- control$sweeps
    calcNodes <- model$getDependencies(target)
  },
  run = function(){
    logq <- logMissMSOcc(model$eta,K,site,J,beta.p,probit.p)
    model$w <<- gibbsW(model$w,model$mu.w,model$Omega,seen,logq,sweeps)
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list(reset = function(){
  })
)

independentSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    X <- control$X.psi
    S <- control$S
    J <- ncol(X)
    P <- nrow(X)
    #explicit dimensions keep length-one vectors from becoming scalars in nimble
    sd.beta <- as.array(as.numeric(control$sd.beta))
    rot <- rotateX(X,control$sd.beta)
    H <- rot$H
    Xrot <- rot$Xrot
    lambda <- as.array(rot$lambda)
    rate0 <- 1/control$st^2
    calcNodes <- model$getDependencies(target)
  },
  run = function(){
    W <- model$w
    Om <- model$Omega
    B.new <- drawIndependentB(W,Om,model$Sigma,Xrot,lambda,H)
    E <- W-B.new %*% X
    rate <- E %*% t(E)
    for(i in 1:S){
      rate[i,i] <- rate[i,i]+4*model$a[i]
    } 
    draw <- speciesCov(model$Sigma,rate,J+S+1,B.new,sd.beta)
    Om <- scaledInverse(draw[1:S,1:S])
    #Apply the scale change before the separate interweaving sampler runs.
    g <- numeric(S)
    for(i in 1:S){
      model$a[i] <<- rgamma(1,shape=0.5,rate=rate0)
      h <- rgamma(1,shape=(S+1)/2,rate=1)
      g[i] <- sqrt(2*model$a[i]*Om[i,i]/h)
    }
    for(i in 1:S){
      W[i,1:J] <- W[i,1:J]*g[i]
      B.new[i,1:P] <- B.new[i,1:P]*g[i]
      for(k in 1:S){
        Om[i,k] <- Om[i,k]/(g[i]*g[k])
      }
    }
    model$B <<- B.new
    model$w <<- W
    model$Omega <<- Om
    model$calculate(calcNodes)
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list(reset = function(){
  })
)
