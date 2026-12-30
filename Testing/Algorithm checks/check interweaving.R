#Compare each sweep to a separate full-density MH calculation with the same random numbers.
#Run from the project directory. For the compiled check use Rscript "Testing/Algorithm checks/check interweaving.R" compiled
source("prepMSOcc.R")
compiled <- "compiled" %in% commandArgs(TRUE)
set.seed(1234)
S <- 3
J <- 9
P <- 2
y <- matrix(0,S,J)
diag(y) <- 1
dat <- data.frame(x=seq(-1,1,length.out=J))

#Rebuild Sigma from the regression, invert it and evaluate the full NIMBLE model.
#The Jacobian from (C,v,b) to Omega is constant for fixed C,v. The w move is a
#translation, while rescaling row i of B contributes mult^P.
reference <- function(m,scale,tries){
  lp <- m$calculate()
  accepted <- numeric(S)
  for(i in 1:S){
    for(h in 1:tries){
      Om <- m$Omega
      B <- m$B
      W <- m$w
      Sig <- solve(Om)
      C <- Sig[-i,-i]
      b <- solve(C,Sig[-i,i])
      v <- as.numeric(Sig[i,i]-crossprod(b,C%*%b))
      E <- W-m$mu.w
      residual <- E[i,]-as.numeric(b%*%E[-i,])
      prop <- b+scale*rnorm(S-1,0,sqrt(v/diag(C)))
      newSig <- Sig
      newSig[-i,i] <- newSig[i,-i] <- as.numeric(C%*%prop)
      newSig[i,i] <- v+sum(prop*newSig[-i,i])
      mult <- sqrt(newSig[i,i]/Sig[i,i])
      Bnew <- B
      Bnew[i,] <- mult*B[i,]
      Wnew <- W
      Wnew[i,] <- mult*m$mu.w[i,]+as.numeric(prop%*%E[-i,])+residual
      m$Omega <- solve(newSig)
      m$B <- Bnew
      m$w <- Wnew
      lp.new <- m$calculate()
      logMHR <- lp.new-lp+P*log(mult)
      if(log(runif(1))<logMHR){
        lp <- lp.new
        accepted[i] <- accepted[i]+1
      }else{
        m$Omega <- Om
        m$B <- B
        m$w <- W
        m$calculate()
      }
    }
  }
  accepted
}

check <- function(){
  sc <- 0.38
  tries <- 2L
  a <- prepMSOcc(y,2,~x,~x,dat,dat,iw.scale=sc,iw.tries=tries,calc.w=TRUE,
                 collapsed=FALSE,nburnin=0,sd.beta=0.7)
  init <- a$Niminits
  init$Omega <- solve(matrix(c(2,-0.3,0.4,-0.3,1,0.2,0.4,0.2,0.7),S))
  init$a <- c(0.2,0.45,0.7)
  init$B <- matrix(rnorm(S*P),S)
  init$alpha <- matrix(rnorm(S*2),S)
  m <- nimbleModel(NimModel,constants=a$constants,data=a$Nimdata,inits=init)
  ref <- m$newModel()
  conf <- configureMCMC(m,nodes=NULL,monitors="R",enableWAIC=FALSE,print=FALSE)
  conf$addSampler(target=c("Omega","B","w"),type=interweaveSampler,control=a$control)
  mc <- buildMCMC(conf)
  if(compiled){
    cm <- compileNimble(m)
    mc <- compileNimble(mc,project=m)
    m <- cm
  }
  s <- mc$samplerFunctions[[1]]
  total <- numeric(S)
  beta <- init$B/sqrt(diag(solve(init$Omega)))
  for(iter in 1:40){
    set.seed(2500+iter)
    total <- total+reference(ref,sc,tries)
    set.seed(2500+iter)
    if(compiled){
      mc$run(1,reset=iter==1,progressBar=FALSE)
      rate <- valueInCompiledNimbleFunction(s,"accepted")/(iter*tries)
    }else{
      s$run()
      rate <- s$getAcceptance()
    }
    lp <- m$getLogProb()
    stopifnot(max(abs(m$Omega-ref$Omega))<1e-7,max(abs(m$B-ref$B))<1e-7,
              max(abs(m$w-ref$w))<1e-7,max(abs(m$beta.derived-beta))<1e-7,
              max(abs(m$Sigma%*%m$Omega-diag(S)))<1e-7,
              all(m$z[y>0]==1),abs(lp-m$calculate())<1e-6,
              max(abs(rate-total/(iter*tries)))<1e-8)
  }
  stopifnot(all(total>0),all(total<iter*tries))
  cat("RW accepted",total,"out of",iter*tries,"per species\n")
  if(!compiled){
    s$reset()
    stopifnot(all(s$getAcceptance()==0),all(s$getScales()==sc))
  }
}
check()
