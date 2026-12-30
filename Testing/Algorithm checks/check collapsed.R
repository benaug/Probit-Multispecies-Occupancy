#Check the collapsed sweep with direct probabilities and the same random draws.
#Run from the project directory. Add "compiled" to test compiled NIMBLE.
source("prepMSOcc.R")
compiled <- "compiled" %in% commandArgs(TRUE)
#Use "variance" for a joint proposal and "slopes" to hold v fixed.
variance.on <- "variance" %in% commandArgs(TRUE)
slopes.on <- "slopes" %in% commandArgs(TRUE) || variance.on
check <- function(link,visits){
  set.seed(81)
  J <- 12
  S <- 3
  site <- 1:J
  if(visits){
    site <- c(site,sample(1:J))
  }
  K <- sample(1:3,length(site),replace=TRUE)
  y <- matrix(0,S,length(site))
  y[2,site%%2==0] <- 1
  y[3,] <- 1
  dat <- data.frame(x=rnorm(J))
  det <- data.frame(t=rnorm(length(site)))
  if(visits){
    a <- prepMSOcc(y,K,~x,~t,dat,det,site=site,collapsed=TRUE,det.link=link,
                   sd.beta=c(0.7,1.4),sd.alpha=1.5,nburnin=0)
  }else{
    a <- prepMSOcc(y,K,collapsed=TRUE,det.link=link,nburnin=0)
  }
  control <- a$control
  control$collapsed.slopes <- slopes.on
  control$slope.scale <- 0.35
  if(variance.on){
    control$slope.v.scale <- 0.2
  }
  Sig <- matrix(c(2,-0.3,0.4,-0.3,1,0.2,0.4,0.2,0.7),S)
  a$Niminits$Omega <- solve(Sig)
  m <- nimbleModel(NimModel,constants=a$constants,data=a$Nimdata,inits=a$Niminits)
  conf <- configureMCMC(m,nodes=NULL,monitors="alpha",enableWAIC=FALSE,print=FALSE)
  target <- c("w","B","alpha")
  if(slopes.on){
    target <- c(target,"Omega")
  }
  conf$addSampler(target=target,type=collapsedSampler,control=control)
  mc <- buildMCMC(conf)
  if(compiled){
    cm <- compileNimble(m)
    mc <- compileNimble(mc,project=m)
    m <- cm
  }
  X <- control$X.psi
  Xp <- control$X.p
  P <- nrow(X)
  Q <- nrow(Xp)
  D <- P+Q
  sd0 <- c(control$sd.beta,control$sd.alpha)
  prec <- diag(1/sd0^2)
  prec[1:P,1:P] <- prec[1:P,1:P]+tcrossprod(X)
  prec[P+1:Q,P+1:Q] <- prec[P+1:Q,P+1:Q]+Xp%*%diag(K)%*%t(Xp)
  L <- t(chol(solve(prec)))*2.38/sqrt(D)
  w <- a$Niminits$w
  beta <- a$Niminits$B/sqrt(diag(Sig))
  alpha <- a$Niminits$alpha
  total <- numeric(S)
  slope.total <- numeric(S)
  #Use the full inverse Wishart kernel and recompute each covariance from scratch.
  prior <- function(V){
    -(2*S+2)*as.numeric(determinant(V)$modulus)/2-2*sum(a$Niminits$a*diag(solve(V)))
  }
  for(iter in 1:60){
    set.seed(500+iter)
    for(i in 1:S){
      slopes <- solve(Sig[-i,-i],Sig[-i,i])
      s <- sqrt(Sig[i,i]-sum(slopes*Sig[-i,i]))
      E <- w-sqrt(diag(Sig))*(beta%*%X)
      offset <- as.numeric(slopes%*%E[-i,])
      #Multiply binomial probabilities over visits and sum over both occupancy states.
      evaluate <- function(b){
        mu <- as.numeric(sqrt(Sig[i,i])*b[1:P]%*%X)+offset
        psi <- pnorm(mu/s)
        eta <- as.numeric(b[P+1:Q]%*%Xp)
        p <- pnorm(eta)
        if(link=="logit"){
          p <- plogis(eta)
        }
        f <- tapply(dbinom(y[i,],K,p),site,prod)
        like <- psi*f+(1-psi)*(control$seen[i,]==0)
        list(lp=sum(log(like))+sum(dnorm(b,0,sd0,log=TRUE)),mu=mu,pr=psi*f/like)
      }
      theta <- c(beta[i,],alpha[i,])
      prop <- theta+as.numeric(L%*%rnorm(D))
      old <- evaluate(theta)
      new <- evaluate(prop)
      if(log(runif(1))<new$lp-old$lp){
        beta[i,] <- prop[1:P]
        alpha[i,] <- prop[P+1:Q]
        old <- new
        total[i] <- total[i]+1
      }
      if(slopes.on){
        keep <- seq_len(S)!=i
        C <- Sig[keep,keep]
        s.old <- s
        if(variance.on){
          s <- sqrt(exp(rnorm(1,log(s.old^2),control$slope.v.scale)))
        }
        prop.b <- slopes+control$slope.scale*rnorm(S-1,0,sqrt(s*s.old)/sqrt(diag(C)))
        V <- Sig
        V[keep,i] <- V[i,keep] <- as.numeric(C%*%prop.b)
        V[i,i] <- s^2+sum(prop.b*V[keep,i])
        offset <- as.numeric(prop.b%*%E[keep,])
        theta <- c(beta[i,],alpha[i,])
        #evaluate() uses the current Sig and offset.
        prev <- Sig
        Sig <- V
        new <- evaluate(theta)
        #Lognormal forward and reverse densities account for the change of scale.
        log.q <- 0
        if(variance.on){
          log.q <- dlnorm(s.old^2,log(s^2),control$slope.v.scale,log=TRUE)-
                   dlnorm(s^2,log(s.old^2),control$slope.v.scale,log=TRUE)
        }
        if(log(runif(1))<new$lp-old$lp+prior(V)-prior(prev)+log.q){
          old <- new
          slope.total[i] <- slope.total[i]+1
        }else{
          Sig <- prev
          s <- s.old
        }
      }
      for(j in 1:J){
        side <- 1
        if(control$seen[i,j]==0 && runif(1)>old$pr[j]){
          side <- -1
        }
        w[i,j] <- drawTrunc(old$mu[j],s,side)
      }
    }
    set.seed(500+iter)
    mc$run(1,reset=iter==1,progressBar=FALSE)
    lp <- m$getLogProb()
    stopifnot(max(abs(Sig-m$Sigma))<1e-7,max(abs(solve(Sig)-m$Omega))<1e-7,
              max(abs(beta-m$beta.derived))<1e-7,max(abs(alpha-m$alpha))<1e-7,
              max(abs(w-m$w))<1e-7,all(m$z==(m$w>=0)),abs(lp-m$calculate())<1e-6)
  }
  if(slopes.on){
    stopifnot(all(slope.total>0),all(slope.total<iter))
    cat("Slope proposals accepted",slope.total,"out of",iter,"per species\n")
  }
  stopifnot(all(total>0),all(total<iter))
  cat(link,"visits",visits,"accepted",total,"out of",iter,"per species\n")
}
check("probit",TRUE)
if(!compiled){
  check("logit",TRUE)
  check("auto",FALSE)
}
