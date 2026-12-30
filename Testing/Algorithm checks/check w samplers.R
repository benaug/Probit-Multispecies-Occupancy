#Check the Gibbs sweep independently of parameter updates.
source("prepMSOcc.R")
set.seed(921)
Cw <- compileNimble(gibbsW)
J <- 30000
mu <- matrix(0,2,J)
Sigma <- matrix(c(1,0.6,0.6,1),2,2)
Omega <- solve(Sigma)
seen <- rbind(rep(1,J),rep(0,J))
logq <- matrix(log(0.4),2,J)
#species 1 detected, species 2 undetected
#P(w2>0 | w1>0) from the bivariate normal orthant probability
psi <- 0.5+asin(0.6)/pi
expected <- 0.4*psi/(1-psi+0.4*psi)
w <- matrix(1,2,J)
w[2,] <- -1
wg <- Cw(w,mu,Omega,seen,logq,15L)
print(c(expected=expected,gibbs=mean(wg[2,]>0)))
stopifnot(all(wg[1,]>0),abs(mean(wg[2,]>0)-expected)<0.015)

#extreme normal tails. A detected species must remain positive
mu[1,] <- -40
mu[2,] <- 40
logq[2,] <- -1000
w <- Cw(w,mu,diag(2),seen,logq,1L)
stopifnot(all(is.finite(w)),all(w[1,]>0),all(w[2,]<0))
