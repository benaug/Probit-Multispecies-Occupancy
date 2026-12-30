#Check the directional w update and the interval weights.
source("prepMSOcc.R")
kernels <- compileNimble(pcW,pcLogMass)
set.seed(4401)
S <- 5
s <- c(1,2,0.7,0.5,3)
signs <- c(1,-1,1,-1,1)
R <- 0.85*tcrossprod(signs)+0.15*diag(S)
Sig <- R*outer(s,s)
eig <- eigen(R,symmetric=TRUE)
u <- eig$vectors[,1]*sign(eig$vectors[1,1])
loading <- s*sqrt(eig$values[1])*u

#Replicate a site many times to compare the sampled interval probabilities with
#an independent enumeration of the detection likelihood for each permitted sign pattern.
J <- 30000
cuts <- c(-1.3,1.5,-0.7,0.1,0.75)
mu <- matrix(-loading*cuts,S,J)
seen <- matrix(c(1,1,0,0,0),S,J)
q <- c(1,1,0.2,0.4,0.1)
logq <- matrix(log(q),S,J)
out <- kernels$pcW(mu,mu,Sig,seen,logq,1L)
w <- out[,seq_len(J)]
f <- (w[1,]-mu[1,])/loading[1]
stopifnot(max(abs(w-mu-outer(loading,f)))<1e-8,all(w[seen==1]>=0))
breaks <- sort(cuts)
lower <- head(breaks,-1)
upper <- tail(breaks,-1)
mid <- (lower+upper)/2
z <- outer(loading,mid)+mu[,seq_along(mid)]>=0
pr <- (pnorm(upper)-pnorm(lower))*exp(colSums(logq[,seq_along(mid)]*z))
pr <- pr/sum(pr)
observed <- tabulate(findInterval(f,breaks),length(pr))/J
print(data.frame(lower,upper,pr,observed))
stopifnot(all(abs(observed-pr)<5*sqrt(pr*(1-pr)/J)),out[1,J+2]==J*length(pr))
#The conditional CDF should be uniform within each selected interval.
idx <- findInterval(f,breaks)
v <- (pnorm(f)-pnorm(lower[idx]))/(pnorm(upper[idx])-pnorm(lower[idx]))
stopifnot(max(abs(sort(v)-seq_len(J)/J))<0.015)

#Narrow, tied and extreme cuts, plus a species with exactly zero loading.
for(k in c(-40,-12,0,12,40)){
  hi <- k+0.01
  target <- integrate(function(x){
    exp(dnorm(x,log=TRUE)-dnorm(k,log=TRUE))
  },k,hi)$value
  stopifnot(abs(kernels$pcLogMass(k,hi)-dnorm(k,log=TRUE)-log(target))<1e-8)
}
stopifnot(kernels$pcLogMass(1,1)==-Inf)
Sig.zero <- Sig
Sig.zero[S,] <- 0
Sig.zero[,S] <- 0
Sig.zero[S,S] <- s[S]^2
id <- seq_len(100)
test <- kernels$pcW(mu[,id],mu[,id],Sig.zero,seen[,id],logq[,id],1L)
stopifnot(max(abs(test[S,id]-mu[S,id]))<1e-10)

cat("Directional w checks passed\n")
