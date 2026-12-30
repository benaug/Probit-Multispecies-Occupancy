#independent priors for beta.derived. Rotate the scaled design matrix once
#so columns of the transformed B can be drawn separately given Omega and w.
rotateX <- function(X,sd.beta){
  L <- diag(sd.beta,nrow=nrow(X))
  eig <- eigen(tcrossprod(L%*%X),symmetric=TRUE)
  H <- t(eig$vectors)%*%L
  list(H=H,Xrot=H%*%X,lambda=pmax(eig$values,0))
}

#T is S x P. B=T H so B X=T Xrot and Xrot Xrot' is diagonal
drawIndependentB <- nimbleFunction(
  run = function(W=double(2),Om=double(2),Sigma=double(2),Xrot=double(2),
                 lambda=double(1),H=double(2)){
    returnType(double(2))
    S <- dim(W)[1]
    P <- dim(H)[1]
    rhs <- Om %*% (W %*% t(Xrot))
    Tdraw <- matrix(0,S,P)
    for(b in 1:P){
      prec <- lambda[b]*Om
      for(i in 1:S){
        prec[i,i] <- prec[i,i]+1/Sigma[i,i]
      } 
      U <- chol(prec)
      Tdraw[,b] <- backsolve(U,forwardsolve(t(U),rhs[,b])+rnorm(S,0,1))
    }
    return(Tdraw %*% H)
  })
