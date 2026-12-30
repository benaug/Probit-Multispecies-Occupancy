#Plot one trace and its density per row. During adaptation use density=FALSE.
#For simulated data, name each vector or matrix in truth after the corresponding node,
#e.g. list(beta.derived=data$truth$beta,alpha=data$truth$alpha). Omit truth for real data.
plot.traces <- function(post,truth=NULL,iterations=seq_len(nrow(post)),density=TRUE,nrows=3,ask=FALSE){
  post <- as.matrix(post)
  pars <- gsub(" ","",colnames(post),fixed=TRUE)
  stopifnot(nrow(post)>=2,ncol(post)>0,length(pars)==ncol(post),all(is.finite(post)),
            length(iterations)==nrow(post),all(is.finite(iterations)),
            length(nrows)==1,nrows>=1,nrows==floor(nrows))

  #Match the species and coefficient indices even if the plotted columns are reordered or subset.
  ref <- numeric(0)
  if(!is.null(truth)){
    if(!is.list(truth) || is.null(names(truth)) || anyDuplicated(names(truth))) stop("Supply a named list of true values.")
    for(node in names(truth)){
      z <- truth[[node]]
      if(is.matrix(z)){
        keys <- paste0(node,"[",row(z),",",col(z),"]")
      }else{
        keys <- paste0(node,"[",seq_along(z),"]")
      }
      ref[keys] <- as.vector(z)
    }
    ref <- ref[pars]
    if(any(!is.finite(ref))) stop("Check the true value for ",pars[which(!is.finite(ref))[1]])
  }

  old <- par(no.readonly=TRUE)
  on.exit(par(old))
  par(mfrow=c(min(nrows,ncol(post)),1+density),mar=c(3.5,4,2,1),mgp=c(2.2,0.7,0),ask=ask)
  for(i in seq_len(ncol(post))){
    draws <- post[,i]
    limits <- range(draws)
    if(!is.null(truth)){
      limits <- range(limits,ref[i])
    }
    plot(iterations,draws,type="l",ylim=limits,xlab="Iteration",ylab="Value",
         main=paste("Trace of",pars[i]))
    if(!is.null(truth)){
      abline(h=ref[i],col="red",lwd=2)
    }
    if(density){
      d <- stats::density(draws)
      plot(d,xlim=range(d$x,limits),main=paste("Density of",pars[i]),xlab="Value",
           ylab="Density",sub="")
      if(!is.null(truth)){
        abline(v=ref[i],col="red",lwd=2)
      }
    }
  }
}

#The remaining plots use the saved draws after burnin. Select species by row number or name.
#These functions return the estimates and pointwise HPD intervals invisibly.

plot.data.MSOcc <- function(post,setup,species,species.names,prob){
  S <- setup$control$S
  if(is.null(species.names)){
    species.names <- rownames(setup$Nimdata$y)
  }
  if(is.null(species.names)){
    species.names <- paste("Species",seq_len(S))
  }
  if(is.character(species)){
    species <- match(species,species.names)
  }
  stopifnot(is.numeric(species),length(species.names)==S,!anyNA(species.names),!anyDuplicated(species.names),
            length(species)>0,all(species %in% seq_len(S)),!anyDuplicated(species),
            length(prob)==1,prob>0,prob<1)
  post <- as.matrix(post)
  if(nrow(post)<2 || is.null(colnames(post))) stop("Supply at least two named posterior draws.")
  colnames(post) <- gsub(" ","",colnames(post),fixed=TRUE)
  list(post=post,species=species,labels=species.names[species])
}

#Use the identifiable coefficients. The rows of the design matrix give their order.
coef.data.MSOcc <- function(x,setup,parameter){
  if(parameter=="psi"){
    node <- "beta.derived"
    X <- setup$control$X.psi
    link <- pnorm
    label <- "Occupancy probability"
    form <- setup$occ.formula
    data <- setup$occ.data
  }else{
    if(setup$control$beta.p) stop("Constant beta detection has no regression coefficients. Use the p draws directly.")
    node <- "alpha"
    X <- setup$control$X.p
    link <- pnorm
    if(!setup$control$probit.p){
      link <- plogis
    }
    label <- "Detection probability per visit"
    form <- setup$det.formula
    data <- setup$det.data
  }
  coefs <- lapply(x$species,function(i){
    pars <- paste0(node,"[",i,",",seq_len(nrow(X)),"]")
    idx <- match(pars,colnames(x$post))
    if(anyNA(idx)) stop("Missing posterior draws for ",pars[which(is.na(idx))[1]])
    b <- x$post[,idx,drop=FALSE]
    if(any(!is.finite(b))) stop("Check posterior draws for ",node)
    colnames(b) <- rownames(X)
    b
  })
  list(coefs=coefs,link=link,label=label,form=form,data=data,X=X)
}

interval.MSOcc <- function(draws,prob){
  hpd <- coda::HPDinterval(coda::mcmc(draws),prob=prob)
  data.frame(estimate=colMeans(draws),lower=hpd[,1],upper=hpd[,2],row.names=NULL)
}

#Predict a nonfocal covariate along the gradient. Retain the residuals of continuous
#covariates to estimate their joint conditional covariance for the probit calculation.
gradient.MSOcc <- function(y,z,values){
  if(is.numeric(y) && (is.factor(z) || is.logical(z))){
    means <- tapply(y,z,mean)
    return(list(value=as.numeric(means[as.character(values)])))
  }
  if(is.numeric(y)){
    fit <- lm(y~z)
    return(list(value=as.numeric(predict(fit,newdata=data.frame(z=values))),residual=residuals(fit)))
  }

  #Use the most common class within each group for a discrete focal variable.
  #For a continuous gradient use the most likely class from multinomial regression.
  group <- droplevels(factor(y))
  if(nlevels(group)==1){
    value <- rep(levels(group),length(values))
  }else if(is.factor(z) || is.logical(z)){
    counts <- table(z,group)
    idx <- match(as.character(values),rownames(counts))
    value <- levels(group)[max.col(counts[idx,,drop=FALSE],ties.method="first")]
  }else{
    if(!requireNamespace("nnet",quietly=TRUE)) stop("Install nnet to predict factor levels.")
    fit <- nnet::multinom(group~z,trace=FALSE)
    if(fit$convergence!=0) stop("Multinomial regression failed to converge. Check the covariate or fix it using at.")
    value <- as.character(predict(fit,newdata=data.frame(z=values),type="class"))
  }
  if(is.logical(y)){
    value <- as.logical(value)
  }
  list(value=value)
}

#Vary one covariate on the scale used in occ.data or det.data.
#mean holds other variables at their means or reference levels. marginal averages
#probabilities over observed rows. predicted uses one fitted value per other covariate.
#conditional averages probabilities given the focal value. Use neighbors to request
#averaging over nearby observations instead of the Gaussian probit calculation.
#Use at=list(x2=0) to fix particular variables with any method.
#truth is the full matrix of simulated beta or alpha coefficients. For a standardized
#covariate use x.center and x.scale to label the horizontal axis in the original units.
plot.effects <- function(post,setup,parameter=c("psi","p"),covariate,species=seq_len(setup$control$S),
                         method="mean",at=list(),values=NULL,n=51,prob=0.95,overlay=FALSE,
                         species.names=NULL,truth=NULL,x.center=0,x.scale=1,xlab=covariate,
                         neighbors=NULL,marginal=NULL){
  parameter <- match.arg(parameter)
  #Keep calls using the original marginal argument working.
  if(!is.null(marginal)){
    if(!missing(method)) stop("Choose just one of method and marginal.")
    if(!is.logical(marginal)) stop("Use TRUE or FALSE for marginal.")
    method <- marginal
  }
  if(is.logical(method)){
    if(length(method)!=1 || is.na(method)) stop("Use TRUE or FALSE for marginal.")
    if(method){
      method <- "marginal"
    }else{
      method <- "mean"
    }
  }
  method <- match.arg(method,c("mean","marginal","predicted","conditional"))
  x <- plot.data.MSOcc(post,setup,species,species.names,prob)
  model <- coef.data.MSOcc(x,setup,parameter)
  data <- as.data.frame(model$data)
  if(is.null(model$form)) stop("Run prepMSOcc again to retain the formulas and covariate data.")
  mf <- model.frame(model$form,data=data,na.action=na.fail)
  tt <- terms(mf)
  vars <- all.vars(tt)
  if(!all(vars %in% names(data))) stop("Include all formula variables in the covariate data.")
  if(length(covariate)!=1 || !covariate %in% vars) stop("Choose a variable in the fitted formula.")
  if(length(at)>0 && (is.null(names(at)) || anyDuplicated(names(at)) ||
                      !all(names(at) %in% setdiff(vars,covariate)))){
    stop("Supply named values for the other covariates in at.")
  }
  contrasts <- attr(model$X,"contrasts")
  levels.x <- lapply(mf[vapply(mf,is.factor,logical(1))],levels)
  for(v in vars){
    if(is.character(data[[v]])){
      data[[v]] <- factor(data[[v]])
      levels.x[[v]] <- levels(data[[v]])
    }
  }
  z <- data[[covariate]]
  discrete <- is.factor(z) || is.logical(z)
  if(is.null(values)){
    if(is.factor(z)){
      values <- levels(droplevels(z))
    }else if(is.logical(z)){
      values <- sort(unique(z))
    }else{
      values <- seq(min(z),max(z),length.out=n)
    }
  }
  stopifnot(length(values)>0,!anyNA(values),length(x.center)==1,is.finite(x.center),
            length(x.scale)==1,is.finite(x.scale),x.scale>0)
  if(discrete){
    if(is.factor(z)){
      values <- as.character(values)
    }
    if(!all(values %in% z)) stop("Choose observed levels of the focal covariate.")
    axis.x <- seq_along(values)
  }else{
    stopifnot(is.numeric(values),all(is.finite(values)))
    values <- sort(unique(values))
    axis.x <- x.center+x.scale*values
  }

  #Fit covariate relationships once, using the same rows for every species and draw.
  other <- setdiff(vars,c(covariate,names(at)))
  if(!is.null(neighbors)){
    if(method!="conditional" || discrete) stop("Use neighbors with a continuous conditional gradient.")
    stopifnot(length(neighbors)==1,is.finite(neighbors),neighbors==floor(neighbors),
              neighbors>=1,neighbors<=nrow(data))
  }
  conditional <- method=="conditional" && length(other)>0
  additive <- all(attr(tt,"term.labels") %in% vars)
  gaussian <- conditional && is.null(neighbors) && identical(model$link,pnorm) && additive &&
              all(vapply(data[vars],is.numeric,logical(1))) && nrow(data)>2
  empirical <- conditional && !gaussian
  label <- method
  if(gaussian){
    label <- "conditional (Gaussian)"
  }else if(empirical){
    label <- "conditional (observed rows)"
    if(!discrete && is.null(neighbors)){
      neighbors <- ceiling(sqrt(nrow(data)))
    }
  }

  newdata <- data[1,,drop=FALSE]
  if((method=="marginal" && length(other)>0) || empirical){
    newdata <- data
  }
  for(v in names(at)){
    if(length(at[[v]])!=1) stop("Supply one value per covariate in at.")
    newdata[[v]][] <- at[[v]]
  }
  if(method=="mean"){
    for(v in other){
      if(is.factor(data[[v]])){
        newdata[[v]][] <- levels(data[[v]])[1]
      }else if(is.logical(data[[v]])){
        newdata[[v]] <- FALSE
      }else{
        newdata[[v]] <- mean(data[[v]])
      }
    }
  }
  if((method=="predicted" || gaussian) && length(other)>0){
    if(length(unique(z))<2) stop("The focal covariate must vary to fit a gradient.")
    gradient <- lapply(data[other],gradient.MSOcc,z=z,values=values)
  }

  #Use the fitted terms so that interactions and transformations change with the covariate.
  ns <- length(x$species)
  nd <- nrow(x$post)
  b <- do.call(rbind,model$coefs)
  if(!is.null(truth)){
    stopifnot(is.matrix(truth),nrow(truth)==setup$control$S,ncol(truth)==ncol(b))
    b <- rbind(b,truth[x$species,,drop=FALSE])
  }
  if(gaussian){
    #Residual covariance given the focal variable, including covariance among the other predictors.
    E <- do.call(cbind,lapply(gradient,function(fit){
      fit$residual
    }))
    V <- crossprod(E)/(nrow(E)-2)
    slopes <- b[,match(other,rownames(model$X)),drop=FALSE]
    denom <- sqrt(1+pmax(0,rowSums((slopes%*%V)*slopes)))
  }
  pred <- matrix(0,nrow(b),length(values))
  for(k in seq_along(values)){
    grid <- newdata
    if(empirical){
      #Keep the observed combinations of the other covariates. Include ties at the cutoff.
      if(discrete){
        use <- z==values[k]
      }else{
        distance <- abs(z-values[k])
        use <- distance<=sort(distance,partial=neighbors)[neighbors]
      }
      grid <- newdata[use,,drop=FALSE]
    }else if(method=="predicted" || gaussian){
      for(v in other){
        grid[[v]][] <- gradient[[v]]$value[k]
      }
    }
    grid[[covariate]][] <- values[k]
    frame <- model.frame(tt,data=grid,xlev=levels.x,na.action=na.fail)
    X <- model.matrix(tt,frame,contrasts.arg=contrasts)
    if(!identical(colnames(X),rownames(model$X))) stop("The prediction design differs from the fitted design.")
    if(any(!is.finite(X))) stop("Check covariate values in the prediction design.")
    if(gaussian){
      pred[,k] <- pnorm(drop(tcrossprod(b,X))/denom)
    }else{
      #Limit the size of the temporary draws by sites matrix.
      block <- max(1,floor(1e6/nrow(X)))
      for(first in seq(1,nrow(b),by=block)){
        rows <- first:min(first+block-1,nrow(b))
        pred[rows,k] <- rowMeans(model$link(tcrossprod(b[rows,,drop=FALSE],X)))
      }
    }
  }

  ans <- vector("list",ns)
  for(i in seq_len(ns)){
    rows <- (i-1)*nd+seq_len(nd)
    tab <- interval.MSOcc(pred[rows,,drop=FALSE],prob)
    ans[[i]] <- data.frame(species=x$labels[i],value=values,tab)
    if(!is.null(truth)){
      ans[[i]]$true <- pred[nd*ns+i,]
    }
  }

  old <- par(no.readonly=TRUE)
  on.exit(par(old))
  cols <- rep("#16678B",ns)
  if(overlay){
    par(mfrow=c(1,1))
    cols <- hcl.colors(ns,"Dark 3")
  }else{
    par(mfrow=n2mfrow(ns))
  }
  par(mar=c(4,4,2,1),mgp=c(2.5,0.8,0))
  for(i in seq_len(ns)){
    tab <- ans[[i]]
    if(!overlay || i==1){
      title <- paste(x$labels[i],label,sep=" - ")
      if(overlay){
        title <- label
      }
      limits <- range(axis.x)
      if(discrete){
        limits <- c(0.5,length(values)+0.5)
      }
      plot(axis.x,tab$estimate,type="n",xlim=limits,ylim=c(0,1),xlab=xlab,ylab=model$label,
           main=title,axes=FALSE)
      if(discrete){
        axis(1,at=axis.x,labels=values)
      }else{
        axis(1)
      }
      axis(2,las=1)
      box()
    }
    if(discrete || length(values)==1){
      pos <- axis.x
      if(overlay){
        pos <- pos+0.6*(i-(ns+1)/2)/ns
      }
      segments(pos,tab$lower,pos,tab$upper,col=cols[i],lwd=2)
      points(pos,tab$estimate,pch=16,col=cols[i])
      if(!is.null(truth)){
        points(pos,tab$true,pch=4,col=cols[i])
      }
    }else{
      polygon(c(axis.x,rev(axis.x)),c(tab$lower,rev(tab$upper)),
              col=adjustcolor(cols[i],alpha.f=0.16),border=NA)
      lines(axis.x,tab$estimate,col=cols[i],lwd=2)
      if(!is.null(truth)){
        lines(axis.x,tab$true,col=cols[i],lty=2,lwd=2)
      }
    }
  }
  if(overlay){
    legend("topright",legend=x$labels,col=cols,lwd=2,bty="n",cex=0.8)
  }
  invisible(do.call(rbind,ans))
}

#Plot the intercept or any combination of design matrix coefficients on the link scale.
#Use rownames(setup$control$X.psi) or rownames(setup$control$X.p) for the available names.
plot.coefs <- function(post,setup,parameter=c("psi","p"),covariate=NULL,species=seq_len(setup$control$S),
                       species.names=NULL,prob=0.95,truth=NULL){
  parameter <- match.arg(parameter)
  x <- plot.data.MSOcc(post,setup,species,species.names,prob)
  model <- coef.data.MSOcc(x,setup,parameter)
  terms <- rownames(model$X)
  if(is.null(covariate)){
    covariate <- terms
  }
  idx <- match(covariate,terms)
  if(!length(idx) || anyNA(idx)) stop("Choose coefficients from ",paste(terms,collapse=", "))
  if(!is.null(truth)){
    stopifnot(is.matrix(truth),nrow(truth)==setup$control$S,ncol(truth)==length(terms))
  }
  old <- par(no.readonly=TRUE)
  on.exit(par(old))
  par(mfrow=n2mfrow(length(idx)))
  par(mar=c(4,max(5,max(strwidth(x$labels,units="inches"))/par("csi")+1),2,1),mgp=c(2.5,0.8,0))
  y <- rev(seq_along(x$species))
  ans <- vector("list",length(idx))
  for(k in seq_along(idx)){
    draws <- do.call(cbind,lapply(model$coefs,function(b){
      b[,idx[k]]
    }))
    tab <- interval.MSOcc(draws,prob)
    limits <- range(0,tab$estimate,tab$lower,tab$upper)
    if(!is.null(truth)){
      tab$true <- truth[x$species,idx[k]]
      limits <- range(limits,tab$true)
    }
    plot(tab$estimate,y,type="n",xlim=limits,ylim=c(0.5,length(y)+0.5),yaxt="n",
         main=terms[idx[k]],xlab=paste(parameter,"coefficient"),ylab="")
    axis(2,at=sort(y),labels=rev(x$labels),las=1,tick=FALSE)
    abline(v=0,lty=2,col="grey60")
    segments(tab$lower,y,tab$upper,y,lwd=2,col="#16678B")
    points(tab$estimate,y,pch=16,col="#16678B")
    if(!is.null(truth)){
      points(tab$true,y,pch=4)
    }
    ans[[k]] <- data.frame(species=x$labels,coefficient=terms[idx[k]],tab)
  }
  invisible(do.call(rbind,ans))
}

#Heatmap of posterior mean residual correlations. Outline pairs whose HPD interval excludes zero.
#The saved draws can include the full R matrix or just one triangle.
plot.correlations <- function(post,setup,species=seq_len(setup$control$S),species.names=NULL,
                              prob=0.95,highlight=TRUE,numbers=length(species)<=10){
  x <- plot.data.MSOcc(post,setup,species,species.names,prob)
  n <- length(x$species)
  if(n<2) stop("Select at least two species.")
  est <- lower <- upper <- diag(n)
  dimnames(est) <- dimnames(lower) <- dimnames(upper) <- list(x$labels,x$labels)
  for(i in 1:(n-1)){
    for(j in (i+1):n){
      a <- x$species[i]
      b <- x$species[j]
      pars <- c(paste0("R[",a,",",b,"]"),paste0("R[",b,",",a,"]"))
      idx <- match(pars,colnames(x$post))
      if(all(is.na(idx))) stop("Missing posterior draws for ",pars[1])
      draws <- x$post[,idx[!is.na(idx)][1],drop=FALSE]
      if(any(!is.finite(draws))) stop("Check posterior draws for ",pars[1])
      tab <- interval.MSOcc(draws,prob)
      est[i,j] <- est[j,i] <- tab$estimate
      lower[i,j] <- lower[j,i] <- tab$lower
      upper[i,j] <- upper[j,i] <- tab$upper
    }
  }
  marked <- lower>0 | upper<0
  diag(marked) <- FALSE
  old <- par(no.readonly=TRUE)
  on.exit(par(old))
  par(mfrow=c(1,1))
  size <- min(0.9,16/n)
  margin <- max(4,max(strwidth(x$labels,units="inches",cex=size))/par("csi")+1)
  par(mar=c(margin,margin,2,3))
  cols <- colorRampPalette(c("#B04428","#FAFAF8","#16678B"))(201)
  plot(NA,xlim=c(0.5,n+2),ylim=c(0.5,n+0.5),asp=1,axes=FALSE,xlab="",ylab="",
       main="Residual correlations")
  axis(1,at=seq_len(n),labels=x$labels,las=2,tick=FALSE,cex.axis=size)
  axis(2,at=seq_len(n),labels=rev(x$labels),las=1,tick=FALSE,cex.axis=size)
  for(i in seq_len(n)){
    y <- n+1-i
    for(j in seq_len(n)){
      if(i!=j){
        border <- "white"
        if(highlight && marked[i,j]){
          border <- "grey15"
        }
        rect(j-0.48,y-0.48,j+0.48,y+0.48,col=cols[round(100*est[i,j])+101],border=border)
        if(numbers){
          ink <- "grey15"
          if(abs(est[i,j])>0.65){
            ink <- "white"
          }
          text(j,y,sprintf("%.2f",est[i,j]),cex=min(0.9,7/n),col=ink)
        }
      }
    }
  }
  breaks <- seq(0.5,n+0.5,length.out=length(cols)+1)
  rect(n+1,head(breaks,-1),n+1.3,tail(breaks,-1),col=cols,border=NA)
  axis(4,at=c(0.5,(n+1)/2,n+0.5),labels=c(-1,0,1),pos=n+1.3,las=1,tick=FALSE)
  invisible(list(estimate=est,lower=lower,upper=upper,excludes.zero=marked))
}
