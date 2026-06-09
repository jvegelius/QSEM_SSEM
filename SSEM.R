library(Rcpp)
library(mvtnorm)
library(maxLik)
library(fastGHQuad)
library(furrr)
library(readxl)
library(lavaan)

#Set path
#setwd("C:/Users/johve681/Dropbox/Statistik/Semiparametric_Fan_James_Simulations/Rcode_submit")

sourceCpp('SSEM.cpp', rebuild=TRUE )

#Load data
sallis <- read_excel("Stacked Imputed 2022.12.16.xlsx")


###Functions
my_vech <- function(x,diagonal){
  
  #### x must be a symmetric matrix 
  n.row <- nrow(x)
  if(n.row==1){
    out <- x
  } else {
    if( diagonal==TRUE ){
      out <- rep(NA,0.5*n.row*(n.row+1))
    } else {
      out <- rep(NA,0.5*n.row*(n.row-1))
    }
    
    count <- 1
    for(j in 1:n.row){
      for(i in 1:n.row){
        if(diagonal==TRUE){
          if(i>=j){
            out[count] <- x[i,j]
            count <- count + 1
          }
        } else {
          if(i>j){
            out[count] <- x[i,j]
            count <- count + 1
          }
        }
      }
    }
    #### vectorising a matrix row wise is the same as vectorising a matrix columnwise.
  }
  
  out
  
}
#  my_vech( x=jsb,diagonal=TRUE )

lower.to.full.withdiag <- function(x,d,symmetric){
  #### With diagonal elements row-wise in the upper triangular and column-wise in the lower triangular
  out <- matrix(0,d,d)
  
  if( symmetric==TRUE ) {
    count <- 1
    for(i in 1:d){
      for(j in 1:d){
        if(i<=j){
          out[i,j] <- out[j,i] <- x[count]
          count <- count + 1
        }
      }
    }
  } else {
    count <- 1
    for(i in 1:d){
      for(j in 1:d){
        if(i<=j){
          out[i,j] <- x[count]
          count <- count + 1
        }
      }
    }
  }
  
  out
}

####Variables:
#latent - (n by px)-matrix with true values of latent variables
#lambda - (px by kx)-matrix with factor loadings in the underlying variables (indicators)
#underl.mean - (px)-vector. The mean of the underlying variables (indicators). Could be used if one with to set some alphas to zer for example
#underl.var - (px)- vector of variances of underlying variables. Can without loss of generality be put to ones.
#psi - (kx by kx)-covariance matrix of the error terms in the structural model
#probs - the category probabilities of the observed indicators. (Assumed to be the same for all indicators)

reliabilities.fun <- function(latent,lambda,underl.var){
  n <- dim(latent)[1]
  kx <- dim(latent)[2]  #Number of latent dimensions
  px <- dim(lambda)[1]  #Number of indicators
  
  reliabilities <- 1-underl.var/(diag(lambda%*%cov(latent)%*%t(lambda)) + underl.var)  
  return(reliabilities)
}

r2.latent.fun <- function(eta,psi){
  ky <- dim(eta)[2]  #Number of latent dimensions
  r2 <- c()
  for(i in 1:ky){
    r2[i] <- 1-psi[i,i]/cov(eta)[i,i]    
  }
  return(r2)
}

thresholds.fun <- function(latent,lambda,underl.mean,underl.var,probs){
  n <- dim(latent)[1]
  kx <- dim(latent)[2]  #Number of latent dimensions
  px <- dim(lambda)[1]  #Number of indicators
  
  x.star <- matrix(NA,nrow=n,ncol=px)
  for(i in 1:n){
    for(j in 1:px){
      x.star[i,j] <- t(latent[i,])%*%lambda[j,] + rnorm(underl.var[j])
    }
  }
  
  cum.probs <- matrix(NA,ncol=ncol(probs),nrow=px)
  for(j in 1:px){
    cum.probs[j,] <- cumsum(probs[j,])
  }
  #  cum.probs <- cumsum(probs)
  tau.indx <- round(n*cum.probs)
  
  alpha <- matrix(NA,nrow=px,ncol=ncol(cum.probs))
  for(r.indx in 1:px){
    for(c.indx in 1:ncol(cum.probs)){
      alpha[r.indx,c.indx] <- sort(x.star[,r.indx])[tau.indx[r.indx,c.indx]]
    }
  }
  return(alpha)
}



log.lik.fun <- function(estimator,control,y,x,in.par){
  
  alpha.y.in <- in.par$Alpha.Y
  beta.y.in <- in.par$Beta.Y
  alpha.x.in <- in.par$Alpha.X
  beta.x.in <- in.par$Beta.X
  psi.in <- in.par$Psi
  tau.in <- in.par$Tau
  gamma.in <- in.par$Gamma
  phi.in <- in.par$Phi
  mu.in <- in.par$Mu
  prop.all.in <- in.par$Prop.All
  
  
  n <- nrow(y)
  no.J.y <- nrow(beta.y.in)
  no.K.y <- ncol(beta.y.in)
  no.J.x <- nrow(beta.x.in)
  no.K.x <- ncol(beta.x.in)
  no.K.yx <- no.K.x + no.K.y
  no.cat.y <- rep(NA,no.J.y)
  no.cat.x <- rep(NA,no.J.x)
  n.prop <- length(prop.all.in)
  
  for(j in 1:no.J.y){
    poss.val <- as.numeric( row.names(table(y[,j])) )
    no.cat.y[j] <- length(poss.val)
    #### Recoding
    for( i in 1:length(poss.val) ){
      y[which(y[,j]==poss.val[i]),j] <- i
    }
  }
  for(j in 1:no.J.x){
    poss.val <- as.numeric( row.names(table(x[,j])) )
    no.cat.x[j] <- length(poss.val)
    #### Recoding
    for( i in 1:length(poss.val) ){
      x[which(x[,j]==poss.val[i]),j] <- i
    }
  }
  
  
  eta.xi.est <- eta.xi.zero <- matrix( 0,n,no.K.y+no.K.x )
  
  
  eta.xi.array.est <- array(NA,dim=c(n,no.K.yx,n.prop))
  Hess.array.latent.at.mode <- array(NA,c(n*no.K.yx,no.K.yx,n.prop))
  prop.in <- prop.all.in[-n.prop]
  for(m in 1:n.prop){
    #eta.xi.est <- eta.xi.array.est[,,m]
    ##Estimate the mode of component m with Newton-Raphson, hence .NR
    #sourceCpp('a018.cpp', rebuild=TRUE )
    mode.m.obj <- UpdateEtaXiProbit_m_SPSEM(m,eta.xi.est[,1:no.K.y,drop=FALSE],eta.xi.est[,(no.K.y+1):(no.K.x+no.K.y),drop=FALSE],y,x,
                                            no.cat.y,no.cat.x,alpha.y.in,beta.y.in,alpha.x.in,beta.x.in,psi.in,
                                            tau.in[,m],gamma.in[,((m-1)*no.K.x+1):(no.K.x*m),drop=FALSE],phi.in[,((m-1)*no.K.x+1):(no.K.x*m),drop=FALSE],
                                            mu.in[,m],prop.in[m],control$maxit.latent,control$maxdif.latent,control$maxupd.latent)
    
    eta.xi.m.est.NR.before.check <- mode.m.obj$est.mode
    
    ####  To avoid the code converges to a stationary point, we will check the Hessian matrix before proceed.
    non.converge <- which( mode.m.obj$ConvergeCheck[,3]==0 )
    if( length(non.converge)>0 ){
      
      ########  If we have nonconverged subjects, we randomly generate control$random.latent starting values and use the one with the highest likelihood value as the starting value.
      for( i in 1:length(non.converge) ){
        #(i)
        
        random.xi.ini <- matrix( rnorm(control$random.latent*no.K.x), nrow=control$random.latent, ncol=no.K.x )
        random.eta.ini <- matrix( rnorm(control$random.latent*no.K.y), nrow=control$random.latent, ncol=no.K.y )
        
        ####  Find the best starting value
        htilde.temp <- rep(NA,control$random.latent)
        for( j in 1:control$random.latent ){
          htilde.temp[j] <- h_im_probitLink_fun(m,eta_i=random.eta.ini[j,,drop=FALSE], xi_i=random.xi.ini[j,,drop=FALSE],y_i=y[non.converge[i],,drop=FALSE], x_i=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x,
                                                alpha_y=alpha.y.in,beta_y=beta.y.in, alpha_x=alpha.x.in, beta_x=beta.x.in,psi=psi.in,tau_m=tau.in[,m],gamma_m=gamma.in[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],phi_m=phi.in[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],
                                                mu_m=mu.in[,m],prop_m=prop.all.in[m])
        }
        
        opt.index <- which.max( htilde.temp )
        current.update <- UpdateEtaXiProbit_m_SPSEM(m,eta=random.eta.ini[opt.index,,drop=FALSE], xi=random.xi.ini[opt.index,,drop=FALSE],y=y[non.converge[i],,drop=FALSE], x=x[non.converge[i],,drop=FALSE],
                                                    noL_y=no.cat.y, noL_x=no.cat.x,alpha_y=alpha.y.in,beta_y=beta.y.in,alpha_x=alpha.x.in,beta_x=beta.x.in,
                                                    psi=psi.in,tau_m=tau.in[,m],gamma_m=gamma.in[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],phi_m=phi.in[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],
                                                    mu_m=mu.in[,m],prop_m=prop.all.in[m],maxit=control$maxit.latent,maxdif=control$maxdif.latent,maxupd=control$maxupd.latent)
        
        ####
        if( current.update$ConvergeCheck[1,3]==1 ){
          
          ########  Then the new starting value is converged.
          mode.m.obj$est.mode[ non.converge[i], ] <- current.update$est.mode[1,,drop=FALSE]
          mode.m.obj$ConvergeCheck[ non.converge[i], ] <- current.update$ConvergeCheck[1,,drop=FALSE]
          mode.m.obj$Hess_latent_new[ ((non.converge[i]-1)*no.K.x):(non.converge[i]*no.K.x), ] <- current.update$Hess_latent_new
          mode.m.obj$grad_latent_new[ non.converge[i], ] <-  current.update$grad_latent_new[1,]
        }
        
        
      }
    }
    
    eta.xi.m.est.NR <- mode.m.obj$est.mode
    Hess.m.latent.at.mode <- mode.m.obj$Hess_latent_new
    
    eta.xi.array.est[,,m] <- eta.xi.m.est.NR
    Hess.array.latent.at.mode[,,m] <- Hess.m.latent.at.mode
  }
  
  ####Some things needed for the AGHQ approximation
  
  #aghq.type <- 1
  
  ####  The method is AGHQ approximation
  no.node <- estimator$approx.order
  
  ########  Gather quadrature points and weights
  gh.xw <- gaussHermiteData(no.node)
  
  ########    Gather the unique combinations related with eta
  for( i in 1:no.K.y ){
    if(i==1){
      gh.uniqpos.y <- matrix( 0:(no.node-1), ncol=1)
      gh.point.y <- matrix(gh.xw$x,ncol=1)
    } else {
      gh.uniqpos.y <- cbind( matrix( 0:(no.node-1), ncol=1)%x%matrix(1,no.node^(i-1),1), matrix(1,no.node,1)%x%gh.uniqpos.y )
      gh.point.y <- cbind( matrix(gh.xw$x,ncol=1)%x%matrix(1,no.node^(i-1),1), matrix(1,no.node,1)%x%gh.point.y )
    }
  }
  for( i in 1:(no.K.y + no.K.x) ){
    if(i==1){
      gh.point <- matrix(gh.xw$x,ncol=1)
      gh.weight <- matrix(gh.xw$w,ncol=1)
    } else {
      gh.point <- cbind( matrix(gh.xw$x,ncol=1)%x%matrix(1,no.node^(i-1),1), matrix(1,no.node,1)%x%gh.point )
      gh.weight <- cbind( matrix(gh.xw$w,ncol=1)%x%matrix(1,no.node^(i-1),1), matrix(1,no.node,1)%x%gh.weight )
    }
  }
  gh.weight <- matrix( apply( cbind(gh.weight,exp(gh.point^2)),1,function(x) prod(x) ),ncol=1 )
  no.node.grid <- nrow(gh.point)
  gh.point.y <- t(gh.point.y)
  gh.point <- t(gh.point)
  
  ########    Go through all quadrature points to figure out the correponding positions for eta and xi respectively.
  gh.uniqpos.eta <- rep( NA, no.node.grid )
  for( i in 1:no.node.grid ){
    ####  The candiate vector of eta and xi
    eta.cand <- gh.point[ 1:no.K.y,i ]
    #xi.cand <- gh.point[ (no.K.y+1):(no.K.y+no.K.x),i ]
    ####  Match the candidate vector to target vector of eta and xi
    for( j in 1:ncol(gh.point.y) ){
      ####  The current target 
      eta.target <- gh.point.y[ 1:no.K.y,j ]
      if( all( (eta.cand-eta.target)==0 )==TRUE ){
        ####  eta.cand is the same as eta.target
        gh.uniqpos.eta[i] <- j - 1
        break
      }
    }
  }
  
  ###Maybe different number of quadrature poits with EM
  ####  The method is AGHQ approximation
  no.node.em <- estimator$approx.order.em
  
  ########  Gather quadrature points and weights
  gh.xw.em <- gaussHermiteData(no.node.em)
  
  ########    Gather the unique combinations related with eta
  for( i in 1:no.K.y ){
    if(i==1){
      gh.uniqpos.y.em <- matrix( 0:(no.node.em-1), ncol=1)
      gh.point.y.em <- matrix(gh.xw.em$x,ncol=1)
    } else {
      gh.uniqpos.y.em <- cbind( matrix( 0:(no.node.em-1), ncol=1)%x%matrix(1,no.node.em^(i-1),1), matrix(1,no.node.em,1)%x%gh.uniqpos.y.em )
      gh.point.y.em <- cbind( matrix(gh.xw.em$x,ncol=1)%x%matrix(1,no.node.em^(i-1),1), matrix(1,no.node.em,1)%x%gh.point.y.em )
    }
  }
  for( i in 1:(no.K.y + no.K.x) ){
    if(i==1){
      gh.point.em <- matrix(gh.xw.em$x,ncol=1)
      gh.weight.em <- matrix(gh.xw.em$w,ncol=1)
    } else {
      gh.point.em <- cbind( matrix(gh.xw.em$x,ncol=1)%x%matrix(1,no.node.em^(i-1),1), matrix(1,no.node.em,1)%x%gh.point.em )
      gh.weight.em <- cbind( matrix(gh.xw.em$w,ncol=1)%x%matrix(1,no.node.em^(i-1),1), matrix(1,no.node.em,1)%x%gh.weight.em )
    }
  }
  gh.weight.em <- matrix( apply( cbind(gh.weight.em,exp(gh.point.em^2)),1,function(x) prod(x) ),ncol=1 )
  no.node.grid.em <- nrow(gh.point.em)
  gh.point.y.em <- t(gh.point.y.em)
  gh.point.em <- t(gh.point.em)
  
  ########    Go through all quadrature points to figure out the correponding positions for eta and xi respectively.
  gh.uniqpos.eta <- rep( NA, no.node.grid )
  for( i in 1:no.node.grid ){
    ####  The candiate vector of eta and xi
    eta.cand <- gh.point[ 1:no.K.y,i ]
    #xi.cand <- gh.point[ (no.K.y+1):(no.K.y+no.K.x),i ]
    ####  Match the candidate vector to target vector of eta and xi
    for( j in 1:ncol(gh.point.y) ){
      ####  The current target 
      eta.target <- gh.point.y[ 1:no.K.y,j ]
      if( all( (eta.cand-eta.target)==0 )==TRUE ){
        ####  eta.cand is the same as eta.target
        gh.uniqpos.eta[i] <- j - 1
        break
      }
    }
  }
  
  
  func.val <- -1.0*SPSEM_Probit_ML_Object(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],
                                          y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.in,beta_y=beta.y.in,alpha_x=alpha.x.in,beta_x=beta.x.in,
                                          psi=psi.in,tau=tau.in,gamma=gamma.in,phi=phi.in,mu=mu.in,prop_all=prop.all.in,ghp=gh.point.em,ghw=gh.weight.em)
  return(func.val)
  
}


############################################################
########    Arguments
########       y and x:  data matrix.
########       estimator:  a list that supply the following components:
##Add more here
#SPSEM - semi-parametric SEM
############################################################
QuadInter.SPSEM.Ordinal <- function( y, x, estimator, binary.response=FALSE, link, est.pat, ini.val, control, sandwich.se ){
  
  ####################################################################################################################
  ####  First, we need to gather some basic info, e.g., number of y, x, xi, and eta, etc.
  ####################################################################################################################
  n <- nrow(y)
  no.J.y <- nrow(ini.val$Beta.Y)
  no.K.y <- ncol(ini.val$Beta.Y)
  no.J.x <- nrow(ini.val$Beta.X)
  no.K.x <- ncol(ini.val$Beta.X)
  no.K.yx <- no.K.x + no.K.y
  no.cat.y <- rep(NA,no.J.y)
  no.cat.x <- rep(NA,no.J.x)
  n.beta.y <- sum( is.na(est.pat$Beta.Y)==TRUE )
  n.beta.x <- sum( is.na(est.pat$Beta.X)==TRUE )
  
  ####################################################################################################################
  ####  Second, we need to recode, e.g., If patterns are not standard (e.g., 1,3,4. need to recode it as 1,2,3)
  ####################################################################################################################
  for(j in 1:no.J.y){
    poss.val <- as.numeric( row.names(table(y[,j])) )
    no.cat.y[j] <- length(poss.val)
    #### Recoding
    for( i in 1:length(poss.val) ){
      y[which(y[,j]==poss.val[i]),j] <- i
    }
  }
  for(j in 1:no.J.x){
    poss.val <- as.numeric( row.names(table(x[,j])) )
    no.cat.x[j] <- length(poss.val)
    #### Recoding
    for( i in 1:length(poss.val) ){
      x[which(x[,j]==poss.val[i]),j] <- i
    }
  }
  
  ####  For a CFA model, we need alpha.x, beta.x, and phi.
  alpha.x.old <- ini.val$Alpha.X
  beta.x.old <- ini.val$Beta.X
  phi.old <- ini.val$Phi
  ####  For a linear SEM model, we also need alpha.y, beta.y, and theta.
  alpha.y.old <- ini.val$Alpha.Y
  beta.y.old <- ini.val$Beta.Y
  gamma.old <- ini.val$Gamma
  psi.old <- ini.val$Psi
  tau.old <- ini.val$Tau
  gamma.old <- ini.val$Gamma
  phi.old <- ini.val$Phi
  mu.old <- ini.val$Mu
  prop.old <- ini.val$Prop
  prop.all.old <- ini.val$Prop.All
  n.prop <- length(ini.val$Prop.All)
  
  
  ####################################################################################################################
  ####  Fourth, we need to determine the position of free parameters.
  ####################################################################################################################
  alpha.y.pos <- matrix( 0,nrow(ini.val$Alpha.Y),ncol(ini.val$Alpha.Y) )
  for( i in 1:no.J.y ){
    
    if( i==1 & binary.response==TRUE ){
      ####  Nothing happens
    } else {
      alpha.y.pos[ i,1:(no.cat.y[i]-1) ] <- NA
    }
    
  }
  alpha.tmp <- matrix( 1:(nrow(ini.val$Alpha.Y)*ncol(ini.val$Alpha.Y)),nrow(ini.val$Alpha.Y),ncol(ini.val$Alpha.Y) )
  alpha.tmp[ which(is.na(alpha.y.pos)==FALSE) ] <- NA
  alpha.y.pos.vec <- c(t(alpha.tmp)) ####
  alpha.y.pos.vec <- alpha.y.pos.vec[ which(is.na(alpha.y.pos.vec)==FALSE) ]
  
  
  alpha.x.pos <- matrix( 0,nrow(ini.val$Alpha.X),ncol(ini.val$Alpha.X) )
  for( i in 1:no.J.x ){
    alpha.x.pos[ i,1:(no.cat.x[i]-1) ] <- NA
    for(j in 1:(no.cat.x[i]-1)){
      if(is.na(est.pat$Alpha.X[i,j])==FALSE){
        alpha.x.pos[i,j] <- est.pat$Alpha.X[i,j]
      }
    }
  }
  alpha.tmp <- matrix( 1:(nrow(ini.val$Alpha.X)*ncol(ini.val$Alpha.X)),nrow(ini.val$Alpha.X),ncol(ini.val$Alpha.X) )
  alpha.tmp[ which(is.na(alpha.x.pos)==FALSE) ] <- NA
  alpha.x.pos.vec <- c(t(alpha.tmp)) ####
  alpha.x.pos.vec <- alpha.x.pos.vec[ which(is.na(alpha.x.pos.vec)==FALSE) ]
  
  ####  The first column of beta.y.pos is the number of unknown parameters 
  ####  The following columns are the element of the row in beta.y that is to be estimated
  ####  -9999 means that ther is nothing to estimate.
  max.beta.y <- max( rowSums( is.na(est.pat$Beta.Y)==TRUE ) )
  beta.tmp <- matrix( -9999,no.J.y,max.beta.y )
  
  for( j in 1:no.J.y ){
    na.pos <- which(is.na(est.pat$Beta.Y[j,])==TRUE)
    if( length(na.pos)>0 ){
      beta.tmp[j,1:length(na.pos)] <- na.pos
    }
  }
  beta.y.pos <- cbind( rowSums(beta.tmp!=-9999),beta.tmp )
  rm(beta.tmp)
  
  ###Same for beta.x.pos
  max.beta.x <- max( rowSums( is.na(est.pat$Beta.X)==TRUE ) )
  beta.tmp <- matrix( -9999,no.J.x,max.beta.x )
  for( j in 1:no.J.x ){
    na.pos <- which(is.na(est.pat$Beta.X[j,])==TRUE)
    if( length(na.pos)>0 ){
      beta.tmp[j,1:length(na.pos)] <- na.pos
    }
  }
  beta.x.pos <- cbind( rowSums(beta.tmp!=-9999),beta.tmp )
  rm(beta.tmp)
  
  ini.val$Psi
  ##Mixture and structural parameters
  psi.vec <- ini.val$Psi[which(is.na(est.pat$Psi))]
  tau.vec <- ini.val$Tau[which(is.na(est.pat$Tau))]
  gamma.vec <- ini.val$Gamma[which(is.na(est.pat$Gamma))]
  phi.vec <- ini.val$Phi[which(is.na(est.pat$Phi))]
  mu.vec <- as.vector(ini.val$Mu)
  prop.all.vec <- ini.val$Prop.All
  n.psi <- length(psi.vec)
  n.tau <- length(tau.vec)
  n.gamma <- length(gamma.vec)
  n.phi <- length(phi.vec)
  n.mu <- length(mu.vec)
  
  par.struct.old <- c(psi.vec,tau.vec,gamma.vec,phi.vec,mu.vec,prop.all.vec)
  
  ####################################################################################################################
  ########  If the order is larger than 1, we need to filter out nonzero higher-order derivatives to speed up the code.
  beta.yx <- rbind( cbind( est.pat$Beta.Y,matrix(0,no.J.y,no.K.x) ),
                    cbind( matrix(0,no.J.x,no.K.y),est.pat$Beta.X ) )
  beta.yx[ which(is.na(beta.yx)==FALSE) ] <- 0
  beta.yx[ which(is.na(beta.yx)==TRUE) ] <- 1
  
  deri.3rd <- FindUniqComb_jlmrst_QISEM( loadmat=beta.yx, noJ_y=no.J.y, noK_y=no.K.y)
  
  ####################################################################################################################
  ####  Fifth, we need to check which approximation method that we are using. Or do we?
  ####################################################################################################################
  
  ####Some things needed for the AGHQ approximation
  
  aghq.type <- 1
  
  ####  The method is AGHQ approximation
  no.node <- estimator$approx.order
  
  ########  Gather quadrature points and weights
  gh.xw <- gaussHermiteData(no.node)
  
  ########    Gather the unique combinations related with eta
  for( i in 1:no.K.y ){
    if(i==1){
      gh.uniqpos.y <- matrix( 0:(no.node-1), ncol=1)
      gh.point.y <- matrix(gh.xw$x,ncol=1)
    } else {
      gh.uniqpos.y <- cbind( matrix( 0:(no.node-1), ncol=1)%x%matrix(1,no.node^(i-1),1), matrix(1,no.node,1)%x%gh.uniqpos.y )
      gh.point.y <- cbind( matrix(gh.xw$x,ncol=1)%x%matrix(1,no.node^(i-1),1), matrix(1,no.node,1)%x%gh.point.y )
    }
  }
  for( i in 1:(no.K.y + no.K.x) ){
    if(i==1){
      gh.point <- matrix(gh.xw$x,ncol=1)
      gh.weight <- matrix(gh.xw$w,ncol=1)
    } else {
      gh.point <- cbind( matrix(gh.xw$x,ncol=1)%x%matrix(1,no.node^(i-1),1), matrix(1,no.node,1)%x%gh.point )
      gh.weight <- cbind( matrix(gh.xw$w,ncol=1)%x%matrix(1,no.node^(i-1),1), matrix(1,no.node,1)%x%gh.weight )
    }
  }
  gh.weight <- matrix( apply( cbind(gh.weight,exp(gh.point^2)),1,function(x) prod(x) ),ncol=1 )
  no.node.grid <- nrow(gh.point)
  gh.point.y <- t(gh.point.y)
  gh.point <- t(gh.point)
  
  ########    Go through all quadrature points to figure out the correponding positions for eta and xi respectively.
  gh.uniqpos.eta <- rep( NA, no.node.grid )
  for( i in 1:no.node.grid ){
    ####  The candiate vector of eta and xi
    eta.cand <- gh.point[ 1:no.K.y,i ]
    #xi.cand <- gh.point[ (no.K.y+1):(no.K.y+no.K.x),i ]
    ####  Match the candidate vector to target vector of eta and xi
    for( j in 1:ncol(gh.point.y) ){
      ####  The current target 
      eta.target <- gh.point.y[ 1:no.K.y,j ]
      if( all( (eta.cand-eta.target)==0 )==TRUE ){
        ####  eta.cand is the same as eta.target
        gh.uniqpos.eta[i] <- j - 1
        break
      }
    }
  }
  
  ###Maybe different number of quadrature poits with EM
  ####  The method is AGHQ approximation
  no.node.em <- estimator$approx.order.em
  
  ########  Gather quadrature points and weights
  gh.xw.em <- gaussHermiteData(no.node.em)
  
  ########    Gather the unique combinations related with eta
  for( i in 1:no.K.y ){
    if(i==1){
      gh.uniqpos.y.em <- matrix( 0:(no.node.em-1), ncol=1)
      gh.point.y.em <- matrix(gh.xw.em$x,ncol=1)
    } else {
      gh.uniqpos.y.em <- cbind( matrix( 0:(no.node.em-1), ncol=1)%x%matrix(1,no.node.em^(i-1),1), matrix(1,no.node.em,1)%x%gh.uniqpos.y.em )
      gh.point.y.em <- cbind( matrix(gh.xw.em$x,ncol=1)%x%matrix(1,no.node.em^(i-1),1), matrix(1,no.node.em,1)%x%gh.point.y.em )
    }
  }
  for( i in 1:(no.K.y + no.K.x) ){
    if(i==1){
      gh.point.em <- matrix(gh.xw.em$x,ncol=1)
      gh.weight.em <- matrix(gh.xw.em$w,ncol=1)
    } else {
      gh.point.em <- cbind( matrix(gh.xw.em$x,ncol=1)%x%matrix(1,no.node.em^(i-1),1), matrix(1,no.node.em,1)%x%gh.point.em )
      gh.weight.em <- cbind( matrix(gh.xw.em$w,ncol=1)%x%matrix(1,no.node.em^(i-1),1), matrix(1,no.node.em,1)%x%gh.weight.em )
    }
  }
  gh.weight.em <- matrix( apply( cbind(gh.weight.em,exp(gh.point.em^2)),1,function(x) prod(x) ),ncol=1 )
  no.node.grid.em <- nrow(gh.point.em)
  gh.point.y.em <- t(gh.point.y.em)
  gh.point.em <- t(gh.point.em)
  
  ########    Go through all quadrature points to figure out the correponding positions for eta and xi respectively.
  gh.uniqpos.eta <- rep( NA, no.node.grid )
  for( i in 1:no.node.grid ){
    ####  The candiate vector of eta and xi
    eta.cand <- gh.point[ 1:no.K.y,i ]
    #xi.cand <- gh.point[ (no.K.y+1):(no.K.y+no.K.x),i ]
    ####  Match the candidate vector to target vector of eta and xi
    for( j in 1:ncol(gh.point.y) ){
      ####  The current target 
      eta.target <- gh.point.y[ 1:no.K.y,j ]
      if( all( (eta.cand-eta.target)==0 )==TRUE ){
        ####  eta.cand is the same as eta.target
        gh.uniqpos.eta[i] <- j - 1
        break
      }
    }
  }
  
  
  
  ###########################################################
  ########    Duplication matrix for the third order derivative.
  ###########################################################
  for( k in 1:( no.K.y+no.K.x )){
    
    vecmat_k <- matrix( 0,( no.K.y+no.K.x )^2,nrow(deri.3rd$Uniq3) )
    ####  w.r.t. xi(k). d2h_dxi2 w.r.t. xi(ii) and xi(jj)
    count <- 1
    for( ii in 1:( no.K.y+no.K.x ) ){
      for( jj in 1:( no.K.y+no.K.x ) ){
        
        potential <- sort(c(k,ii,jj))
        
        same.logic <- FALSE
        for( j in 1:nrow(deri.3rd$Uniq3) ){
          vec.a <- c( deri.3rd$Uniq3[j,1:3]+1 )
          if( all( (vec.a-potential)==0 )==TRUE ){
            same.logic <- TRUE
            break
          }
          
        }
        if( same.logic==TRUE ){
          vecmat_k[count,j] <- 1.0
        }
        count <- count + 1 
        
      }
    }
    
    if( k==1 ){
      vecmat <- vecmat_k
    } else {
      vecmat <- rbind(vecmat,vecmat_k)
    }
    
  }
  
  ####################################################################################################################
  ####  Sixth, we start the BFGS algorithm
  ####################################################################################################################
  ########  Part I. Define functions
  ml.grad.alpha.beta <- function( par.alpha.beta ){
    
    ####  Assign alpha.y values
    alpha.y <- matrix( 0,no.J.y,ncol(alpha.y.old) )
    alpha.y[alpha.y.pos.vec] <- par.alpha.beta[c(1:length(alpha.y.pos.vec))]
    par.alpha.beta <- par.alpha.beta[-c(1:length(alpha.y.pos.vec))]
    ####  Assign beta.y values
    beta.y <- t(est.pat$Beta.Y)
    index <- which( is.na(beta.y)==TRUE )
    beta.y[index] <- par.alpha.beta[1:length(index)]
    beta.y <- t(beta.y)
    par.alpha.beta <- par.alpha.beta[-c(1:length(index))]
    ####  Assign alpha.x values
    alpha.x <- matrix( -9999,no.J.x,ncol(alpha.x.old) )
    alpha.x[alpha.x.pos.vec] <- par.alpha.beta[c(1:length(alpha.x.pos.vec))]
    par.alpha.beta <- par.alpha.beta[-c(1:length(alpha.x.pos.vec))]
    ####  Assign beta.x values
    beta.x <- t(est.pat$Beta.X)
    index <- which( is.na(beta.x)==TRUE )
    beta.x[index] <- par.alpha.beta[1:length(index)]
    beta.x <- t(beta.x)
    par.alpha.beta <- par.alpha.beta[-c(1:length(index))]
    
    grad.alpha.beta <- SPSEM_Probit_ML_Grad_alpha_beta_AGHQ(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],hess_in=Hess.array.latent.at.mode,
                                                            y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.old,alpha_y_pos=alpha.y.pos.vec,beta_y=beta.y.old,beta_y_pos=beta.y.pos,nbeta_y=n.beta.y,alpha_x=alpha.x.old,
                                                            alpha_x_pos=alpha.x.pos.vec,beta_x=beta.x.old,beta_x_pos=beta.x.pos,nbeta_x=n.beta.x,
                                                            psi=psi.old,tau=tau.old,gamma=gamma.old,phi=phi.old,mu=mu.old,prop_all=prop.all.old,ghp=gh.point, ghw=gh.weight, ghp_eta=gh.point.y, ghp_eta_pos=gh.uniqpos.eta,
                                                            uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat)
    return(grad.alpha.beta)
  }
  
  
  
  no.bfgs.em.steps <- 0
  max.abs.diff.tot <- 100
  log.lik.vec <- c()
  diff.ab.for.cont <- 100  #For evaluating whether 
  while(no.bfgs.em.steps < control$max.full.steps & max.abs.diff.tot>control$maxdif.par.all){
    #print(diff.ab.for.cont)
    #print(diff.ab.for.cont>control$maxdif.par.all)
    
    
    ########  Part II. The current values of all parameters
    curr.par <- NULL
    ####  alpha.y and beta.y 
    for( i in 1:no.J.y ){
      if( i==1 & binary.response==TRUE ){
        ####  Nothing happens
      } else {
        curr.par <- c( curr.par,alpha.y.old[i,1:(no.cat.y[i]-1)] )
      }
    }
    est.index <- which( is.na( t(est.pat$Beta.Y) )==TRUE )
    curr.par <- c(curr.par,t(beta.y.old)[est.index])
    ####  alpha.x and beta.x 
    est.index <- which( is.na(t(est.pat$Alpha.X))==TRUE)
    curr.par <- c( curr.par,t(alpha.x.old)[est.index])
    
    est.index <- which( is.na( t(est.pat$Beta.X) )==TRUE )
    curr.par <- c(curr.par,t(beta.x.old)[est.index])
    
    curr.par.alpha.beta <- curr.par
    npar.alpha.beta <- length(curr.par.alpha.beta)
    
    ####  Psi matrix
    est.index <- which( is.na(my_vech( x=est.pat$Psi,diagonal=TRUE ))==TRUE )
    curr.par <- c(curr.par,my_vech( x=psi.old,diagonal=TRUE )[est.index])
    
    est.index <- which( is.na( t(est.pat$Tau) )==TRUE )
    curr.par <- c(curr.par,t(tau.old)[est.index])
    
    ##Gamma goes by column since components are by column
    est.index <- which( is.na(est.pat$Gamma)==TRUE )
    curr.par <- c(curr.par,gamma.old[est.index])
    
    na.index <- matrix(0,ncol=ncol(phi.old),nrow=nrow(phi.old))
    
    ##Find which inices of in phi that need to be estimated. phi is n.prop symmetric matrices no.K.x^2-matrices beside each other
    for(m in 1:n.prop){
      for(i in 1:no.K.x){
        for(j in 1:i){
          if(is.na(est.pat$Phi[i,(m-1)*no.K.x+j]))
            na.index[i,(m-1)*no.K.x+j] <- NA
        }
      }
    }
    
    #phi goes by column. Makes more sence than by row because of the block structure by columns of phi
    est.index <- which(is.na(na.index)==TRUE)
    curr.par <- c(curr.par,phi.old[est.index])
    
    est.index <- which(is.na(mu.old)==FALSE)
    curr.par <- c(curr.par,mu.old[est.index])
    
    ##The only proportions to estimate are the unrestricted ones.
    curr.par <- c(curr.par,prop.all.old[1:(n.prop-1)])  
    #########  Part III. Gather some info for the BFGS algorithm and assign the initial hessian matrix
    if( is.null( control$maxupd.bfgs )==TRUE ){
      control$maxupd.bfgs <- Inf
    }
    npar <- length(curr.par)
    eta.xi.est <- eta.xi.zero <- matrix( 0,n,no.K.y+no.K.x )
    
    
    eta.xi.array.est <- array(NA,dim=c(n,no.K.yx,n.prop))
    Hess.array.latent.at.mode <- array(NA,c(n*no.K.yx,no.K.yx,n.prop))
    
    for(m in 1:n.prop){
      ##Estimate the mode of component m with Newton-Raphson, hence .NR
      #sourceCpp('a010.cpp', rebuild=TRUE )
      mode.m.obj <- UpdateEtaXiProbit_m_SPSEM(m,eta.xi.est[,1:no.K.y,drop=FALSE],eta.xi.est[,(no.K.y+1):(no.K.x+no.K.y),drop=FALSE],y,x,
                                              no.cat.y,no.cat.x,alpha.y.old,beta.y.old,alpha.x.old,beta.x.old,psi.old,
                                              tau.old[,m],gamma.old[,((m-1)*no.K.x+1):(no.K.x*m),drop=FALSE],phi.old[,((m-1)*no.K.x+1):(no.K.x*m),drop=FALSE],
                                              mu.old[,m],prop.old[m],control$maxit.latent,control$maxdif.latent,control$maxupd.latent)
      
      eta.xi.m.est.NR.before.check <- mode.m.obj$est.mode
      
      ####  To avoid the code converges to a stationary point, we will check the Hessian matrix before proceed.
      non.converge <- which( mode.m.obj$ConvergeCheck[,3]==0 )
      if( length(non.converge)>0 ){
        print(length(non.converge))
        ########  If we have nonconverged subjects, we randomly generate control$random.latent starting values and use the one with the highest likelihood value as the starting value.
        for( i in 1:length(non.converge) ){
          #print(i)
          
          random.xi.ini <- matrix( rnorm(control$random.latent*no.K.x), nrow=control$random.latent, ncol=no.K.x )
          random.eta.ini <- matrix( rnorm(control$random.latent*no.K.y), nrow=control$random.latent, ncol=no.K.y )
          
          ####  Find the best starting value
          htilde.temp <- rep(NA,control$random.latent)
          for( j in 1:control$random.latent ){
            htilde.temp[j] <- h_im_probitLink_fun(m,eta_i=random.eta.ini[j,,drop=FALSE], xi_i=random.xi.ini[j,,drop=FALSE],y_i=y[non.converge[i],,drop=FALSE], x_i=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x,
                                                  alpha_y=alpha.y.old,beta_y=beta.y.old, alpha_x=alpha.x.old, beta_x=beta.x.old,psi=psi.old,tau_m=tau.old[,m],gamma_m=gamma.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],phi_m=phi.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],
                                                  mu_m=mu.old[,m],prop_m=prop.all.old[m])
          }
          
          opt.index <- which.max( htilde.temp )
          current.update <- UpdateEtaXiProbit_m_SPSEM(m,eta=random.eta.ini[opt.index,,drop=FALSE], xi=random.xi.ini[opt.index,,drop=FALSE],y=y[non.converge[i],,drop=FALSE], x=x[non.converge[i],,drop=FALSE],
                                                      noL_y=no.cat.y, noL_x=no.cat.x,alpha_y=alpha.y.old,beta_y=beta.y.old,alpha_x=alpha.x.old,beta_x=beta.x.old,
                                                      psi=psi.old,tau_m=tau.old[,m],gamma_m=gamma.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],phi_m=phi.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],
                                                      mu_m=mu.old[,m],prop_m=prop.all.old[m],maxit=control$maxit.latent,maxdif=control$maxdif.latent,maxupd=control$maxupd.latent)
          
          ####
          if( current.update$ConvergeCheck[1,3]==1 ){
            
            ########  Then the new starting value is converged.
            mode.m.obj$est.mode[ non.converge[i], ] <- current.update$est.mode[1,,drop=FALSE]
            mode.m.obj$ConvergeCheck[ non.converge[i], ] <- current.update$ConvergeCheck[1,,drop=FALSE]
            mode.m.obj$Hess_latent_new[ ((non.converge[i]-1)*no.K.x):(non.converge[i]*no.K.x), ] <- current.update$Hess_latent_new
            mode.m.obj$grad_latent_new[ non.converge[i], ] <-  current.update$grad_latent_new[1,]
          }
          
          
        }
      }
      
      eta.xi.m.est.NR <- mode.m.obj$est.mode
      Hess.m.latent.at.mode <- mode.m.obj$Hess_latent_new
      
      eta.xi.array.est[,,m] <- eta.xi.m.est.NR
      Hess.array.latent.at.mode[,,m] <- Hess.m.latent.at.mode
    }
    
    ########  The current gradient and function value
    
    
    g1.mat.alpha.beta <- -1.0*SPSEM_Probit_ML_Grad_alpha_beta_AGHQ(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],hess_in=Hess.array.latent.at.mode,
                                                                   y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.old,alpha_y_pos=alpha.y.pos.vec,beta_y=beta.y.old,beta_y_pos=beta.y.pos,nbeta_y=n.beta.y,alpha_x=alpha.x.old,
                                                                   alpha_x_pos=alpha.x.pos.vec,beta_x=beta.x.old,beta_x_pos=beta.x.pos,nbeta_x=n.beta.x,
                                                                   psi=psi.old,tau=tau.old,gamma=gamma.old,phi=phi.old,mu=mu.old,prop_all=prop.all.old,ghp=gh.point, ghw=gh.weight, ghp_eta=gh.point.y, ghp_eta_pos=gh.uniqpos.eta,
                                                                   uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat,account=control$account)
    
    
    
    
    
    func.val <- -1.0*SPSEM_Probit_ML_Object(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],
                                            y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.old,beta_y=beta.y.old,alpha_x=alpha.x.old,beta_x=beta.x.old,
                                            psi=psi.old,tau=tau.old,gamma=gamma.old,phi=phi.old,mu=mu.old,prop_all=prop.all.old,ghp=gh.point,ghw=gh.weight)
    
    
    
    if(diff.ab.for.cont>control$maxdif.par.all){
      
      bfgs.k <- 1
      curr.diff.alpha.beta <- 1
      ########  The current gradient value
      if(no.bfgs.em.steps==0){
        dmat0.alpha.beta <- solve(g1.mat.alpha.beta%*%t(g1.mat.alpha.beta))
      }
      g1.alpha.beta <- matrix( rowSums( g1.mat.alpha.beta ),ncol=1 )
      
      
      ########  BFGS iteration starts here.
      proceed <- TRUE
      func.val.upd <- -1e100
      #i.step <- 1
      while(proceed){
        ########  Obtain a new direction and update the parameters with the step length 1.
        ########    But we will not allow the parameters to be freely updated, in the sense that the maximum step is bounded by a user-specified value control$maxupd.bfgs.
        ########    The cost is the speed but hopefully we gain some stability.
        g0.alpha.beta <- g1.alpha.beta
        s0.alpha.beta <- -dmat0.alpha.beta%*%g0.alpha.beta
        if( max(abs(s0.alpha.beta)) > control$maxupd.bfgs ){
          s0.alpha.beta <- control$maxupd.bfgs*s0.alpha.beta/max(abs(s0.alpha.beta))
        }
        upd.par.keep.alpha.beta <- upd.par.alpha.beta <- curr.par.alpha.beta + s0.alpha.beta
        
        ####  Assign alpha.y values
        alpha.y.old <- matrix( 0,no.J.y,ncol(alpha.y.old) )
        alpha.y.old[alpha.y.pos.vec] <- upd.par.alpha.beta[c(1:length(alpha.y.pos.vec))]
        upd.par.alpha.beta <- upd.par.alpha.beta[-c(1:length(alpha.y.pos.vec))]
        ####  Assign beta.y values
        beta.y.old <- t(est.pat$Beta.Y)
        index <- which( is.na(beta.y.old)==TRUE )
        beta.y.old[index] <- upd.par.alpha.beta[1:length(index)]
        beta.y.old <- t(beta.y.old)
        upd.par.alpha.beta <- upd.par.alpha.beta[-c(1:length(index))]
        ####  Assign alpha.x values
        alpha.x.old <- est.pat$Alpha.X
        alpha.x.old[alpha.x.pos.vec] <- upd.par.alpha.beta[c(1:length(alpha.x.pos.vec))]
        upd.par.alpha.beta <- upd.par.alpha.beta[-c(1:length(alpha.x.pos.vec))]
        ####  Assign beta.x values
        beta.x.old <- t(est.pat$Beta.X)
        index <- which( is.na(beta.x.old)==TRUE )
        beta.x.old[index] <- upd.par.alpha.beta[1:length(index)]
        beta.x.old <- t(beta.x.old)
        upd.par.alpha.beta <- upd.par.alpha.beta[-c(1:length(index))]
        
        
        for(m in 1:n.prop){
          eta.xi.est <- eta.xi.array.est[,,m]
          ##Estimate the mode of component m with Newton-Raphson, hence .NR
          #sourceCpp('a018.cpp', rebuild=TRUE )
          mode.m.obj <- UpdateEtaXiProbit_m_SPSEM(m,eta.xi.est[,1:no.K.y,drop=FALSE],eta.xi.est[,(no.K.y+1):(no.K.x+no.K.y),drop=FALSE],y,x,
                                                  no.cat.y,no.cat.x,alpha.y.old,beta.y.old,alpha.x.old,beta.x.old,psi.old,
                                                  tau.old[,m],gamma.old[,((m-1)*no.K.x+1):(no.K.x*m),drop=FALSE],phi.old[,((m-1)*no.K.x+1):(no.K.x*m),drop=FALSE],
                                                  mu.old[,m],prop.old[m],control$maxit.latent,control$maxdif.latent,control$maxupd.latent)
          
          eta.xi.m.est.NR.before.check <- mode.m.obj$est.mode
          
          ####  To avoid the code converges to a stationary point, we will check the Hessian matrix before proceed.
          non.converge <- which( mode.m.obj$ConvergeCheck[,3]==0 )
          if( length(non.converge)>0 ){
            
            ########  If we have nonconverged subjects, we randomly generate control$random.latent starting values and use the one with the highest likelihood value as the starting value.
            for( i in 1:length(non.converge) ){
              #(i)
              
              random.xi.ini <- matrix( rnorm(control$random.latent*no.K.x), nrow=control$random.latent, ncol=no.K.x )
              random.eta.ini <- matrix( rnorm(control$random.latent*no.K.y), nrow=control$random.latent, ncol=no.K.y )
              
              ####  Find the best starting value
              htilde.temp <- rep(NA,control$random.latent)
              for( j in 1:control$random.latent ){
                htilde.temp[j] <- h_im_probitLink_fun(m,eta_i=random.eta.ini[j,,drop=FALSE], xi_i=random.xi.ini[j,,drop=FALSE],y_i=y[non.converge[i],,drop=FALSE], x_i=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x,
                                                      alpha_y=alpha.y.old,beta_y=beta.y.old, alpha_x=alpha.x.old, beta_x=beta.x.old,psi=psi.old,tau_m=tau.old[,m],gamma_m=gamma.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],phi_m=phi.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],
                                                      mu_m=mu.old[,m],prop_m=prop.all.old[m])
              }
              
              opt.index <- which.max( htilde.temp )
              current.update <- UpdateEtaXiProbit_m_SPSEM(m,eta=random.eta.ini[opt.index,,drop=FALSE], xi=random.xi.ini[opt.index,,drop=FALSE],y=y[non.converge[i],,drop=FALSE], x=x[non.converge[i],,drop=FALSE],
                                                          noL_y=no.cat.y, noL_x=no.cat.x,alpha_y=alpha.y.old,beta_y=beta.y.old,alpha_x=alpha.x.old,beta_x=beta.x.old,
                                                          psi=psi.old,tau_m=tau.old[,m],gamma_m=gamma.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],phi_m=phi.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],
                                                          mu_m=mu.old[,m],prop_m=prop.all.old[m],maxit=control$maxit.latent,maxdif=control$maxdif.latent,maxupd=control$maxupd.latent)
              
              ####
              if( current.update$ConvergeCheck[1,3]==1 ){
                
                ########  Then the new starting value is converged.
                mode.m.obj$est.mode[ non.converge[i], ] <- current.update$est.mode[1,,drop=FALSE]
                mode.m.obj$ConvergeCheck[ non.converge[i], ] <- current.update$ConvergeCheck[1,,drop=FALSE]
                mode.m.obj$Hess_latent_new[ ((non.converge[i]-1)*no.K.x):(non.converge[i]*no.K.x), ] <- current.update$Hess_latent_new
                mode.m.obj$grad_latent_new[ non.converge[i], ] <-  current.update$grad_latent_new[1,]
              }
              
              
            }
          }
          
          eta.xi.m.est.NR <- mode.m.obj$est.mode
          Hess.m.latent.at.mode <- mode.m.obj$Hess_latent_new
          
          eta.xi.array.est[,,m] <- eta.xi.m.est.NR
          Hess.array.latent.at.mode[,,m] <- Hess.m.latent.at.mode
        }
        
        ########  The current gradient and function value
        
        g1.mat.alpha.beta <- -1.0*SPSEM_Probit_ML_Grad_alpha_beta_AGHQ(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],hess_in=Hess.array.latent.at.mode,
                                                                       y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.old,alpha_y_pos=alpha.y.pos.vec,beta_y=beta.y.old,beta_y_pos=beta.y.pos,nbeta_y=n.beta.y,alpha_x=alpha.x.old,
                                                                       alpha_x_pos=alpha.x.pos.vec,beta_x=beta.x.old,beta_x_pos=beta.x.pos,nbeta_x=n.beta.x,
                                                                       psi=psi.old,tau=tau.old,gamma=gamma.old,phi=phi.old,mu=mu.old,prop_all=prop.all.old,ghp=gh.point, ghw=gh.weight, ghp_eta=gh.point.y, ghp_eta_pos=gh.uniqpos.eta,
                                                                       uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat,account=control$account)
        
        
        func.val.upd <- -1.0*SPSEM_Probit_ML_Object(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],
                                                    y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.old,beta_y=beta.y.old,alpha_x=alpha.x.old,beta_x=beta.x.old,
                                                    psi=psi.old,tau=tau.old,gamma=gamma.old,phi=phi.old,mu=mu.old,prop_all=prop.all.old,ghp=gh.point,ghw=gh.weight)
        
        ##For evaluating whether bfgs has converged
        if(bfgs.k==1){
          diff.ab.for.cont <- max( abs(upd.par.keep.alpha.beta-curr.par.alpha.beta) )
        }
        #print(curr.diff.ab.for.cont)
        ########  The updated values are used as old values in the next step.
        if(func.val.upd<func.val){
          curr.diff.alpha.beta <- max( abs(upd.par.keep.alpha.beta-curr.par.alpha.beta) )
          curr.par.alpha.beta <- upd.par.keep.alpha.beta
          #func.val <- func.val.upd
          g1.alpha.beta <- matrix( rowSums( g1.mat.alpha.beta ),ncol=1 )
          y0.alpha.beta <- g1.alpha.beta - g0.alpha.beta
          
          
          
          ####  Update dmat
          dmat0.alpha.beta <- ( diag(1,npar.alpha.beta)-s0.alpha.beta%*%t(y0.alpha.beta)/c(t(y0.alpha.beta)%*%s0.alpha.beta) )%*%dmat0.alpha.beta%*%( diag(1,npar.alpha.beta)-y0.alpha.beta%*%t(s0.alpha.beta)/c(t(y0.alpha.beta)%*%s0.alpha.beta) ) + s0.alpha.beta%*%t(s0.alpha.beta)/(c(t(y0.alpha.beta)%*%s0.alpha.beta))
        }else{
          curr.diff.alpha.beta <- 0
        }
        
        cat('BFGS step ', bfgs.k, ' The diff in alpha/beta is ',curr.diff.alpha.beta , '. The function value is ', round(func.val.upd,4), '\n', sep='')
        
        bfgs.k <- bfgs.k + 1
        
        if(bfgs.k>control$bfgs.steps | func.val.upd>func.val){
          proceed <- FALSE
        }else{
          proceed <- TRUE
        }
        func.val <- func.val.upd 
        
      }
      
      
    }
    
    ################################
    ####Begin the EM algorithm 
    #################################
    
    
    
    list.upd.struct.par <- update_struct_aghq(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],
                                              y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.old,beta_y=beta.y.old,alpha_x=alpha.x.old,beta_x=beta.x.old,
                                              psi=psi.old,tau=tau.old,gamma=gamma.old,phi=phi.old,mu=mu.old,prop_all=prop.all.old,ghp=gh.point.em,ghw=gh.weight.em)
    
    psi.null <- length(which(is.na(est.pat$Psi)))==0
    if(psi.null==FALSE){
      psi.vec <- list.upd.struct.par$psi_upd[which(is.na(est.pat$Psi))]
    }
    tau.vec <- list.upd.struct.par$tau_upd[which(is.na(est.pat$Tau))]
    gamma.vec <- list.upd.struct.par$gamma_upd[which(is.na(est.pat$Gamma))]
    phi.vec <- list.upd.struct.par$phi_upd[which(is.na(est.pat$Phi))]
    mu.vec <- as.vector(list.upd.struct.par$mu_upd)
    prop.all.vec <- list.upd.struct.par$prop_all_upd
    n.psi <- length(psi.vec)
    n.tau <- length(tau.vec)
    n.gamma <- length(gamma.vec)
    n.phi <- length(phi.vec)
    n.mu <- length(mu.vec)
    
    if(psi.null==FALSE){
      upd.par.struct <- c(psi.vec,tau.vec,gamma.vec,phi.vec,mu.vec,prop.all.vec)
    }else{
      upd.par.struct <- c(tau.vec,gamma.vec,phi.vec,mu.vec,prop.all.vec)
    }
    
    
    diff.par.struct <- upd.par.struct - par.struct.old
    max.abs.diff.par.struct <- max(abs(diff.par.struct))
    
    
    ###Probably don't need both this and the optimise..
    if(max.abs.diff.par.struct>control$maxupd.struct){
      diff.par.struct <- diff.par.struct/max.abs.diff.par.struct*control$maxupd.struct
    }
    
    
    
    
    ##############Testing
    ##Minimize the negative observed likelihood with respect to the step size
    #scale.struct.step the scaling of the step in the parameters in the EM step
    
    
    
    log.lik.struct.for.optim <- function(scale.struct.step){
      diff.par.struct.local <- scale.struct.step*diff.par.struct
      
      upd.par.local <- par.struct.old + diff.par.struct.local
      
      if(psi.null==FALSE){
        index <- which(is.na(est.pat$Psi))
        psi.old[index] <- upd.par.local[1:n.psi]
        upd.par.local <- upd.par.local[-c(1:n.psi)]
      }
      
      index <- which(is.na(est.pat$Tau))
      tau.old[index] <- upd.par.local[1:n.tau]
      upd.par.local <- upd.par.local[-c(1:n.tau)]
      
      index <- which(is.na(est.pat$Gamma))
      gamma.old[index] <- upd.par.local[1:n.gamma]
      upd.par.local <- upd.par.local[-c(1:n.gamma)]
      
      index <- which(is.na(est.pat$Phi))
      phi.old[index] <- upd.par.local[1:n.phi]
      upd.par.local <- upd.par.local[-c(1:n.phi)]
      
      index <- c(1:n.mu)
      mu.old[index] <- upd.par.local[1:n.mu]
      upd.par.local <- upd.par.local[-c(1:n.mu)]
      
      index <- c(1:n.prop)
      prop.all.old[index] <- upd.par.local[1:n.prop]
      upd.par.local <- upd.par.local[-c(1:n.prop)] 
      
      func.val.local <- -1.0*SPSEM_Probit_ML_Object(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],
                                                    y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.old,beta_y=beta.y.old,alpha_x=alpha.x.old,beta_x=beta.x.old,
                                                    psi=psi.old,tau=tau.old,gamma=gamma.old,phi=phi.old,mu=mu.old,prop_all=prop.all.old,ghp=gh.point.em,ghw=gh.weight.em)
      return(func.val.local)
      
    }
    
    scale.em.step <- optimise(f=log.lik.struct.for.optim,interval=control$em.scale.lim)$minimum
    
    cat('The scaling of the EM step is ',scale.em.step , '\n', sep='')
    
    diff.par.struct <- diff.par.struct*scale.em.step
    
    
    
    
    ##############################
    
    
    
    
    upd.par.struct <- upd.par.tmp <- par.struct.old + diff.par.struct
    
    if(psi.null==FALSE){
      index <- which(is.na(est.pat$Psi))
      psi.old[index] <- upd.par.tmp[1:n.psi]
      upd.par.tmp <- upd.par.tmp[-c(1:n.psi)]
    }
    
    index <- which(is.na(est.pat$Tau))
    tau.old[index] <- upd.par.tmp[1:n.tau]
    upd.par.tmp <- upd.par.tmp[-c(1:n.tau)]
    
    index <- which(is.na(est.pat$Gamma))
    gamma.old[index] <- upd.par.tmp[1:n.gamma]
    upd.par.tmp <- upd.par.tmp[-c(1:n.gamma)]
    
    index <- which(is.na(est.pat$Phi))
    phi.old[index] <- upd.par.tmp[1:n.phi]
    upd.par.tmp <- upd.par.tmp[-c(1:n.phi)]
    
    index <- c(1:n.mu)
    mu.old[index] <- upd.par.tmp[1:n.mu]
    upd.par.tmp <- upd.par.tmp[-c(1:n.mu)]
    
    index <- c(1:n.prop)
    prop.all.old[index] <- upd.par.tmp[1:n.prop]
    upd.par.tmp <- upd.par.tmp[-c(1:n.prop)] 
    
    prop.old <- prop.all.old[1:(n.prop-1)]
    
    
    
    par.struct.old <- upd.par.struct
    
    ##Calculate the function value for the new parameters
    
    for(m in 1:n.prop){
      eta.xi.est <- eta.xi.array.est[,,m]
      ##Estimate the mode of component m with Newton-Raphson, hence .NR
      #sourceCpp('a010.cpp', rebuild=TRUE )
      mode.m.obj <- UpdateEtaXiProbit_m_SPSEM(m,eta.xi.est[,1:no.K.y,drop=FALSE],eta.xi.est[,(no.K.y+1):(no.K.x+no.K.y),drop=FALSE],y,x,
                                              no.cat.y,no.cat.x,alpha.y.old,beta.y.old,alpha.x.old,beta.x.old,psi.old,
                                              tau.old[,m],gamma.old[,((m-1)*no.K.x+1):(no.K.x*m),drop=FALSE],phi.old[,((m-1)*no.K.x+1):(no.K.x*m),drop=FALSE],
                                              mu.old[,m],prop.old[m],control$maxit.latent,control$maxdif.latent,control$maxupd.latent)
      
      eta.xi.m.est.NR.before.check <- mode.m.obj$est.mode
      
      ####  To avoid the code converges to a stationary point, we will check the Hessian matrix before proceed.
      non.converge <- which( mode.m.obj$ConvergeCheck[,3]==0 )
      if( length(non.converge)>0 ){
        
        ########  If we have nonconverged subjects, we randomly generate control$random.latent starting values and use the one with the highest likelihood value as the starting value.
        for( i in 1:length(non.converge) ){
          #(i)
          
          random.xi.ini <- matrix( rnorm(control$random.latent*no.K.x), nrow=control$random.latent, ncol=no.K.x )
          random.eta.ini <- matrix( rnorm(control$random.latent*no.K.y), nrow=control$random.latent, ncol=no.K.y )
          
          ####  Find the best starting value
          htilde.temp <- rep(NA,control$random.latent)
          for( j in 1:control$random.latent ){
            htilde.temp[j] <- h_im_probitLink_fun(m,eta_i=random.eta.ini[j,,drop=FALSE], xi_i=random.xi.ini[j,,drop=FALSE],y_i=y[non.converge[i],,drop=FALSE], x_i=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x,
                                                  alpha_y=alpha.y.old,beta_y=beta.y.old, alpha_x=alpha.x.old, beta_x=beta.x.old,psi=psi.old,tau_m=tau.old[,m],gamma_m=gamma.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],phi_m=phi.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],
                                                  mu_m=mu.old[,m],prop_m=prop.all.old[m])
          }
          
          opt.index <- which.max( htilde.temp )
          current.update <- UpdateEtaXiProbit_m_SPSEM(m,eta=random.eta.ini[opt.index,,drop=FALSE], xi=random.xi.ini[opt.index,,drop=FALSE],y=y[non.converge[i],,drop=FALSE], x=x[non.converge[i],,drop=FALSE],
                                                      noL_y=no.cat.y, noL_x=no.cat.x,alpha_y=alpha.y.old,beta_y=beta.y.old,alpha_x=alpha.x.old,beta_x=beta.x.old,
                                                      psi=psi.old,tau_m=tau.old[,m],gamma_m=gamma.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],phi_m=phi.old[,((m-1)*no.K.x+1):(m*no.K.x),drop=FALSE],
                                                      mu_m=mu.old[,m],prop_m=prop.all.old[m],maxit=control$maxit.latent,maxdif=control$maxdif.latent,maxupd=control$maxupd.latent)
          
          ####
          if( current.update$ConvergeCheck[1,3]==1 ){
            
            ########  Then the new starting value is converged.
            mode.m.obj$est.mode[ non.converge[i], ] <- current.update$est.mode[1,,drop=FALSE]
            mode.m.obj$ConvergeCheck[ non.converge[i], ] <- current.update$ConvergeCheck[1,,drop=FALSE]
            mode.m.obj$Hess_latent_new[ ((non.converge[i]-1)*no.K.x):(non.converge[i]*no.K.x), ] <- current.update$Hess_latent_new
            mode.m.obj$grad_latent_new[ non.converge[i], ] <-  current.update$grad_latent_new[1,]
          }
          
          
        }
      }
      
      eta.xi.m.est.NR <- mode.m.obj$est.mode
      Hess.m.latent.at.mode <- mode.m.obj$Hess_latent_new
      
      eta.xi.array.est[,,m] <- eta.xi.m.est.NR
      Hess.array.latent.at.mode[,,m] <- Hess.m.latent.at.mode
    }
    
    func.val.upd <- -1.0*SPSEM_Probit_ML_Object(mode_eta_in=eta.xi.array.est[,1:no.K.y,,drop=FALSE],mode_xi_in=eta.xi.array.est[,(no.K.y+1):(no.K.x+no.K.y),,drop=FALSE],
                                                y=y,x=x,noL_y=no.cat.y,noL_x=no.cat.x,alpha_y=alpha.y.old,beta_y=beta.y.old,alpha_x=alpha.x.old,beta_x=beta.x.old,
                                                psi=psi.old,tau=tau.old,gamma=gamma.old,phi=phi.old,mu=mu.old,prop_all=prop.all.old,ghp=gh.point,ghw=gh.weight)
    
    
    cat('(EM) The max abs diff in struct is ',max.abs.diff.par.struct , '. The function value is ', round(func.val.upd,4), '\n', sep='')
    #print(round(curr.par,digits=2))
    #print(diff.par.struct)
    no.bfgs.em.steps <- no.bfgs.em.steps + 1
    
    log.lik.vec[no.bfgs.em.steps] <- func.val.upd
    ######
    ##Evaluate the full length
    #max.abs.diff.tot <- max(max.abs.diff.par.struct,curr.diff.alpha.beta)
    max.abs.diff.tot <- max(max.abs.diff.par.struct,diff.ab.for.cont)
    
    #####
    
  }
  
  
  ####################################################################################################################
  ####  Sixth, we gather the results from the BFGS algorithm
  ####################################################################################################################
  res <- list()
  res$method <- paste( 'order', estimator$approx.order)
  res$par <- c(curr.par)
  par.est.mat <- list()
  par.est.mat$Alpha.X <- alpha.x.old
  par.est.mat$Beta.X <- beta.x.old
  par.est.mat$Phi <- phi.old
  par.est.mat$Alpha.Y <- alpha.y.old
  par.est.mat$Beta.Y <- beta.y.old
  par.est.mat$Psi <- psi.old
  par.est.mat$Tau <- tau.old
  par.est.mat$Gamma <- gamma.old
  par.est.mat$Phi <- phi.old
  par.est.mat$Mu <- mu.old
  par.est.mat$Prop.All <- prop.all.old
  
  
  converge <- list()
  #Check if phi is positive definite
  phi.pos.def <- TRUE
  for(m in 1:no.K.x){
    evaluate <- eigen(phi.old[1:no.K.x,((m-1)*no.K.x+1):(m*no.K.x)])$values>0 
    for(mm in 1:length(evaluate)){
      if(evaluate[mm]==FALSE){
        phi.pos.def <- FALSE
      }
    }
  }
  
  psi.pos.def <- TRUE
  evaluate <- eigen(psi.old)$values>0
  for(mm in 1:length(evaluate)){
    if(evaluate[mm]==FALSE){
      psi.pos.def <- FALSE
    }
  }
  res$par.mat <- par.est.mat
  if (no.bfgs.em.steps<control$max.full.steps & psi.pos.def & phi.pos.def ){
    converge.total <- TRUE
  }else{
    converge.total <- FALSE
  }
  
  converge$phi.pos.def <- phi.pos.def
  converge$psi.pos.def <- psi.pos.def
  converge$no.bfgs.em.steps <- no.bfgs.em.steps
  converge$converge.total <- converge.total
  
  res$converge <- converge
  res$log.lik.vec <- log.lik.vec
  res$log.lik <- func.val.upd
  res$ini.val <- ini.val
  res$change <- "yes"
  return(res)
  
}

NQuest <- dim(sallis)[2]
N <- dim(sallis)[1]   #Sample size
table_mat <- matrix(NA,nrow=NQuest,ncol=7)
for (k in 1:NQuest){
  table_mat[k,] <- table(sallis[,k])
}

#Observed variables, indicators of latent variables:
#Goal congruence (GC, xi1), Environmental uncertainty (EU, xi2), Relationship trust (RT, xi3): exogenous
#Relationship performance (RP, eta1), Relationship learning (RL, eta2): endogenous
#OBS.X <- cbind(sallis$Q22,sallis$Q28,sallis$Q33)
OBS.X <- cbind(sallis$Q14,sallis$Q15,sallis$Q16,sallis$Q21,sallis$Q28,sallis$Q33)
OBS.Y <- cbind(sallis$Q44,sallis$Q45,sallis$Q46)

######################

Link <- 'probit'
Control <- list(maxit.latent=200, maxdif.latent=1e-10,maxdif.par.all=1e-2, maxupd.latent=0.2,maxupd.bfgs=0.3,maxupd.struct=0.3,em.scale.lim=c(1.0,3.0),random.latent=1000,bfgs.steps=3,em.steps=10,max.full.steps=1000,account=1)
Estimator <- list(approx.order=5,approx.order.em=5)

#Initiate true parameters (1 xi 1 eta 3 components)
Ini.Val <- list()
No.Cat <- 7



Ini.Val$Beta.X <- kronecker(diag(2),c(1.0,0.8,0.6))
J.X <- nrow(Ini.Val$Beta.X)
K.X <- ncol(Ini.Val$Beta.X)
Ini.Val$Beta.Y <- matrix(c(1.0,0.8,0.6),3,1)
J.Y <- nrow(Ini.Val$Beta.Y)
K.Y <- ncol(Ini.Val$Beta.Y)
Ini.Val$Alpha.X <- matrix(c(rep(-2,J.X),rep(-1,J.X),rep(0,J.X),rep(1,J.X),rep(2,J.X),rep(3,J.X)),nrow=J.X)

Ini.Val$Alpha.Y <- Ini.Val$Alpha.X[1:J.Y,]
Ini.Val$Prop <- matrix(c(0.33,0.33),)  #Free proportions
Ini.Val$Prop.All <- rbind(Ini.Val$Prop,1-sum(Ini.Val$Prop))
Ini.Val$N.prop <- length(Ini.Val$Prop.All)

Ini.Val$Phi <- cbind(diag(0.5,2),diag(0.5,2),diag(0.5,2))

Ini.Val$Psi <- matrix(c(0.2),nrow=K.Y)

Ini.Val$Tau <- matrix(c(-1,0,0.4),nrow=K.Y)  #One column per component of length K.Y
Ini.Val$Gamma <- matrix(c(-0.5,0.0,0.0,0.0,0.5,0.0),nrow=K.Y)


No.Cat.Y.vec <- rep(No.Cat,J.Y)
No.Cat.X.vec <- rep(No.Cat,J.X)

Ini.Val$Mu <- matrix(c(0,-1,0,0,0,1),ncol=Ini.Val$N.prop,nrow=K.X)

Est.Pat <- list()
Est.Pat$Beta.X <- matrix(c(NA,1,NA,0,0,0,0,0,0,1,NA,NA),ncol=K.X)
Est.Pat$Beta.Y <- matrix(c(NA,1,NA),ncol=K.Y)
Est.Pat$Psi <- matrix(c(NA))
Est.Pat$Tau <- matrix(c(0,NA,NA),ncol=Ini.Val$N.prop)  #Need one restriction per eta
Est.Pat$Gamma <- matrix(rep(NA,K.X*Ini.Val$N.prop),nrow=K.Y)
Est.Pat$Phi <- matrix(rep(NA,K.X^2*Ini.Val$N.prop),nrow=K.X)
Est.Pat$Alpha.X.Tilde <- matrix(rep(NA,J.X*ncol(Ini.Val$Alpha.X)),nrow=J.X)
Est.Pat$Alpha.X.Tilde <- matrix(rep(NA,J.X*ncol(Ini.Val$Alpha.X)),nrow=J.X)
Est.Pat$Alpha.X[1,1] <- Est.Pat$Alpha.X[4,1] <- -2.4

####Here is one replication

ElapsedTime.Full <- system.time(Res.Full <- QuadInter.SPSEM.Ordinal(OBS.Y,OBS.X,Estimator,link=Link,est.pat=Est.Pat,ini.val=Ini.Val,control=Control))[3]

#Now do many replications
SampleSize <- dim(sallis)[1]
ElapsedTime <- c()
Result.list <- list()
Replications <- 1000
for(Rep in 1:Replications){
  
  set.seed( 1000001+Rep )
  
  Chooseind <- sample.int(SampleSize,SampleSize,replace=TRUE)
  
  OBS.X.Rep <- OBS.X[Chooseind,]
  OBS.Y.Rep <- OBS.Y[Chooseind,]
  
  
  
  
  ElapsedTime[Rep] <- system.time( Result.list[[Rep]] <- try(QuadInter.SPSEM.Ordinal(OBS.Y.Rep,OBS.X.Rep,Estimator,link=Link,est.pat=Est.Pat,ini.val=Ini.Val,control=Control),TRUE))[3]
  cat('Replication ', Rep, ' finished after ',ElapsedTime[Rep]/60,' min', '\n', sep='')
  
  
}


#Analyze the results
NReps <- length(Result.list)
NReps

r <- 1
Mu <- Res.Full$par.mat$Mu
Phi <- Res.Full$par.mat$Phi
Phi[2,1] <- Phi[1,2]
Phi[2,3] <- Phi[1,4]
Phi[2,5] <- Phi[1,6]
Prop <- Res.Full$par.mat$Prop.All
Ncomp <- dim(Mu)[2]
Tau <- Res.Full$par.mat$Tau
Gamma <- Res.Full$par.mat$Gamma


Globmean <- Globmean_full <- Prop[1]*Mu[,1] + Prop[2]*Mu[,2] + Prop[3]*Mu[,3]



xi_1_lim_original <- c(-2.5,2.5)# + Globmean[1]
xi_2_lim_original <- c(-6,6)# + Globmean[2]
dxi_1 <- 0.2
dxi_2 <- 0.1
xi_1_vec <- seq(xi_1_lim_original[1],xi_1_lim_original[2],by=dxi_1)
xi_2_vec <- seq(xi_2_lim_original[1],xi_2_lim_original[2],by=dxi_2)

nxi_1 <- length(xi_1_vec)
nxi_2 <- length(xi_2_vec)
Eetaxi <- c()

library(mvtnorm)

m <- 1
Eetaxi <- c()
for(i in 1:nxi_1){
  for(j in 1:nxi_2){
    piNorm <- c()
    for(k in 1:Ncomp){
      piNorm[k] <- Prop[k]*dmvnorm(c(xi_1_vec[i],xi_2_vec[j]),mean=Mu[,k],sigma=Phi[(1:2),((k-1)*2+1:2)])
    }
    Pmxi <- piNorm/sum(piNorm)
    
    Eetaxi[m] <- 0
    for(k in 1:Ncomp){
      Eetaxi[m] <- Eetaxi[m] + Pmxi[k]*(Tau[k] + Gamma[,((k-1)*2+1:2)]%*%c(xi_1_vec[i],xi_2_vec[j]))
    }
    m <- m + 1
  }
}

xi2xi1 <- expand.grid(xi_2_vec,xi_1_vec)

DF_SSEM <- data.frame(RT=xi2xi1[,2],RL=xi2xi1[,1],Eetaxi=Eetaxi)



x.lim <- c(-2,2)
y.lim <- c(-2.5,2.5)
library(ggplot2)
GGP_SSEM <- ggplot(DF_SSEM,aes(x=RL,y=Eetaxi,group=RT,color=RT)) + 
  geom_line() +
  theme_minimal() +
  xlab(expression(paste(eta[2],))) + ylab(expression(paste("E(",eta[1],"|",eta[2],")"))) +
  xlim(x.lim) + ylim(y.lim) +
  ggtitle("SSEM")

GGP_SSEM


#Now consider bottstrap samples
nxi12_all <- dim(xi2xi1)[1]  #Number of xi1 x2 permutations
xi_1_mat <- matrix(NA,nrow=nxi12_all,ncol=NReps)
xi_2_mat <- matrix(NA,nrow=nxi12_all,ncol=NReps)
Eetaxi_mat <- matrix(NA,nrow=nxi12_all,ncol=NReps)

#Converging samples
Result.list.conv <- list()
conv.ind <- NULL
for(k in 1:NReps){
  if(class(Result.list[[k]])!="try-error"){
    conv.ind <- c(conv.ind,k)
  }  
}

for(r in 1:length(conv.ind)){
  Result.list.conv[r] <- Result.list[conv.ind[r]]
}

Result.list <- Result.list.conv
NReps <- length(Result.list)
r <- 1
for(k in 1:NReps){
  if(class(Result.list[[r]])!="try-error"){
    xi_1_mat[,r] <- xi2xi1[,2] 
    xi_2_mat[,r] <- xi2xi1[,1]
    Mu <- Result.list[[r]]$par.mat$Mu
    Phi <- Result.list[[r]]$par.mat$Phi
    Phi[2,1] <- Phi[1,2]
    Phi[2,3] <- Phi[1,4]
    Phi[2,5] <- Phi[1,6]
    Prop <- Result.list[[r]]$par.mat$Prop.All
    Ncomp <- dim(Mu)[2]
    Tau <- Result.list[[r]]$par.mat$Tau
    Gamma <- Result.list[[r]]$par.mat$Gamma
  
    Globmean <- Prop[1]*Mu[,1] + Prop[2]*Mu[,2] + Prop[3]*Mu[,3]
    
    
    
    
    m <- 1
    Eetaxi <- c()
    for(i in 1:nxi_1){
      for(j in 1:nxi_2){
        piNorm <- c()
        for(k in 1:Ncomp){
          piNorm[k] <- Prop[k]*dmvnorm(c(xi_1_vec[i],xi_2_vec[j]),mean=Mu[,k],sigma=Phi[(1:2),((k-1)*2+1:2)])
        }
        Pmxi <- piNorm/sum(piNorm)
        
        Eetaxi[m] <- 0
        for(k in 1:Ncomp){
          Eetaxi[m] <- Eetaxi[m] + Pmxi[k]*(Tau[k] + Gamma[,((k-1)*2+1:2)]%*%c(xi_1_vec[i],xi_2_vec[j]))
        }
        m <- m + 1
      }
    }
    
    #Center
    xi_1_vec_mod <- xi_1_mat[,r] - Globmean[1]
    xi_2_vec_mod <- xi_2_mat[,r] - Globmean[2]
    
    xi_1_mat[,r] <- xi_1_vec_mod
    xi_2_mat[,r] <- xi_2_vec_mod
    Eetaxi_mat[,r] <- Eetaxi
    print(r) 
    
    r <- r + 1
  }
}

NDigits_1 <- log10(round(1/dxi_1))
NDigits_2 <- log10(round(1/dxi_2))
xi_1_mat <- round(xi_1_mat,digits=NDigits_1)
xi_2_mat <- round(xi_2_mat,digits=NDigits_2)

minxi_1_vec <- c()
maxxi_1_vec <- c()
minxi_2_vec <- c()
maxxi_2_vec <- c()
for(k in 1:NReps){
  minxi_1_vec[k] <- min(xi_1_mat[,k])  
  maxxi_1_vec[k] <- max(xi_1_mat[,k])
  minxi_2_vec[k] <- min(xi_2_mat[,k])
  maxxi_2_vec[k] <- max(xi_2_mat[,k])
}



xi_1_lim <- c(max(minxi_1_vec),min(maxxi_1_vec))
xi_2_lim <- c(max(minxi_2_vec),min(maxxi_2_vec))
xi_1_all_vec <- seq(xi_1_lim[1],xi_1_lim[2],by=dxi_1)
xi_2_all_vec <- seq(xi_2_lim[1],xi_2_lim[2],by=dxi_2)
nxi_1_all <- length(xi_1_all_vec)
nxi_2_all <- length(xi_2_all_vec)

cbind(xi2xi1,Eetaxi)


nxi12_all <- length(xi_1_all_vec)*length(xi_2_all_vec)
nxi_1 <- length(xi_1_all_vec)
nxi_2 <- length(xi_2_all_vec)
indmat <- matrix(NA,nrow=nxi12_all,ncol=NReps)


for(r in 1:NReps){
  m <- 1
  for(i in 1:nxi_1){
    for(j in 1:nxi_2){
      
      
      absdiff1_tmp <- abs(xi_1_all_vec[i]-xi_1_mat[,r])
      min1_tmp <- which(absdiff1_tmp==min(absdiff1_tmp))
      absdiff2_tmp <- abs(xi_2_all_vec[j]-xi_2_mat[,r])
      min2_tmp <- which(absdiff2_tmp==min(absdiff2_tmp))
      ind_tmp <- min(intersect(min1_tmp, min2_tmp))
    
      indmat[m,r] <- ind_tmp
      m <- m + 1
    }
  }
  print(r)
}

Eetaxi_mat_cut <- matrix(NA,nrow=nxi12_all,ncol=NReps)
for(r in 1:NReps){
  Eetaxi_mat_cut[,r] <- Eetaxi_mat[indmat[,r],r]  
}


xi2xi1_mod <- expand.grid(xi_2_all_vec,xi_1_all_vec)
xi2xi1_mod[,1] <- xi2xi1_mod[,1] + Globmean_full[2]
xi2xi1_mod[,2] <- xi2xi1_mod[,2] + Globmean_full[1]

DF_SSEM <- data.frame(RT=xi2xi1_mod[,2],RL=xi2xi1_mod[,1],etaxi=rowMeans(Eetaxi_mat_cut))


#Plots
x.lim <- c(-2,2) 
y.lim <- c(-1.5,1.5)
library(ggplot2)
GGP_SSEM <- ggplot(DF_SSEM,aes(x=RL,y=etaxi,group=RT,color=RT)) + 
  geom_line() +
  #geom_ribbon(aes(ymin=eta.lower,ymax=eta.upper),fill="blue",alpha=0.1) + 
  theme_minimal() +
  #theme(text=element_text(size=12,  family="serif")) +
  xlab("RL") + ylab("E(RP)") +
  xlim(x.lim) + ylim(y.lim) +
  ggtitle("SSEM")

GGP_SSEM
#GGP_QSEM

library(gridExtra)
grid.arrange(GGP_QSEM,GGP_SSEM,nrow=2)


########For table with parameters
r <- 1

Psi11_vec <- c()
Tau1_2 <- c()
Tau1_3 <- c()

Gamma11_1 <- c()
Gamma12_1 <- c()
Gamma11_2 <- c()
Gamma12_2 <- c()
Gamma11_3 <- c()
Gamma12_3 <- c()

Phi11_1 <- c()
Phi21_1 <- c()
Phi22_1 <- c()
Phi11_2 <- c()
Phi21_2 <- c()
Phi22_2 <- c()
Phi11_3 <- c()
Phi21_3 <- c()
Phi22_3 <- c()

Mu11_1 <- c()
Mu21_1 <- c()
Mu11_2 <- c()
Mu21_2 <- c()
Mu11_3 <- c()
Mu21_3 <- c()

Pi_2 <- c()
Pi_3 <- c()

for(k in 1:NReps){
  if(class(Result.list[[k]])!="try-error"){
    
    Psi11_vec[r] <- Result.list[[k]]$par.mat$Psi
    Tau1_2[r] <- Result.list[[k]]$par.mat$Tau[2]
    Tau1_3[r] <- Result.list[[k]]$par.mat$Tau[3]
    
    Gamma11_1[r] <- Result.list[[k]]$par.mat$Gamma[1]
    Gamma12_1[r] <- Result.list[[k]]$par.mat$Gamma[2]
    Gamma11_2[r] <- Result.list[[k]]$par.mat$Gamma[3]
    Gamma12_2[r] <- Result.list[[k]]$par.mat$Gamma[4]
    Gamma11_3[r] <- Result.list[[k]]$par.mat$Gamma[5]
    Gamma12_3[r] <- Result.list[[k]]$par.mat$Gamma[6]
    
    Phi11_1[r] <- Result.list[[k]]$par.mat$Phi[1,1]
    Phi21_1[r] <- Result.list[[k]]$par.mat$Phi[2,1]
    Phi22_1[r] <- Result.list[[k]]$par.mat$Phi[2,2]
    Phi11_2[r] <- Result.list[[k]]$par.mat$Phi[1,3]
    Phi21_2[r] <- Result.list[[k]]$par.mat$Phi[2,3]
    Phi22_2[r] <- Result.list[[k]]$par.mat$Phi[2,4]
    Phi11_3[r] <- Result.list[[k]]$par.mat$Phi[1,5]
    Phi21_3[r] <- Result.list[[k]]$par.mat$Phi[2,5]
    Phi22_3[r] <- Result.list[[k]]$par.mat$Phi[2,6]
    
    Mu11_1[r] <- Result.list[[k]]$par.mat$Mu[1,1]
    Mu21_1[r] <- Result.list[[k]]$par.mat$Mu[2,1]
    Mu11_2[r] <- Result.list[[k]]$par.mat$Mu[1,2]
    Mu21_2[r] <- Result.list[[k]]$par.mat$Mu[2,2]
    Mu11_3[r] <- Result.list[[k]]$par.mat$Mu[1,3]
    Mu21_3[r] <- Result.list[[k]]$par.mat$Mu[2,3]
    
    Pi_2[r] <- Result.list[[k]]$par.mat$Prop.All[2]
    Pi_3[r] <- Result.list[[k]]$par.mat$Prop.All[3]
    
    
    r <- r + 1
  }
  
}

#Mean estimate of all parameters in SSEM
Psi11_mean <- mean(Psi11_vec)

Tau1_2_mean <- mean(Tau1_2)
Tau1_3_mean <- mean(Tau1_3)

Gamma11_1_mean <- mean(Gamma11_1)
Gamma12_1_mean <- mean(Gamma12_1)
Gamma11_2_mean <- mean(Gamma11_2)
Gamma12_2_mean <- mean(Gamma12_2)
Gamma11_3_mean <- mean(Gamma11_3)
Gamma12_3_mean <- mean(Gamma12_3)

Phi11_1_mean <- mean(Phi11_1)
Phi21_1_mean <- mean(Phi21_1)
Phi22_1_mean <- mean(Phi22_1)
Phi11_2_mean <- mean(Phi11_2)
Phi21_2_mean <- mean(Phi21_2)
Phi22_2_mean <- mean(Phi22_2)
Phi11_3_mean <- mean(Phi11_3)
Phi21_3_mean <- mean(Phi21_3)
Phi22_3_mean <- mean(Phi22_3)

Mu11_1_mean <- mean(Mu11_1)
Mu21_1_mean <- mean(Mu21_1)
Mu11_2_mean <- mean(Mu11_2)
Mu21_2_mean <- mean(Mu21_2)
Mu11_3_mean <- mean(Mu11_3)
Mu21_3_mean <- mean(Mu21_3)

Pi_2_mean <- mean(Pi_2)
Pi_3_mean <- mean(Pi_3)

Estimate <- c(Psi11_mean,Tau1_2_mean,Tau1_3_mean,Gamma11_1_mean,Gamma12_1_mean,Gamma11_2_mean,Gamma12_2_mean,Gamma11_3_mean,Gamma12_3_mean)
Estimate <- c(Estimate,Phi11_1_mean,Phi21_1_mean,Phi22_1_mean,Phi11_2_mean,Phi21_2_mean,Phi22_2_mean,Phi11_3_mean,Phi21_3_mean,Phi22_3_mean)
Estimate <- c(Estimate,Mu11_1_mean,Mu21_1_mean,  Mu11_2_mean,Mu21_2_mean,  Mu11_3_mean,Mu21_3_mean)
Estimate <- c(Estimate,Pi_2_mean,Pi_3_mean)


#Bootstrap standard errors of estimates
Psi11_se <- sd(Psi11_vec)

Tau1_2_se <- mean(Tau1_2)
Tau1_3_se <- mean(Tau1_3)

Gamma11_1_se <- sd(Gamma11_1)
Gamma12_1_se <- sd(Gamma12_1)
Gamma11_2_se <- sd(Gamma11_2)
Gamma12_2_se <- sd(Gamma12_2)
Gamma11_3_se <- sd(Gamma11_3)
Gamma12_3_se <- sd(Gamma12_3)

Phi11_1_se <- sd(Phi11_1)
Phi21_1_se <- sd(Phi21_1)
Phi22_1_se <- sd(Phi22_1)
Phi11_2_se <- sd(Phi11_2)
Phi21_2_se <- sd(Phi21_2)
Phi22_2_se <- sd(Phi22_2)
Phi11_3_se <- sd(Phi11_3)
Phi21_3_se <- sd(Phi21_3)
Phi22_3_se <- sd(Phi22_3)

Mu11_1_se <- sd(Mu11_1)
Mu21_1_se <- sd(Mu21_1)
Mu11_2_se <- sd(Mu11_2)
Mu21_2_se <- sd(Mu21_2)
Mu11_3_se <- sd(Mu11_3)
Mu21_3_se <- sd(Mu21_3)

Pi_2_se <- sd(Pi_2)
Pi_3_se <- sd(Pi_3)

SE <- c(Psi11_se,Tau1_2_se,Tau1_3_se,Gamma11_1_se,Gamma12_1_se,Gamma11_2_se,Gamma12_2_se,Gamma11_3_se,Gamma12_3_se)
SE <- c(SE,Phi11_1_se,Phi21_1_se,Phi22_1_se,Phi11_2_se,Phi21_2_se,Phi22_2_se,Phi11_3_se,Phi21_3_se,Phi22_3_se)
SE <- c(SE,Mu11_1_se,Mu21_1_se,  Mu11_2_se,Mu21_2_se,  Mu11_3_se,Mu21_3_se)
SE <- c(SE,Pi_2_se,Pi_3_se)

xtable(cbind(Estimate,SE),digits=3)






