library(lavaan)
library(memisc)
library(Rcpp)
library(mvtnorm)
library(maxLik)
library(lavaan)
library(fastGHQuad)
library(Hmisc)
library(readxl)
library(Rcpp)
library(haven)

#Set path
#setwd("C:/Users/johve681/Dropbox/Statistik/Semiparametric_Fan_James_Simulations/Rcode_submit")

sourceCpp('QSEM.cpp', rebuild=TRUE )

#Load data
sallis <- read_excel("Stacked Imputed 2022.12.16.xlsx")

######################
#########Functions
######################

############################################################
########    Arguments
########       y and x:  data matrix.
########       estimator:  a list that supply the following components:
########          use.EM: whether EM algorithm should be used.
########          approx.meth: Choose between 'Laplace' and 'AGHQ'
########          approx.order: determine the order of Laplace approximation or the number quadrature points in AGHQ.
########       link: The link function. Only probit link is supported at the current version.
########       est.pat: a list that contains the positions of the free parameters. NA means unknown parameters and values means that parameters are fixed to the provided values.
########                It should contain the following components Beta.Y, Beta.X, Phi, Bmat, Gamma, Omega, Pi, Zeta, and Psi. All elements in Alpha.Y and Alpha.X will be estimated.
########       ini.val:  User-specified starting values. It contain the same list of components as est.pat.
########       control:  a list that supply the following components:
########          method: The only optimization method is BFGS.
########          crit:  The stopping rule. Choose among 'gradient', 'funcval', and 'par'. It means that the BFGS algorithm to estimate fixed parameters are stopped if the gradient/function value change/parameter value change is less than the tolerance level.
########          maxstep.latent: the maximum of iterations allowed when estimating latent variables.
########          tol.latent: tolerance level when estimating latent variables.
########          maxstep.bfgs: the maximum of iterations allowed when estimating fixed parameters.
########          tol.bfgs: tolerance level when estimating fixed parameters.
########          verbose:  TRUE or FALSE. Whether the details of the BFGS algorithm should be printed.
########          maxstep.em: maximum number of iterations in every M step, if EM algorithm is used.
########          maxupd: maximum step size allowed when estimating latent variables.
########          maxupd.bfgs: maximum step size allowed when estimating fixed parameters.
########          asy.cov: TRUE (asymptotic covariance matrix that is used to compute standard error will be returned.) or FALSE.
########       sandwich.se:  TRUE or FALSE. Whether the sandwich estimator of standard errors should be returned.
############################################################
QuadInter.SEM.Ordinal <- function( y, x, estimator, binary.response=FALSE, link, est.pat, ini.val, control, sandwich.se ){
  
  ####################################################################################################################
  ####  First, we need to gather some basic info, e.g., number of y, x, xi, and eta, etc.
  ####################################################################################################################
  n <- nrow(y)
  no.J.y <- nrow(ini.val$Beta.Y)
  no.K.y <- ncol(ini.val$Beta.Y)
  no.J.x <- nrow(ini.val$Beta.X)
  no.K.x <- ncol(ini.val$Beta.X)
  no.K.y.2 <- ncol(est.pat$Pi)
  no.K.y.1 <- no.K.y - no.K.y.2  ####  If no.K.y.1=1, then Behaviour has only one indicator. In this case, eta_1>0 means y=1.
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
  
  
  ####################################################################################################################
  ####  Thrid, we need to assign initial values and figure out the model type.
  ####    Essentially, Omega controls whether thrid and fourth order derivatives are zero or not.
  ####################################################################################################################
  if( missing(ini.val) ){
    
    ####  This part is not finished yet
    
  } else {
    
    ####  For a CFA model, we need alpha.x, beta.x, and phi.
    alpha.x.old <- ini.val$Alpha.X
    beta.x.old <- ini.val$Beta.X
    phi.old <- ini.val$Phi
    ####  For a linear SEM model, we also need alpha.y, beta.y, and theta.
    alpha.y.old <- ini.val$Alpha.Y
    beta.y.old <- ini.val$Beta.Y
    bmat.old <- ini.val$Bmat
    gamma.old <- ini.val$Gamma
    omega.old <- ini.val$Omega
    pimat.old <- ini.val$Pi
    zetamat.old <- ini.val$Zeta
    psi.old <- ini.val$Psi
    
  }
  
  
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
  }
  alpha.tmp <- matrix( 1:(nrow(ini.val$Alpha.X)*ncol(ini.val$Alpha.X)),nrow(ini.val$Alpha.X),ncol(ini.val$Alpha.X) )
  alpha.tmp[ which(is.na(alpha.x.pos)==FALSE) ] <- NA
  alpha.x.pos.vec <- c(t(alpha.tmp)) ####
  alpha.x.pos.vec <- alpha.x.pos.vec[ which(is.na(alpha.x.pos.vec)==FALSE) ]
  
  ####  The first column of est.pat$Beta.Y is the number of unknown parameters 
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
  ####  The first column of est.pat$Beta.Y is the number of unknown parameters 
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
  ####  Phi matrix
  vecgradphi <- my_vech(x=est.pat$Phi, diagonal = TRUE)
  index <- which(is.na(vecgradphi)==TRUE)
  phi.pos <- matrix(NA,length(index),2)
  count <- 1
  for( i in 1:no.K.x ){
    for(j in 1:no.K.x) {
      if( i<=j & is.na(est.pat$Phi[i,j])==TRUE ) {
        phi.pos[count,] <- c(i,j)
        count <- count + 1
      }
    }
  }
  ####  Bmat
  bmat.pos <- which(is.na(est.pat$Bmat)==TRUE, arr.ind=TRUE)
  ####  Gamma
  gamma.pos <- which(is.na(est.pat$Gamma)==TRUE, arr.ind=TRUE)
  ####  Omega matrix (The last column is used to indicate which eta.)
  for( i in 1:no.K.y ){
    if( i==1 ){
      if( sum(is.na(est.pat$Omega[1:no.K.x,,drop=FALSE]))>0 ){
        omega.pos <- cbind( which( is.na(est.pat$Omega[1:no.K.x,,drop=FALSE])==TRUE, arr.ind=TRUE ),i )
      } else {
        omega.pos <- matrix(NA,0,2)
      }
      
    } else {
      if( sum(is.na(est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),,drop=FALSE]))>0 ){
        omega.pos <- rbind( omega.pos,
                            cbind( which( is.na(est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),,drop=FALSE])==TRUE, arr.ind=TRUE ),i ) )
      } 
    }
  }
  if( sum(is.na(est.pat$Omega)==TRUE)==0 & all(ini.val$Omega==0) ){
    zero.omega <- 1
  } else {
    zero.omega <- 0
  }
  ####  Pi
  #pimat.pos <- which(is.na(est.pat$Pi)==TRUE, arr.ind=TRUE)
  for( i in 1:no.K.y.1 ){
    if( i==1 ){
      if( sum(is.na(est.pat$Pi[1:no.K.x,]))>0 ){
        pimat.pos <- cbind( which( is.na(est.pat$Pi[1:no.K.x,])==TRUE, arr.ind=TRUE ),i )
      } else {
        pimat.pos <- matrix(NA,0,2)
      }
      
    } else {
      if( sum(is.na(est.pat$Pi[((i-1)*no.K.x+1):(i*no.K.x),]))>0 ){
        pimat.pos <- rbind( pimat.pos,
                            cbind( which( is.na(est.pat$Pi[((i-1)*no.K.x+1):(i*no.K.x),])==TRUE, arr.ind=TRUE ),i ) )
      } 
    }
  }
  pimat.pos <- cbind( pimat.pos,ceiling(pimat.pos[,1]/no.K.x) )
  ####  Zeta
  #zetamat.pos <- which(is.na(est.pat$Zeta)==TRUE, arr.ind=TRUE)
  for( i in 1:no.K.y.1 ){
    if( i==1 ){
      if( sum(is.na(est.pat$Zeta[1:no.K.y.2,]))>0 ){
        zetamat.pos <- cbind( which( is.na(est.pat$Zeta[1:no.K.y.2,])==TRUE, arr.ind=TRUE ),i )
      } else {
        zetamat.pos <- matrix(NA,0,2)
      }
      
    } else {
      if( sum(is.na(est.pat$Zeta[((i-1)*no.K.x+1):(i*no.K.x),]))>0 ){
        zetamat.pos <- rbind( pimat.pos,
                              cbind( which( is.na(est.pat$Zeta[((i-1)*no.K.y.2+1):(i*no.K.y.2),])==TRUE, arr.ind=TRUE ),i ) )
      } 
    }
  }
  zetamat.pos <- cbind( zetamat.pos,ceiling(zetamat.pos[,1]/no.K.x) )
  if( sum(is.na(est.pat$Zeta)==TRUE)==0 & all(ini.val$Zeta==0) ){
    zero.zeta <- 1
  } else {
    zero.zeta <- 0
  }
  ####  Psi
  vecgradpsi <- my_vech(x=est.pat$Psi, diagonal = TRUE)
  index <- which(is.na(vecgradpsi)==TRUE)
  psi.pos <- matrix(NA,length(index),2)
  count <- 1
  for( i in 1:no.K.y ){
    for(j in 1:no.K.y) {
      if( i<=j & is.na(est.pat$Psi[i,j])==TRUE ) {
        psi.pos[count,] <- c(i,j)
        count <- count + 1
      }
    }
  }
  
  ####################################################################################################################
  ####  Fifth, we need to check which approximation method that we are using.
  ####################################################################################################################
  ########  If the order is larger than 1, we need to filter out nonzero higher-order derivatives to speed up the code.
  beta.yx <- rbind( cbind( est.pat$Beta.Y,matrix(0,no.J.y,no.K.x) ),
                    cbind( matrix(0,no.J.x,no.K.y),est.pat$Beta.X ) )
  beta.yx[ which(is.na(beta.yx)==FALSE) ] <- 0
  beta.yx[ which(is.na(beta.yx)==TRUE) ] <- 1
  ####    deri.4th$UniqComb: Columns 1 is the position of the 4th derivative.
  ####    deri.4th$UniqComb: Columns 2 is the position of (i1,i3).
  ####    deri.4th$UniqComb: Columns 1 is the position of (i2,i4).
  ####    deri.4th$UniqComb: Columns 1 is the frequency.
  ####    deri.4th$Uniq4: Columns 1-4 are (i1,i2,i3,i4).
  ####    deri.4th$Uniq4: Column 5 is the position used in deri.4th$UniqComb.
  deri.4th <- FindUniqComb_jlmr_QISEM( loadmat=beta.yx, noJ_y=no.J.y, noK_y=no.K.y, noK_y_1=no.K.y.1, zeroOmega=zero.omega, zeroZeta=zero.zeta )
  
  ####    deri.3rd$UniqComb_3rd_4: Columns 1-2 are the positions of two 3th derivatives. The first one is always <= second one.
  ####    deri.3rd$UniqComb_3rd_4: Columns 3-5 are the positions of second order derivatives with denominator 4.
  ####    deri.3rd$UniqComb_3rd_4: Columns 6 is the frequency.
  ####    deri.3rd$UniqComb_3rd_6: Columns 1-2 are the positions of two 3th derivatives.
  ####    deri.3rd$UniqComb_3rd_6: Columns 3-5 are the positions of second order derivatives with denominator 6.
  ####    deri.3rd$UniqComb_3rd_6: Columns 6 is the frequency.
  ####    deri.3rd$Uniq3: Columns 1-3 are (i1,i2,i3). Only potential nonzero combinations are left. Those that are definitely zero are excluded.
  ####    deri.3rd$Uniq3: Column 4 is the position used in deri.3rd$UniqComb_3rd_4 and deri.3rd$UniqComb_3rd_6.
  deri.3rd <- FindUniqComb_jlmrst_QISEM( loadmat=beta.yx, noJ_y=no.J.y, noK_y=no.K.y, noK_y_1=no.K.y.1, zeroOmega=zero.omega, zeroZeta=zero.zeta )
  
  if( estimator$approx.meth=='Laplace' ){
    
    if( estimator$use.EM==TRUE ){
      cat('Laplace approximation with EM is not yet supported. Switch to MML instead.','\n')
      estimator$use.EM <- FALSE
    }
    ####  The method is Laplace approximation
    lap.order <- estimator$approx.order
    
    if( lap.order >2 ){
      
      lap.order <- 2
      cat('Laplace approximation higher than 2nd order is not yet supported. Trying the 2nd order approximation instead.','\n')
      
    }
    aghq.type <- 1
    
  } else if( estimator$approx.meth=='AGHQ' | estimator$approx.meth=='GHQ'  ){
    
    if( estimator$approx.meth=='AGHQ' ){
      aghq.type <- 1
    }
    if( estimator$approx.meth=='GHQ'  ){
      aghq.type <- 0
    }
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
    
  } else {
    cat('Please choose from Laplace and AGHQ','\n' )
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
  ml.object <- function( par ){
    
    ####  Assign alpha.y values
    alpha.y <- matrix( 0,no.J.y,ncol(alpha.y.old) )
    alpha.y[alpha.y.pos.vec] <- par[c(1:length(alpha.y.pos.vec))]
    par <- par[-c(1:length(alpha.y.pos.vec))]
    ####  Assign beta.y values
    beta.y <- t(est.pat$Beta.Y)
    index <- which( is.na(beta.y)==TRUE )
    beta.y[index] <- par[1:length(index)]
    beta.y <- t(beta.y)
    par <- par[-c(1:length(index))]
    ####  Assign alpha.x values
    alpha.x <- matrix( -9999,no.J.x,ncol(alpha.x.old) )
    alpha.x[alpha.x.pos.vec] <- par[c(1:length(alpha.x.pos.vec))]
    par <- par[-c(1:length(alpha.x.pos.vec))]
    ####  Assign beta.x values
    beta.x <- t(est.pat$Beta.X)
    index <- which( is.na(beta.x)==TRUE )
    beta.x[index] <- par[1:length(index)]
    beta.x <- t(beta.x)
    par <- par[-c(1:length(index))]
    ####  Assign phi values
    phivec <- my_vech( x=est.pat$Phi,diagonal=TRUE )
    index <- which( is.na(phivec)==TRUE )
    phivec[index] <- par[1:length(index)]
    phi <- lower.to.full.withdiag (x=phivec,d=no.K.x,symmetric=TRUE)
    par <- par[-c(1:length(index))]
    ####  Assign B values
    b.mat <- est.pat$Bmat
    index <- which( is.na(est.pat$Bmat)==TRUE )
    if( length(index)>0 ){
      b.mat[index] <-  par[1:length(index)]
      par <- par[-c(1:length(index))]
    }
    ####  Assign gamma values
    gamma.mat <- est.pat$Gamma
    index <- which( is.na(est.pat$Gamma)==TRUE )
    if( length(index)>0 ){
      gamma.mat[index] <-  par[1:length(index)]
      par <- par[-c(1:length(index))]
    }
    ####  Assign omega values
    omega.mat <- est.pat$Omega
    for( i in 1:no.K.y ){
      omega.tmp <- est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),]
      index <- which( is.na(omega.tmp)==TRUE )
      if( length(index)>0 ){
        omega.tmp[index] <- par[c(1:length(index))]
        omega.mat[((i-1)*no.K.x+1):(i*no.K.x),] <- omega.tmp
        par <- par[-c(1:length(index))]
      }
    }
    ####  Assign pimat values
    pimat <- est.pat$Pi
    index <- which( is.na(est.pat$Pi)==TRUE )
    if( length(index)>0 ){
      pimat[index] <-  par[1:length(index)]
      par <- par[-c(1:length(index))]
    }
    ####  Assign zetamat values
    zetamat <- est.pat$Zeta
    index <- which( is.na(est.pat$Zeta)==TRUE )
    if( length(index)>0 ){
      zetamat[index] <-  par[1:length(index)]
      par <- par[-c(1:length(index))]
    }
    ####  Assign psi values
    psivec <- my_vech( x=est.pat$Psi,diagonal=TRUE )
    index <- which( is.na(psivec)==TRUE )
    psivec[index] <- par[1:length(index)]
    psi <- lower.to.full.withdiag (x=psivec,d=no.K.y,symmetric=TRUE)
    
    
    eta.xi.est.list <- UpdateEtaXiProbit_QISEM(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                               alpha_x_in=alpha.x, beta_x_in=beta.x, phi_in=phi, alpha_y_in=alpha.y, 
                                               beta_y_in=beta.y, bmat_in=b.mat, gamma_in=gamma.mat, omega_in=omega.mat, pimat_in=pimat, zetamat_in=zetamat, psi_in=psi,
                                               noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ) 
    
    eta.xi.est.ml <- eta.xi.est.list$est.mode[,1:(no.K.y+no.K.x),drop=FALSE]
    
    if( estimator$approx.meth=='Laplace' ){
      
      -1.0*QISEM_Probit_ML_Object_Laplace(y_in=y, x_in=x, laporder=lap.order, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est.ml[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est.ml[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                          alpha_x_in=alpha.x, beta_x_in=beta.x, phi_in=phi, alpha_y_in=alpha.y, beta_y_in=beta.y, 
                                          bmat_in=b.mat, gamma_in=gamma.mat, omega_in=omega.mat, pimat_in=pimat, zetamat_in=zetamat, psi_in=psi, noK_y_1=1,
                                          uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                          uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3)
      
    } else {
      
      -1.0*QISEM_Probit_ML_Object_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est.ml[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est.ml[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                       alpha_x_in=alpha.x, beta_x_in=beta.x, phi_in=phi, alpha_y_in=alpha.y, beta_y_in=beta.y, 
                                       bmat_in=b.mat, gamma_in=gamma.mat, omega_in=omega.mat, pimat_in=pimat, zetamat_in=zetamat, psi_in=psi,
                                       noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghq_type=aghq.type )
      
    }
    
    
  }
  
  ml.grad <- function( par ){
    
    ####  Assign alpha.y values
    alpha.y <- matrix( 0,no.J.y,ncol(alpha.y.old) )
    alpha.y[alpha.y.pos.vec] <- par[c(1:length(alpha.y.pos.vec))]
    par <- par[-c(1:length(alpha.y.pos.vec))]
    ####  Assign beta.y values
    beta.y <- t(est.pat$Beta.Y)
    index <- which( is.na(beta.y)==TRUE )
    beta.y[index] <- par[1:length(index)]
    beta.y <- t(beta.y)
    par <- par[-c(1:length(index))]
    ####  Assign alpha.x values
    alpha.x <- matrix( -9999,no.J.x,ncol(alpha.x.old) )
    alpha.x[alpha.x.pos.vec] <- par[c(1:length(alpha.x.pos.vec))]
    par <- par[-c(1:length(alpha.x.pos.vec))]
    ####  Assign beta.x values
    beta.x <- t(est.pat$Beta.X)
    index <- which( is.na(beta.x)==TRUE )
    beta.x[index] <- par[1:length(index)]
    beta.x <- t(beta.x)
    par <- par[-c(1:length(index))]
    ####  Assign phi values
    phivec <- my_vech( x=est.pat$Phi,diagonal=TRUE )
    index <- which( is.na(phivec)==TRUE )
    phivec[index] <- par[1:length(index)]
    phi <- lower.to.full.withdiag (x=phivec,d=no.K.x,symmetric=TRUE)
    par <- par[-c(1:length(index))]
    ####  Assign B values
    b.mat <- est.pat$Bmat
    index <- which( is.na(est.pat$Bmat)==TRUE )
    if( length(index)>0 ){
      b.mat[index] <-  par[1:length(index)]
      par <- par[-c(1:length(index))]
    }
    ####  Assign gamma values
    gamma.mat <- est.pat$Gamma
    index <- which( is.na(est.pat$Gamma)==TRUE )
    if( length(index)>0 ){
      gamma.mat[index] <-  par[1:length(index)]
      par <- par[-c(1:length(index))]
    }
    ####  Assign omega values
    omega.mat <- est.pat$Omega
    for( i in 1:no.K.y ){
      omega.tmp <- est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),]
      index <- which( is.na(omega.tmp)==TRUE )
      if( length(index)>0 ){
        omega.tmp[index] <- par[c(1:length(index))]
        omega.mat[((i-1)*no.K.x+1):(i*no.K.x),] <- omega.tmp
        par <- par[-c(1:length(index))]
      }
    }
    ####  Assign pimat values
    pimat <- est.pat$Pi
    index <- which( is.na(est.pat$Pi)==TRUE )
    if( length(index)>0 ){
      pimat[index] <-  par[1:length(index)]
      par <- par[-c(1:length(index))]
    }
    ####  Assign zetamat values
    zetamat <- est.pat$Zeta
    index <- which( is.na(est.pat$Zeta)==TRUE )
    if( length(index)>0 ){
      zetamat[index] <-  par[1:length(index)]
      par <- par[-c(1:length(index))]
    }
    ####  Assign psi values
    psivec <- my_vech( x=est.pat$Psi,diagonal=TRUE )
    index <- which( is.na(psivec)==TRUE )
    psivec[index] <- par[1:length(index)]
    psi <- lower.to.full.withdiag (x=psivec,d=no.K.y,symmetric=TRUE)
    
    eta.xi.est.list <- UpdateEtaXiProbit_QISEM(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                               alpha_x_in=alpha.x, beta_x_in=beta.x, phi_in=phi, alpha_y_in=alpha.y, 
                                               beta_y_in=beta.y, bmat_in=b.mat, gamma_in=gamma.mat, omega_in=omega.mat, pimat_in=pimat, zetamat_in=zetamat, psi_in=psi,
                                               noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ) 
    
    eta.xi.est.ml <- eta.xi.est.list$est.mode[,1:(no.K.y+no.K.x),drop=FALSE]
    
    if( estimator$approx.meth=='Laplace' ){
      
      -1.0*QISEM_Probit_ML_Grad_Laplace(y_in=y, x_in=x, laporder=lap.order, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est.ml[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est.ml[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                        alpha_x_in=alpha.x, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x, phi_in=phi, phi_pos=phi.pos,
                                        alpha_y_in=alpha.y, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y,
                                        bmat_in=b.mat, bmat_pos=bmat.pos, gamma_in=gamma.mat, gamma_pos=gamma.pos, omega_in=omega.mat, omega_pos=omega.pos, 
                                        pimat_in=pimat, pimat_pos=pimat.pos, zetamat_in=zetamat, zetamat_pos=zetamat.pos, psi_in=psi, psi_pos=psi.pos,
                                        noK_y_1=no.K.y.1, account=1, uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                        uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat )
      
    } else {
      
      -1.0*QISEM_Probit_ML_Grad_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est.ml[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est.ml[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                     alpha_x_in=alpha.x, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x, phi_in=phi, phi_pos=phi.pos,
                                     alpha_y_in=alpha.y, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y,
                                     bmat_in=b.mat, bmat_pos=bmat.pos, gamma_in=gamma.mat, gamma_pos=gamma.pos, omega_in=omega.mat, omega_pos=omega.pos, 
                                     pimat_in=pimat, pimat_pos=pimat.pos, zetamat_in=zetamat, zetamat_pos=zetamat.pos, psi_in=psi, psi_pos=psi.pos,
                                     noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghp_eta=gh.point.y, ghp_eta_pos=gh.uniqpos.eta, 
                                     ghq_type=aghq.type, account=1, uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat)
      
    }
    
    
    
  }
  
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
  for( i in 1:no.J.x ){
    curr.par <- c( curr.par,alpha.x.old[i,1:(no.cat.x[i]-1)] )
  }
  est.index <- which( is.na( t(est.pat$Beta.X) )==TRUE )
  curr.par <- c(curr.par,t(beta.x.old)[est.index])
  ####  phi
  est.index <- which( is.na(my_vech( x=est.pat$Phi,diagonal=TRUE ))==TRUE )
  curr.par <- c( curr.par,my_vech( x=phi.old,diagonal=TRUE )[est.index] )
  ####  B
  est.index <- which( is.na(est.pat$Bmat)==TRUE )
  curr.par <- c(curr.par,bmat.old[est.index])
  ####  gamma
  est.index <- which( is.na(est.pat$Gamma)==TRUE )
  curr.par <- c(curr.par,gamma.old[est.index])
  ####  omega
  for( i in 1:no.K.y ){
    omega.tmp <- est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),]
    est.index <- which( is.na(omega.tmp)==TRUE )
    omega.tmp <- omega.old[((i-1)*no.K.x+1):(i*no.K.x),]
    curr.par <- c(curr.par,omega.tmp[est.index])
  }
  ####  Pimat
  est.index <- which(is.na(est.pat$Pi)==TRUE)
  curr.par <- c(curr.par,pimat.old[est.index])
  ####  Zeta matrix
  est.index <- which(is.na(est.pat$Zeta)==TRUE)
  curr.par <- c(curr.par,zetamat.old[est.index])
  ####  Psi matrix
  est.index <- which( is.na(my_vech( x=est.pat$Psi,diagonal=TRUE ))==TRUE )
  curr.par <- c(curr.par,my_vech( x=psi.old,diagonal=TRUE )[est.index])
  
  #  noise <- curr.par + runif(length(curr.par),-0.1,0.1)
  #  system.time( num <- maxLik::numericGradient( f=ml.object, t0=noise, eps=1e-06 ) )
  #  system.time( ana <- rowSums( ml.grad( par=noise ) ) )
  #  rbind( num,ana )
  #  range( num-ana )
  #  range( 100*(num-ana)/num )
  
  #########  Part III. Gather some info for the BFGS algorithm and assign the initial hessian matrix
  if( is.null( control$maxupd.bfgs )==TRUE ){
    control$maxupd.bfgs <- Inf
  }
  npar <- length(curr.par)
  eta.xi.est <- eta.xi.zero <- matrix( 0,n,no.K.y+no.K.x )
  
  if( link=='logit' ){
    ####  Not finished yet.
  } else {
    
    eta.xi.est.EM <- UpdateEtaXiProbit_QISEM(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                             alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                             beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                             noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ) 
    
    ####  To avoid the code converges to a stationary point, we will check the Hessian matrix before proceed.
    non.converge <- which( eta.xi.est.EM$ConvergeCheck[,3]==0 )
    if( length(non.converge)>0 ){
      
      ########  If we have nonconverged subjects, we randomly generate control$random.latent starting values and use the one with the highest likelihood value as the starting value.
      for( i in 1:length(non.converge) ){
        
        random.xi.ini <- matrix( rnorm(control$random.latent*no.K.x), nrow=control$random.latent, ncol=no.K.x )
        random.eta.ini <- matrix( rnorm(control$random.latent*no.K.y), nrow=control$random.latent, ncol=no.K.y )
        
        ####  Find the best starting value
        htilde.temp <- rep(NA,control$random.latent)
        for( j in 1:control$random.latent ){
          htilde.temp[j] <- HObjectProbit_QISEM(y_in=y[non.converge[i],,drop=FALSE], x_in=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, eta_in=random.eta.ini[j,,drop=FALSE], xi_in=random.xi.ini[j,,drop=FALSE], 
                                                alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old, noK_y_1=no.K.y.1 ) 
        }
        opt.index <- which.max( htilde.temp )
        current.update <- UpdateEtaXiProbit_QISEM(y_in=y[non.converge[i],,drop=FALSE], x_in=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, eta_in=random.eta.ini[opt.index,,drop=FALSE], xi_in=random.xi.ini[opt.index,,drop=FALSE], 
                                                  alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                  beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                  noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ) 
        
        
        ####
        if( current.update$ConvergeCheck[i,3]==1 ){
          
          ########  Then the new starting value is converged.
          eta.xi.est.EM$est.mode[ non.converge[i], ] <- current.update$est.mode[i,,drop=FALSE]
          eta.xi.est.EM$ConvergeCheck[ non.converge[i], ] <- current.update$ConvergeCheck[i,,drop=FALSE]
          #est.xi.eta.EM$est.hess[ , c( (3*(non.converge[i]-1)+1):(3*non.converge[i]) ) ] <- est.xi.eta.EM.ZeroStart$est.hess
          
        }
        
      }
      
      non.converge <- which( eta.xi.est.EM$ConvergeCheck[,3]==0 )
      if( length(non.converge)>0 ){
        
        ####  Then I gave up.... Further, if AGHQ is used, I will swith it to ordinary Gauss-Hermite quadrature. 
        ####  But we have the possibility to specify as an input that we want to increase the number of quadrature points.
        if( estimator$approx.meth=='AGHQ' ){
          aghq.type <- 2
        }
        
      }
    }
    
    eta.xi.est <- eta.xi.est.EM$est.mode[,1:(no.K.y+no.K.x),drop=FALSE]
    
  }
  ########  The current gradient and function value
  if( estimator$approx.meth=='Laplace' ) {
    
    g1.mat <- -1.0*QISEM_Probit_ML_Grad_Laplace(y_in=y, x_in=x, laporder=lap.order, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                alpha_x_in=alpha.x.old, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x.old, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x,
                                                phi_in=phi.old, phi_pos=phi.pos,
                                                alpha_y_in=alpha.y.old, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y.old, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y, 
                                                bmat_in=bmat.old, bmat_pos=bmat.pos,
                                                gamma_in=gamma.old, gamma_pos=gamma.pos, 
                                                omega_in=omega.old, omega_pos=omega.pos, 
                                                pimat_in=pimat.old, pimat_pos=pimat.pos, zetamat_in=zetamat.old, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos,
                                                noK_y_1=no.K.y.1, account=ifelse( (estimator$use.EM==FALSE), 1, 0), uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat )
    
    func.val <- -1.0*QISEM_Probit_ML_Object_Laplace(y_in=y, x_in=x, laporder=lap.order, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                    alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                    alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                    bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                    noK_y_1=no.K.y.1, uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                    uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3)
    
    
  } else {
    
    g1.mat <- -1.0*QISEM_Probit_ML_Grad_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                             alpha_x_in=alpha.x.old, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x.old, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x,
                                             phi_in=phi.old, phi_pos=phi.pos,
                                             alpha_y_in=alpha.y.old, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y.old, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y, 
                                             bmat_in=bmat.old, bmat_pos=bmat.pos,
                                             gamma_in=gamma.old, gamma_pos=gamma.pos, 
                                             omega_in=omega.old, omega_pos=omega.pos, 
                                             pimat_in=pimat.old, pimat_pos=pimat.pos, zetamat_in=zetamat.old, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos,
                                             noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghp_eta=gh.point.y, ghp_eta_pos=gh.uniqpos.eta, 
                                             ghq_type=aghq.type, account=ifelse( (estimator$use.EM==FALSE), 1, 0), uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat)
    
    func.val <- -1.0*QISEM_Probit_ML_Object_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                 alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                 alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                 bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                 noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghq_type=aghq.type )
    
  }
  
  
  if( control$method=='BFGS' | control$method=='bfgs' ){
    
    bfgs.k <- 1
    curr.diff <- 1
    ########  The current gradient value
    dmat0 <- solve(g1.mat%*%t(g1.mat))
    g1 <- matrix( rowSums( g1.mat ),ncol=1 )
    
    ########  BFGS iteration starts here.
    proceed <- TRUE
    while( proceed==TRUE ){
      
      ########  Obtain a new direction and update the parameters with the step length 1.
      ########    But we will not allow the parameters to be freely updated, in the sense that the maximum step is bounded by a user-specified value control$maxupd.bfgs.
      ########    The cost is the speed but hopefully we gain some stability.
      g0 <- g1
      s0 <- -dmat0%*%g0  
      if( max(abs(s0)) > control$maxupd.bfgs ){
        s0 <- control$maxupd.bfgs*s0/max(abs(s0))
      }
      upd.par.keep <- upd.par <- curr.par + s0
      
      ####  Assign alpha.y values
      alpha.y.old <- matrix( 0,no.J.y,ncol(alpha.y.old) )
      alpha.y.old[alpha.y.pos.vec] <- upd.par[c(1:length(alpha.y.pos.vec))]
      upd.par <- upd.par[-c(1:length(alpha.y.pos.vec))]
      ####  Assign beta.y values
      beta.y.old <- t(est.pat$Beta.Y)
      index <- which( is.na(beta.y.old)==TRUE )
      beta.y.old[index] <- upd.par[1:length(index)]
      beta.y.old <- t(beta.y.old)
      upd.par <- upd.par[-c(1:length(index))]
      ####  Assign alpha.x values
      alpha.x.old <- matrix( -9999,no.J.x,ncol(alpha.x.old) )
      alpha.x.old[alpha.x.pos.vec] <- upd.par[c(1:length(alpha.x.pos.vec))]
      upd.par <- upd.par[-c(1:length(alpha.x.pos.vec))]
      ####  Assign beta.x values
      beta.x.old <- t(est.pat$Beta.X)
      index <- which( is.na(beta.x.old)==TRUE )
      beta.x.old[index] <- upd.par[1:length(index)]
      beta.x.old <- t(beta.x.old)
      upd.par <- upd.par[-c(1:length(index))]
      ####  Assign phi values
      phivec.old <- my_vech( x=est.pat$Phi,diagonal=TRUE )
      index <- which( is.na(phivec.old)==TRUE )
      phivec.old[index] <- upd.par[1:length(index)]
      phi.old <- lower.to.full.withdiag (x=phivec.old,d=no.K.x,symmetric=TRUE)
      if( length(index)>0 ) upd.par <- upd.par[-c(1:length(index))]
      ####  Assign B values
      bmat.old <- est.pat$Bmat
      index <- which( is.na(est.pat$Bmat)==TRUE )
      if( length(index)>0 ){
        bmat.old[index] <-  upd.par[1:length(index)]
        upd.par <- upd.par[-c(1:length(index))]
      }
      ####  Assign gamma values
      gamma.old <- est.pat$Gamma
      index <- which( is.na(est.pat$Gamma)==TRUE )
      if( length(index)>0 ){
        gamma.old[index] <-  upd.par[1:length(index)]
        upd.par <- upd.par[-c(1:length(index))]
      }
      ####  Assign omega values
      omega.old <- est.pat$Omega
      for( i in 1:no.K.y ){
        omega.tmp <- est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),]
        index <- which( is.na(omega.tmp)==TRUE )
        if( length(index)>0 ){
          omega.tmp[index] <- upd.par[c(1:length(index))]
          omega.old[((i-1)*no.K.x+1):(i*no.K.x),] <- omega.tmp
          upd.par <- upd.par[-c(1:length(index))]
        }
      }
      ####  Assign pimat values
      pimat.old <- est.pat$Pi
      index <- which( is.na(est.pat$Pi)==TRUE )
      if( length(index)>0 ){
        pimat.old[index] <-  upd.par[1:length(index)]
        upd.par <- upd.par[-c(1:length(index))]
      }
      ####  Assign zetamat values
      zetamat.old <- est.pat$Zeta
      index <- which( is.na(est.pat$Zeta)==TRUE )
      if( length(index)>0 ){
        zetamat.old[index] <-  upd.par[1:length(index)]
        upd.par <- upd.par[-c(1:length(index))]
      }
      ####  Assign psi values
      psivec.old <- my_vech( x=est.pat$Psi,diagonal=TRUE )
      index <- which( is.na(psivec.old)==TRUE )
      psivec.old[index] <- upd.par[1:length(index)]
      psi.old <- lower.to.full.withdiag (x=psivec.old,d=no.K.y,symmetric=TRUE)
      
      ########  Update the latent variable values (This part needs to be improved)
      if( aghq.type==1 ){
        
        eta.xi.est.EM <- try( UpdateEtaXiProbit_QISEM(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                      alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                      beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                      noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ), TRUE )
        
        if( inherits(eta.xi.est.EM,'try-error')==TRUE ){
          
          eta.xi.est.EM <- list( est.mode=matrix(NA,n,no.K.y+no.K.x), ConvergeCheck=matrix(0,n,3) )
          for( i in 1:n ){
            
            eta.xi.est.individual <- try( UpdateEtaXiProbit_QISEM(y_in=y[i,,drop=FALSE], x_in=x[i,,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[i,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[i,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                                  alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                                  beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                                  noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ), TRUE )
            
            if( inherits(eta.xi.est.individual,'try-error')==FALSE ){
              
              if( eta.xi.est.individual$ConvergeCheck[1,3]==1 ){
                
                eta.xi.est.EM$est.mode[i,] <- eta.xi.est.individual$est.mode 
                eta.xi.est.EM$ConvergeCheck[i,] <- eta.xi.est.individual$ConvergeCheck 
                
              }
              
            }
            
            rm(eta.xi.est.individual)
            
          }
          
          
        }
        
        ####  To avoid the code converges to a stationary point, we will check the Hessian matrix before proceed.
        non.converge <- which( eta.xi.est.EM$ConvergeCheck[,3]==0 )
        if( length(non.converge)>0 ){
          
          for( i in 1:length(non.converge) ){
            
            eta.xi.est.individual <- try( UpdateEtaXiProbit_QISEM(y_in=y[non.converge[i],,drop=FALSE], x_in=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, eta_in=matrix(0,1,no.K.y), xi_in=matrix(0,1,no.K.x), 
                                                                  alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                                  beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                                  noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ), TRUE )
            
            if( inherits(eta.xi.est.individual,'try-error')==FALSE ){
              
              if( eta.xi.est.individual$ConvergeCheck[1,3]==1 ){
                
                eta.xi.est.EM$est.mode[non.converge[i],] <- eta.xi.est.individual$est.mode 
                eta.xi.est.EM$ConvergeCheck[non.converge[i],] <- eta.xi.est.individual$ConvergeCheck 
                
              }
              
            }
            
            rm(eta.xi.est.individual)
            
          }
          
          non.converge <- which( eta.xi.est.EM$ConvergeCheck[,3]==0 )
          if( length(non.converge)>0 ){
            
            ########  If we have nonconverged subjects, we randomly generate control$random.latent starting values and use the one with the highest likelihood value as the starting value.
            for( i in 1:length(non.converge) ){
              
              random.xi.ini <- matrix( rnorm(control$random.latent*no.K.x), nrow=control$random.latent, ncol=no.K.x )
              random.eta.ini <- matrix( rnorm(control$random.latent*no.K.y), nrow=control$random.latent, ncol=no.K.y )
              
              ####  Find the best starting value
              htilde.temp <- rep(NA,control$random.latent)
              for( j in 1:control$random.latent ){
                htilde.temp[j] <- HObjectProbit_QISEM(y_in=y[non.converge[i],,drop=FALSE], x_in=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, eta_in=random.eta.ini[j,,drop=FALSE], xi_in=random.xi.ini[j,,drop=FALSE], 
                                                      alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                      beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old, noK_y_1=no.K.y.1 ) 
              }
              opt.index <- which.max( htilde.temp )
              current.update <- UpdateEtaXiProbit_QISEM(y_in=y[non.converge[i],,drop=FALSE], x_in=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, eta_in=random.eta.ini[opt.index,,drop=FALSE], xi_in=random.xi.ini[opt.index,,drop=FALSE], 
                                                        alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                        beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                        noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ) 
              
              
              ####
              if( current.update$ConvergeCheck[1,3]==1 ){
                
                ########  Then the new starting value is converged.
                eta.xi.est.EM$est.mode[ non.converge[i], ] <- current.update$est.mode 
                eta.xi.est.EM$ConvergeCheck[ non.converge[i], ] <- current.update$ConvergeCheck 
                #est.xi.eta.EM$est.hess[ , c( (3*(non.converge[i]-1)+1):(3*non.converge[i]) ) ] <- est.xi.eta.EM.ZeroStart$est.hess
                
              }
              rm(current.update)
              
            }
            
            non.converge <- which( eta.xi.est.EM$ConvergeCheck[,3]==0 )
            if( length(non.converge)>0 ){
              
              ####  Then I gave up.... Further, if AGHQ is used, I will swith it to ordinary Gauss-Hermite quadrature. 
              ####  But we have the possibility to specify as an input that we want to increase the number of quadrature points.
              if( estimator$approx.meth=='AGHQ' ){
                aghq.type <- 2
              }
              
            }
          }
          
        }
        
        
        eta.xi.est <- eta.xi.est.EM$est.mode[,1:(no.K.y+no.K.x),drop=FALSE]
        
      }
      
      
      ########  Updated function values
      if( estimator$approx.meth=='Laplace' ){
        
        g1.mat <- -1.0*QISEM_Probit_ML_Grad_Laplace(y_in=y, x_in=x, laporder=lap.order, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                    alpha_x_in=alpha.x.old, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x.old, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x,
                                                    phi_in=phi.old, phi_pos=phi.pos,
                                                    alpha_y_in=alpha.y.old, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y.old, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y, 
                                                    bmat_in=bmat.old, bmat_pos=bmat.pos,
                                                    gamma_in=gamma.old, gamma_pos=gamma.pos, 
                                                    omega_in=omega.old, omega_pos=omega.pos, 
                                                    pimat_in=pimat.old, pimat_pos=pimat.pos, zetamat_in=zetamat.old, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos,
                                                    noK_y_1=no.K.y.1, account=ifelse( (estimator$use.EM==FALSE), 1, 0), uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                    uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat )
        
        func.val.upd <- -1.0*QISEM_Probit_ML_Object_Laplace(y_in=y, x_in=x, laporder=lap.order, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                            alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                            alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                            bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                            noK_y_1=no.K.y.1, uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                            uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3)
        
      } else {
        
        g1.mat <- -1.0*QISEM_Probit_ML_Grad_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                 alpha_x_in=alpha.x.old, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x.old, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x,
                                                 phi_in=phi.old, phi_pos=phi.pos,
                                                 alpha_y_in=alpha.y.old, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y.old, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y, 
                                                 bmat_in=bmat.old, bmat_pos=bmat.pos,
                                                 gamma_in=gamma.old, gamma_pos=gamma.pos, 
                                                 omega_in=omega.old, omega_pos=omega.pos, 
                                                 pimat_in=pimat.old, pimat_pos=pimat.pos, zetamat_in=zetamat.old, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos,
                                                 noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghp_eta=gh.point.y, ghp_eta_pos=gh.uniqpos.eta, 
                                                 ghq_type=aghq.type, account=ifelse( (estimator$use.EM==FALSE), 1, 0), uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat)
        
        func.val.upd <- -1.0*QISEM_Probit_ML_Object_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                         alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                         alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                         bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                         noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghq_type=aghq.type )
        
      } 
      
      ########  Check whether the function value is decreasing or function value is NaN. (Line search part is not used in the simulation.)
      reset <- FALSE
      line.search <- FALSE
      if( control$line.search==TRUE ){
        
        y0 <- rowSums(g1.mat) - g0
        curv.cond <- c( t(y0)%*%s0 )
        if( curv.cond < 0 ){
          ####  If the curvature condition is not satisfied, then do a line search
          line.search <- TRUE
        }
        if( is.nan(func.val.upd)==FALSE ){
          ####  The update may be valid. But we need to check whether the function value is actually decreasing.
          if( func.val.upd>func.val ){
            ####  If function value increases, then this update should be reconsidered.
            line.search <- TRUE
          }
        } else {
          line.search <- TRUE
        }
      }
      
      ########  If we need to do a line search, then we will have a new step length.
      if( line.search==TRUE ){
        
        ########  Get the new step size
        f_line <- function(lam){
          ml.object( par=c(curr.par+lam*s0) )
        }
        linek <- try( optimize(f=f_line, interval=c(0.1,5),maximum = FALSE,tol=.Machine$double.eps^0.25),TRUE) 
        if( inherits(linek,'try-error')==TRUE ){
          linek <- 0.1; reset <- TRUE
        } else if( is.nan(linek$objective)==TRUE ){
          linek <- 0.1; reset <- TRUE
        }
        if( reset==FALSE ){
          linek <- linek$minimum
        }
        s0 <- linek*s0
        upd.par.keep <- upd.par <- curr.par + s0
        
        ####  Assign alpha.y values
        alpha.y.old <- matrix( -9999,no.J.y,ncol(alpha.y.old) )
        alpha.y.old[alpha.y.pos.vec] <- upd.par[c(1:length(alpha.y.pos.vec))]
        upd.par <- upd.par[-c(1:length(alpha.y.pos.vec))]
        ####  Assign beta.y values
        beta.y.old <- t(est.pat$Beta.Y)
        index <- which( is.na(beta.y.old)==TRUE )
        beta.y.old[index] <- upd.par[1:length(index)]
        beta.y.old <- t(beta.y.old)
        upd.par <- upd.par[-c(1:length(index))]
        ####  Assign alpha.x values
        alpha.x.old <- matrix( -9999,no.J.x,ncol(alpha.x.old) )
        alpha.x.old[alpha.x.pos.vec] <- upd.par[c(1:length(alpha.x.pos.vec))]
        upd.par <- upd.par[-c(1:length(alpha.x.pos.vec))]
        ####  Assign beta.x values
        beta.x.old <- t(est.pat$Beta.X)
        index <- which( is.na(beta.x.old)==TRUE )
        beta.x.old[index] <- upd.par[1:length(index)]
        beta.x.old <- t(beta.x.old)
        upd.par <- upd.par[-c(1:length(index))]
        ####  Assign phi values
        phivec.old <- my_vech( x=est.pat$Phi,diagonal=TRUE )
        index <- which( is.na(phivec.old)==TRUE )
        phivec.old[index] <- upd.par[1:length(index)]
        phi.old <- lower.to.full.withdiag (x=phivec.old,d=no.K.x,symmetric=TRUE)
        upd.par <- upd.par[-c(1:length(index))]
        ####  Assign B values
        bmat.old <- est.pat$Bmat
        index <- which( is.na(est.pat$Bmat)==TRUE )
        if( length(index)>0 ){
          bmat.old[index] <-  upd.par[1:length(index)]
          upd.par <- upd.par[-c(1:length(index))]
        }
        ####  Assign gamma values
        gamma.old <- est.pat$Gamma
        index <- which( is.na(est.pat$Gamma)==TRUE )
        if( length(index)>0 ){
          gamma.old[index] <-  upd.par[1:length(index)]
          upd.par <- upd.par[-c(1:length(index))]
        }
        ####  Assign omega values
        omega.old <- est.pat$Omega
        for( i in 1:no.K.y ){
          omega.tmp <- est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),]
          index <- which( is.na(omega.tmp)==TRUE )
          if( length(index)>0 ){
            omega.tmp[index] <- upd.par[c(1:length(index))]
            omega.old[((i-1)*no.K.x+1):(i*no.K.x),] <- omega.tmp
            upd.par <- upd.par[-c(1:length(index))]
          }
        }
        ####  Assign pimat values
        pimat.old <- est.pat$Pi
        index <- which( is.na(est.pat$Pi)==TRUE )
        if( length(index)>0 ){
          pimat.old[index] <-  upd.par[1:length(index)]
          upd.par <- upd.par[-c(1:length(index))]
        }
        ####  Assign zetamat values
        zetamat.old <- est.pat$Zeta
        index <- which( is.na(est.pat$Zeta)==TRUE )
        if( length(index)>0 ){
          zetamat.old[index] <-  upd.par[1:length(index)]
          upd.par <- upd.par[-c(1:length(index))]
        }
        ####  Assign psi values
        psivec.old <- my_vech( x=est.pat$Psi,diagonal=TRUE )
        index <- which( is.na(psivec.old)==TRUE )
        psivec.old[index] <- upd.par[1:length(index)]
        psi.old <- lower.to.full.withdiag (x=psivec.old,d=no.K.y,symmetric=TRUE)
        
        ########  Update the latent variable values
        if( aghq.type==1 ){
          
          eta.xi.est.EM <- UpdateEtaXiProbit_QISEM(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                   alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                   beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                   noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ) 
          
          ####  To avoid the code converges to a stationary point, we will check the Hessian matrix before proceed.
          non.converge <- which( eta.xi.est.EM$ConvergeCheck[,3]==0 )
          if( length(non.converge)>0 ){
            
            ########  If we have nonconverged subjects, we randomly generate control$random.latent starting values and use the one with the highest likelihood value as the starting value.
            for( i in 1:length(non.converge) ){
              
              random.xi.ini <- matrix( rnorm(control$random.latent*no.K.x), nrow=control$random.latent, ncol=no.K.x )
              random.eta.ini <- matrix( rnorm(control$random.latent*no.K.y), nrow=control$random.latent, ncol=no.K.y )
              
              ####  Find the best starting value
              htilde.temp <- rep(NA,control$random.latent)
              for( j in 1:control$random.latent ){
                htilde.temp[j] <- HObjectProbit_QISEM(y_in=y[non.converge[i],,drop=FALSE], x_in=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, eta_in=random.eta.ini[j,,drop=FALSE], xi_in=random.xi.ini[j,,drop=FALSE], 
                                                      alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                      beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old, noK_y_1=no.K.y.1 ) 
              }
              opt.index <- which.max( htilde.temp )
              current.update <- UpdateEtaXiProbit_QISEM(y_in=y[non.converge[i],,drop=FALSE], x_in=x[non.converge[i],,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, eta_in=random.eta.ini[opt.index,,drop=FALSE], xi_in=random.xi.ini[opt.index,,drop=FALSE], 
                                                        alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                                        beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                        noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ) 
              
              
              ####
              if( current.update$ConvergeCheck[i,3]==1 ){
                
                ########  Then the new starting value is converged.
                eta.xi.est.EM$est.mode[ non.converge[i], ] <- current.update$est.mode[i,,drop=FALSE]
                eta.xi.est.EM$ConvergeCheck[ non.converge[i], ] <- current.update$ConvergeCheck[i,,drop=FALSE]
                #est.xi.eta.EM$est.hess[ , c( (3*(non.converge[i]-1)+1):(3*non.converge[i]) ) ] <- est.xi.eta.EM.ZeroStart$est.hess
                
              }
              
            }
            
            non.converge <- which( eta.xi.est.EM$ConvergeCheck[,3]==0 )
            if( length(non.converge)>0 ){
              
              ####  Then I gave up.... Further, if AGHQ is used, I will swith it to ordinary Gauss-Hermite quadrature. 
              ####  But we have the possibility to specify as an input that we want to increase the number of quadrature points.
              if( estimator$approx.meth=='AGHQ' ){
                aghq.type <- 2
              }
              
            }
          }
          
          eta.xi.est <- eta.xi.est.EM$est.mode[,1:(no.K.y+no.K.x),drop=FALSE]
          
          
        }
        
        ########  Updated function values
        if( estimator$approx.meth=='Laplace' ){
          
          g1.mat <- -1.0*QISEM_Probit_ML_Grad_Laplace(y_in=y, x_in=x, laporder=lap.order, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                      alpha_x_in=alpha.x.old, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x.old, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x,
                                                      phi_in=phi.old, phi_pos=phi.pos,
                                                      alpha_y_in=alpha.y.old, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y.old, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y, 
                                                      bmat_in=bmat.old, bmat_pos=bmat.pos,
                                                      gamma_in=gamma.old, gamma_pos=gamma.pos, 
                                                      omega_in=omega.old, omega_pos=omega.pos, 
                                                      pimat_in=pimat.old, pimat_pos=pimat.pos, zetamat_in=zetamat.old, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos,
                                                      noK_y_1=no.K.y.1, account=ifelse( (estimator$use.EM==FALSE), 1, 0), uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                      uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat )
          
          func.val.upd <- -1.0*QISEM_Probit_ML_Object_Laplace(y_in=y, x_in=x, laporder=lap.order, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                              alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                              alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                              bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                              noK_y_1=no.K.y.1, uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                              uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3)
          
        } else {
          
          g1.mat <- -1.0*QISEM_Probit_ML_Grad_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                   alpha_x_in=alpha.x.old, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x.old, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x,
                                                   phi_in=phi.old, phi_pos=phi.pos,
                                                   alpha_y_in=alpha.y.old, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y.old, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y, 
                                                   bmat_in=bmat.old, bmat_pos=bmat.pos,
                                                   gamma_in=gamma.old, gamma_pos=gamma.pos, 
                                                   omega_in=omega.old, omega_pos=omega.pos, 
                                                   pimat_in=pimat.old, pimat_pos=pimat.pos, zetamat_in=zetamat.old, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos,
                                                   noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghp_eta=gh.point.y, ghp_eta_pos=gh.uniqpos.eta, 
                                                   ghq_type=aghq.type, account=ifelse( (estimator$use.EM==FALSE), 1, 0), uniqsym3=deri.3rd$Uniq3, vec2mat_3rd=vecmat)
          
          func.val.upd <- -1.0*QISEM_Probit_ML_Object_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                           alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                           alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                           bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                           noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghq_type=aghq.type )
          
        } 
        
      } 
      
      
      ########  Check whether the algorithm converges.
      ########    We don't want the small difference is caused by the small step length.
      g1 <- matrix(rowSums( g1.mat ),ncol=1)
      if( control$crit=='gradient' ){
        
        curr.diff <- max( abs(g1-g0) )
        if( curdiff<control$tol.bfgs & reset==FALSE ) {
          proceed <- FALSE
        }
        
      } else if( control$crit=='funcval' ) {
        
        curr.diff <- abs(func.val.upd - func.val)
        if( curr.diff<( control$tol.bfgs*(abs(func.val)+control$tol.bfgs) ) & reset==FALSE ) {
          proceed <- FALSE
        }
        
      } else {
        
        curr.diff <- max( abs(upd.par.keep-curr.par) )
        if( curr.diff<control$tol.bfgs & reset==FALSE ) {
          proceed <- FALSE
        }
        
      } 
      
      if( control$verbose==TRUE){
        cat( 'Step ', bfgs.k, '. The diff in ', control$crit, ' is ' ,curr.diff, '. The function value is ', round(func.val.upd,4), '\n', sep='')
      }
      
      ########  The updated values are used as old values in the next step.
      curr.par <- upd.par.keep
      func.val <- func.val.upd
      y0 <- g1 - g0
      
      ####  Update dmat
      dmat0 <- ( diag(1,npar)-s0%*%t(y0)/c(t(y0)%*%s0) )%*%dmat0%*%( diag(1,npar)-y0%*%t(s0)/c(t(y0)%*%s0) ) + s0%*%t(s0)/(c(t(y0)%*%s0))
      
      
      if( bfgs.k>=control$maxstep.bfgs ){
        proceed <- FALSE
      }
      
      if( proceed==FALSE ){
        break
      }
      
      bfgs.k <- bfgs.k + 1
      
      if( any( is.nan(curr.par)==TRUE ) ){
        bfgs.k <- control$maxstep.bfgs
        break
      }
      
    }
    
  }else {
    
    cat('Not supported yet.','\n')
    
  }
  
  ####################################################################################################################
  ####  Sixth, we gather the results from the BFGS algorithm
  ####################################################################################################################
  res <- list()
  res$method <- paste( estimator$approx.meth, 'with order', estimator$approx.order, 'EM is',estimator$use.EM )
  res$par <- c(curr.par)
  par.est.mat <- list()
  par.est.mat$Alpha.X <- alpha.x.old
  par.est.mat$Beta.X <- beta.x.old
  par.est.mat$Phi <- phi.old
  par.est.mat$Alpha.Y <- alpha.y.old
  par.est.mat$Beta.Y <- beta.y.old
  par.est.mat$Bmat <- bmat.old
  par.est.mat$Gamma <- gamma.old
  par.est.mat$Omega <- omega.old
  par.est.mat$Pi <- pimat.old
  par.est.mat$Zeta <- zetamat.old
  par.est.mat$Psi <- psi.old
  res$par.mat <- par.est.mat
  res$est.etaxi <- eta.xi.est
  
  ####################################################################################################################
  ####  Seventh, we compute the standard errors and so forth
  ####################################################################################################################
  res$converge <- ( bfgs.k<=control$maxstep.bfgs )
  res$neg.var <- any( c(eigen(phi.old)$values,diag(psi.old))<=0 )
  res$diff <- curr.diff
  res$crit <- control$crit
  res$step <- bfgs.k
  res$grad <- c(g1)
  if( link=='logit' ){
    #####  Not finished
  } else {
    
    if( estimator$approx.meth=='Laplace' ) {
      
      res$log.like <- c( HObjectProbit_QISEM(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                             alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                             beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                             noK_y_1=no.K.y.1 ),
                         QISEM_Probit_ML_Object_Laplace(y_in=y, x_in=x, laporder=1, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                        alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                        alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                        bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                        noK_y_1=no.K.y.1, uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                        uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3),
                         QISEM_Probit_ML_Object_Laplace(y_in=y, x_in=x, laporder=2, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                        alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                        alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                        bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                        noK_y_1=no.K.y.1, uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                        uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3))
      
      
    } else {
      
      res$log.like <- c( HObjectProbit_QISEM(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                             alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, alpha_y_in=alpha.y.old, 
                                             beta_y_in=beta.y.old, bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                             noK_y_1=no.K.y.1 ),
                         QISEM_Probit_ML_Object_Laplace(y_in=y, x_in=x, laporder=1, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                        alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                        alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                        bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                        noK_y_1=no.K.y.1, uniqcomb4=deri.4th$UniqComb, uniqsym4=deri.4th$Uniq4,
                                                        uniqcomb3_4=deri.3rd$UniqComb_3rd_4, uniqcomb3_6=deri.3rd$UniqComb_3rd_6, uniqsym3=deri.3rd$Uniq3),
                         QISEM_Probit_ML_Object_AGHQ(y_in=y, x_in=x, noL_y=no.cat.y, noL_x=no.cat.x, eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                                     alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                                     alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                                     bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                                     noK_y_1=no.K.y.1, ghp=gh.point, ghw=gh.weight, noGH=no.node.grid, ghq_type=aghq.type ) )
      
    }
    
    
  }
  
  ########    Standard errors are only computed if the results are admissible.
  if( res$converge==TRUE & res$neg.var==FALSE ){
    
    if( control$method=='BFGS' | control$method=='bfgs' ){
      res$bfgs.se <- sqrt(diag(dmat0))
    }
    
    num.var <- g1.mat%*%t(g1.mat) ####  This is in fact -1 times the hessian
    inv.hess <- solve(num.var)
    ####  Ordinary se (Not sandwich estimator)
    if( control$asy.cov==TRUE & sandwich.se==FALSE ){
      
      res$asy.cov <- inv.hess
      ########  Check positive definitness
      if( all( eigen(res$asy.cov)>0 )==TRUE ){
        res$asy.cov.PD <- TRUE
      } else {
        res$asy.cov.PD <- FALSE
        res$warnings <- 'Approximated asymptotic covariance matrix is not positive definite. Algorithm may converge to a saddlepoint.'
      }
    }
    res$se <- sqrt( diag(inv.hess) )
    
    if( sandwich.se==TRUE ){
      
      ########  Different approximations of the sandwich estimator of se are considered here.
      ########  If the Hessian approximation in BFGS is good enough, then dmat0 is the Hessian.
      sandwich.asy.cov <- dmat0%*%num.var%*%dmat0
      if( control$asy.cov==TRUE ){
        
        res$asy.cov <- sandwich.asy.cov
        ########  Check positive definitness
        if( all( eigen(res$asy.cov)$values>0 )==TRUE ){
          res$asy.cov.PD <- TRUE
        } else {
          res$asy.cov.PD <- FALSE
          res$warnings <- 'Approximated asymptotic covariance matrix is not positive definite. Algorithm may converge to a saddlepoint.'
        }
      }
      res$sandwich.se.v1 <- sqrt( diag(sandwich.asy.cov) )
      
    }
    
  }
  
  res
  
}

############################################################
########    Arguments
########       y and x:  data matrix.
########       method: a list of two components. Wald=TRUE if Wald CI is wanted. CDParBoot=TRUE if bootstrap CI is wanted.
########       est.val: a list that consists of the estimated values of fixed parameters. The components include Alpha.Y, Beta.Y, Alpha.X, Beta.X, Phi, Bmat, Gamma, Omega, Pi, Zeta, and Psi.
########       est.pat: a list that contains the positions of the free parameters. NA means unknown parameters and values means that parameters are fixed to the provided values.
########                It should contain the following components Beta.Y, Beta.X, Phi, Bmat, Gamma, Omega, Pi, Zeta, and Psi.  
########       asy.cov: the covariance matrix of the fixed parameter estimator. If \sqrt{n}(\hat{theta}-theta) = N(0,Sigma), then asy.cov is Sigma/n.
########                The positive definiteness of asy.cov needs to be checked externally.
########       control:  a list that supply the following components:
########          individual: a vector indicating latent variables should be estimated for which person.
########          cover.level:  The desired coverage probability of covering the true value of latent variables.
########          bstrap:  How many bootstrap samples should we generated for the fixed parameters. 
########          mhiter:  How long the Metropolis-Hastings sampling should be
########          delta:  A vector of two numerial controling the proposal distribution. Candidate value = delta(0)*Current value + delta(1)*noise .  
########          maxstep.latent: the maximum of iterations allowed when estimating latent variables.
########          tol.latent: tolerance level when estimating latent variables.
########          maxupd: maximum step size allowed when estimating latent variables.
############################################################
Construct.Latent.CI <- function( y, x, method, est.val, est.pat, asy.cov, control ){
  
  ####################################################################################################################
  ####  First, we need to gather some basic info, e.g., number of y, x, xi, and eta, etc.
  ####################################################################################################################
  n <- nrow(y)
  no.J.y <- nrow(est.val$Beta.Y)
  no.K.y <- ncol(est.val$Beta.Y)
  no.J.x <- nrow(est.val$Beta.X)
  no.K.x <- ncol(est.val$Beta.X)
  no.K.y.2 <- ncol(est.pat$Pi)
  no.K.y.1 <- no.K.y - no.K.y.2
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
  
  
  ####################################################################################################################
  ####  Thrid, we need to assign the estimated value
  ####################################################################################################################
  alpha.x.old <- est.val$Alpha.X
  beta.x.old <- est.val$Beta.X
  phi.old <- est.val$Phi
  alpha.y.old <- est.val$Alpha.Y
  beta.y.old <- est.val$Beta.Y
  bmat.old <- est.val$Bmat
  gamma.old <- est.val$Gamma
  omega.old <- est.val$Omega
  pimat.old <- est.val$Pi
  zetamat.old <- est.val$Zeta
  psi.old <- est.val$Psi
  
  
  ####################################################################################################################
  ####  Fourth, we need to determine the position of free parameters.
  ####################################################################################################################
  alpha.y.pos <- matrix( 0,nrow(est.val$Alpha.Y),ncol(est.val$Alpha.Y) )
  for( i in 1:no.J.y ){
    alpha.y.pos[ i,1:(no.cat.y[i]-1) ] <- NA
  }
  alpha.tmp <- matrix( 1:(nrow(est.val$Alpha.Y)*ncol(est.val$Alpha.Y)),nrow(est.val$Alpha.Y),ncol(est.val$Alpha.Y) )
  alpha.tmp[ which(is.na(alpha.y.pos)==FALSE) ] <- NA
  alpha.y.pos.vec <- c(t(alpha.tmp)) ####
  alpha.y.pos.vec <- alpha.y.pos.vec[ which(is.na(alpha.y.pos.vec)==FALSE) ]
  
  alpha.x.pos <- matrix( 0,nrow(est.val$Alpha.X),ncol(est.val$Alpha.X) )
  for( i in 1:no.J.x ){
    alpha.x.pos[ i,1:(no.cat.x[i]-1) ] <- NA
  }
  alpha.tmp <- matrix( 1:(nrow(est.val$Alpha.X)*ncol(est.val$Alpha.X)),nrow(est.val$Alpha.X),ncol(est.val$Alpha.X) )
  alpha.tmp[ which(is.na(alpha.x.pos)==FALSE) ] <- NA
  alpha.x.pos.vec <- c(t(alpha.tmp)) ####
  alpha.x.pos.vec <- alpha.x.pos.vec[ which(is.na(alpha.x.pos.vec)==FALSE) ]
  
  ####  The first column of est.pat$Beta.Y is the number of unknown parameters 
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
  ####  The first column of est.pat$Beta.Y is the number of unknown parameters 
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
  ####  Phi matrix
  vecgradphi <- my_vech(x=est.pat$Phi, diagonal = TRUE)
  index <- which(is.na(vecgradphi)==TRUE)
  phi.pos <- matrix(NA,length(index),2)
  count <- 1
  for( i in 1:no.K.x ){
    for(j in 1:no.K.x) {
      if( i<=j & is.na(est.pat$Phi[i,j])==TRUE ) {
        phi.pos[count,] <- c(i,j)
        count <- count + 1
      }
    }
  }
  ####  Bmat
  bmat.pos <- which(is.na(est.pat$Bmat)==TRUE, arr.ind=TRUE)
  ####  Gamma
  gamma.pos <- which(is.na(est.pat$Gamma)==TRUE, arr.ind=TRUE)
  ####  Omega matrix (The last column is used to indicate which eta.)
  for( i in 1:no.K.y ){
    if( i==1 ){
      if( sum(is.na(est.pat$Omega[1:no.K.x,]))>0 ){
        omega.pos <- cbind( which( is.na(est.pat$Omega[1:no.K.x,])==TRUE, arr.ind=TRUE ),i )
      } else {
        omega.pos <- matrix(NA,0,2)
      }
      
    } else {
      if( sum(is.na(est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),]))>0 ){
        omega.pos <- rbind( omega.pos,
                            cbind( which( is.na(est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),])==TRUE, arr.ind=TRUE ),i ) )
      } 
    }
  }
  if( sum(is.na(est.pat$Omega)==TRUE)==0 & all(est.val$Omega==0) ){
    zero.omega <- 1
  } else {
    zero.omega <- 0
  }
  ####  Pi
  #pimat.pos <- which(is.na(est.pat$Pi)==TRUE, arr.ind=TRUE)
  for( i in 1:no.K.y.1 ){
    if( i==1 ){
      if( sum(is.na(est.pat$Pi[1:no.K.x,]))>0 ){
        pimat.pos <- cbind( which( is.na(est.pat$Pi[1:no.K.x,])==TRUE, arr.ind=TRUE ),i )
      } else {
        pimat.pos <- matrix(NA,0,2)
      }
      
    } else {
      if( sum(is.na(est.pat$Pi[((i-1)*no.K.x+1):(i*no.K.x),]))>0 ){
        pimat.pos <- rbind( pimat.pos,
                            cbind( which( is.na(est.pat$Pi[((i-1)*no.K.x+1):(i*no.K.x),])==TRUE, arr.ind=TRUE ),i ) )
      } 
    }
  }
  pimat.pos <- cbind( pimat.pos,ceiling(pimat.pos[,1]/no.K.x) )
  ####  Zeta
  #zetamat.pos <- which(is.na(est.pat$Zeta)==TRUE, arr.ind=TRUE)
  for( i in 1:no.K.y.1 ){
    if( i==1 ){
      if( sum(is.na(est.pat$Zeta[1:no.K.y.2,]))>0 ){
        zetamat.pos <- cbind( which( is.na(est.pat$Zeta[1:no.K.y.2,])==TRUE, arr.ind=TRUE ),i )
      } else {
        zetamat.pos <- matrix(NA,0,2)
      }
      
    } else {
      if( sum(is.na(est.pat$Zeta[((i-1)*no.K.x+1):(i*no.K.x),]))>0 ){
        zetamat.pos <- rbind( pimat.pos,
                              cbind( which( is.na(est.pat$Zeta[((i-1)*no.K.y.2+1):(i*no.K.y.2),])==TRUE, arr.ind=TRUE ),i ) )
      } 
    }
  }
  zetamat.pos <- cbind( zetamat.pos,ceiling(zetamat.pos[,1]/no.K.x) )
  if( sum(is.na(est.pat$Zeta)==TRUE)==0 & all(est.val$Zeta==0) ){
    zero.zeta <- 1
  } else {
    zero.zeta <- 0
  }
  ####  Psi
  vecgradpsi <- my_vech(x=est.pat$Psi, diagonal = TRUE)
  index <- which(is.na(vecgradpsi)==TRUE)
  psi.pos <- matrix(NA,length(index),2)
  count <- 1
  for( i in 1:no.K.y ){
    for(j in 1:no.K.y) {
      if( i<=j & is.na(est.pat$Psi[i,j])==TRUE ) {
        psi.pos[count,] <- c(i,j)
        count <- count + 1
      }
    }
  }
  
  ####################################################################################################################
  ####  Start to construct CI
  ####################################################################################################################
  if( is.null(control$individual)==TRUE ){
    control$individual <- 1:n
  } 
  eta.xi.est <- matrix( 0, length(control$individual), no.K.y+no.K.x )
  eta.xi.est.EM <- UpdateEtaXiProbit_QISEM(y_in=y[control$individual,,drop=FALSE], x_in=x[control$individual,,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, 
                                           eta_in=eta.xi.est[control$individual,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[control$individual,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                           alpha_x_in=alpha.x.old, beta_x_in=beta.x.old, phi_in=phi.old, 
                                           alpha_y_in=alpha.y.old, beta_y_in=beta.y.old, 
                                           bmat_in=bmat.old, gamma_in=gamma.old, omega_in=omega.old, pimat_in=pimat.old, zetamat_in=zetamat.old, psi_in=psi.old,
                                           noK_y_1=no.K.y.1, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ) 
  
  eta.xi.est <- eta.xi.est.EM$est.mode[,1:(no.K.y+no.K.x),drop=FALSE]
  
  res <- list()
  res$individual <- control$individual
  
  if( method$Wald==TRUE ){
    
    EB.Wald <- CI_Latent_WaldEB(y_in=y[control$individual,,drop=FALSE], x_in=x[control$individual,,drop=FALSE], noL_y=no.cat.y, noL_x=no.cat.x, 
                                eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                alpha_x_in=alpha.x.old, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x.old, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x, phi_in=phi.old, phi_pos=phi.pos,
                                alpha_y_in=alpha.y.old, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y.old, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y, 
                                bmat_in=bmat.old, bmat_pos=bmat.pos, gamma_in=gamma.old, gamma_pos=gamma.pos, omega_in=omega.old, omega_pos=omega.pos, 
                                pimat_in=pimat.old, pimat_pos=pimat.pos, zetamat_in=zetamat.old, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos,
                                noK_y_1=no.K.y.1, asy_cov=asy.cov, quant=qnorm(1-(1-control$cover.level)/2) )
    
    res$EB.low <- EB.Wald$eb.low
    res$EB.upp <- EB.Wald$eb.upp
    res$Wald.low <- EB.Wald$wald.low
    res$Wald.upp <- EB.Wald$wald.upp
    
  }  
  if( method$CDParBoot==TRUE ) {
    
    ########    Get the vector of parameter estimates
    curr.par <- NULL
    ####  alpha.y and beta.y 
    for( i in 1:no.J.y ){
      curr.par <- c( curr.par,alpha.y.old[i,1:(no.cat.y[i]-1)] )
    }
    est.index <- which( is.na( t(est.pat$Beta.Y) )==TRUE )
    curr.par <- c(curr.par,t(beta.y.old)[est.index])
    ####  alpha.x and beta.x 
    for( i in 1:no.J.x ){
      curr.par <- c( curr.par,alpha.x.old[i,1:(no.cat.x[i]-1)] )
    }
    est.index <- which( is.na( t(est.pat$Beta.X) )==TRUE )
    curr.par <- c(curr.par,t(beta.x.old)[est.index])
    ####  phi
    est.index <- which( is.na(my_vech( x=est.pat$Phi,diagonal=TRUE ))==TRUE )
    curr.par <- c( curr.par,my_vech( x=phi.old,diagonal=TRUE )[est.index] )
    ####  B
    est.index <- which( is.na(est.pat$Bmat)==TRUE )
    curr.par <- c(curr.par,bmat.old[est.index])
    ####  gamma
    est.index <- which( is.na(est.pat$Gamma)==TRUE )
    curr.par <- c(curr.par,gamma.old[est.index])
    ####  omega
    for( i in 1:no.K.y ){
      omega.tmp <- est.pat$Omega[((i-1)*no.K.x+1):(i*no.K.x),]
      est.index <- which( is.na(omega.tmp)==TRUE )
      omega.tmp <- omega.old[((i-1)*no.K.x+1):(i*no.K.x),]
      curr.par <- c(curr.par,omega.tmp[est.index])
    }
    ####  Pimat
    est.index <- which(is.na(est.pat$Pi)==TRUE)
    curr.par <- c(curr.par,pimat.old[est.index])
    ####  Zeta matrix
    est.index <- which(is.na(est.pat$Zeta)==TRUE)
    curr.par <- c(curr.par,zetamat.old[est.index])
    ####  Psi matrix
    est.index <- which( is.na(my_vech( x=est.pat$Psi,diagonal=TRUE ))==TRUE )
    curr.par <- c(curr.par,my_vech( x=psi.old,diagonal=TRUE )[est.index])
    
    ########    Draw samples from the normal distribution of parameter estimators.
    ########      More numbers are generated than required to ensure that we get enough admissible solutions.
    parvec.potential <- rmvnorm( n=1.5*control$bstrap, mean=c(curr.par), sigma=asy.cov )
    
    ########     Remove inadmissible random draws such as non-positive definte covariance matrices and non-monotone alpha values.
    parvec.all <- BootFilter( parmat=parvec.potential, noL_y=no.cat.y, noL_x=no.cat.x, alpha_x_pos=alpha.x.pos.vec, noJ_x=no.J.x, nbeta_x=n.beta.x, phi_in=phi.old, phi_pos=phi.pos,
                              alpha_y_pos=alpha.y.pos.vec, noJ_y=no.J.y, nbeta_y=n.beta.y, 
                              bmat_pos=bmat.pos, gamma_pos=gamma.pos, omega_pos=omega.pos, 
                              pimat_pos=pimat.pos, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos )
    if( nrow(parvec.all)>=control$bstrap ){
      parvec.all <- parvec.all[1:control$bstrap,]
    } 
    rm(parvec.potential)
    
    ########    Start the MCMC sampling.
    ########    The code is not efficient at the current stage.
    bootrand <- try( CDBootstrap_MCMC( y_in=y[control$individual,,drop=FALSE], x_in=x[control$individual,,drop=FALSE], parmat=parvec.all, noL_y=no.cat.y, noL_x=no.cat.x, 
                                       eta_in=eta.xi.est[,1:no.K.y,drop=FALSE], xi_in=eta.xi.est[,(no.K.y+1):(no.K.y+no.K.x),drop=FALSE], 
                                       alpha_x_in=alpha.x.old, alpha_x_pos=alpha.x.pos.vec, beta_x_in=beta.x.old, beta_x_pos=beta.x.pos, nbeta_x=n.beta.x, phi_in=phi.old, phi_pos=phi.pos,
                                       alpha_y_in=alpha.y.old, alpha_y_pos=alpha.y.pos.vec, beta_y_in=beta.y.old, beta_y_pos=beta.y.pos, nbeta_y=n.beta.y, 
                                       bmat_in=bmat.old, bmat_pos=bmat.pos, gamma_in=gamma.old, gamma_pos=gamma.pos, omega_in=omega.old, omega_pos=omega.pos, 
                                       pimat_in=pimat.old, pimat_pos=pimat.pos, zetamat_in=zetamat.old, zetamat_pos=zetamat.pos, psi_in=psi.old, psi_pos=psi.pos,
                                       noK_y_1=no.K.y.1, mh_iter=control$mh_iter, delta=control$delta, maxit=control$maxstep.latent, maxdif=control$tol.latent, maxupd=control$maxupd ),TRUE )
    
    if( inherits(bootrand,'try-error')==FALSE ){
      
      sample.quant <- apply( bootrand$simXi, 1, function(z) quantile( x=z, probs=c((1-control$cover.level)/2,1-(1-control$cover.level)/2), na.rm = TRUE ) )
      res$CDBootstrap_MH.low <- matrix(sample.quant[1,],length(control$individual),no.K.y+no.K.x,byrow=TRUE)
      res$CDBootstrap_MH.upp <- matrix(sample.quant[2,],length(control$individual),no.K.y+no.K.x,byrow=TRUE)
      res$CDBootstrap_MH.acceptProb <- c( bootrand$acceptProb )
      rm( list=c('sample.quant') )
      
    }
    
  } 
  
  res
  
}

################################################################
########  Some ancillary functions needed
################################################################
Model.Build <- function( est.pat ){
  
  n <- nrow(y)
  no.J.y <- nrow(est.pat$Beta.Y)
  no.K.y <- ncol(est.pat$Beta.Y)
  no.J.x <- nrow(est.pat$Beta.X)
  no.K.x <- ncol(est.pat$Beta.X)
  
  ####  Construct loading for y
  model.coef <-matrix(NA,ncol(est.pat$Beta.Y),nrow(est.pat$Beta.Y))
  for( i1 in 1:ncol(est.pat$Beta.Y) ){ 
    for( i2 in 1:nrow(est.pat$Beta.Y) ){
      model.coef[i1,i2] <- paste(est.pat$Beta.Y[i2,i1],'*y',i2,sep='')
    }
  }
  est.model <- 'eta'
  model.factor <- matrix(NA,no.K.y,1)
  for(i1 in 1:nrow(model.coef)){
    if(i1!=1){
      model.factor[i1,1] <- paste('eta',i1,'=~',sep='')
    } else {
      model.factor[i1,1] <- paste(i1,'=~',sep='')
    }
    for(i2 in 1:ncol(model.coef)){
      if(i2==1){
        model.factor[i1,1] <- paste(model.factor[i1,1],model.coef[i1,i2],sep='')
      } else if(i2==ncol(model.coef)){
        model.factor[i1,1] <- paste(model.factor[i1,1],'+',model.coef[i1,i2],';')
      } else {
        model.factor[i1,1] <- paste(model.factor[i1,1],'+',model.coef[i1,i2])
      }
    }
    est.model <- paste(est.model,model.factor[i1,1],sep='')
  }
  
  ####  Construct loading for x
  if( is.null(est.pat$Beta.X)==FALSE ) {
    
    model.coef <- matrix(NA,ncol(est.pat$Beta.X),nrow(est.pat$Beta.X))
    for( i1 in 1:ncol(est.pat$Beta.X) ){ 
      for( i2 in 1:nrow(est.pat$Beta.X) ){
        model.coef[i1,i2] <- paste(est.pat$Beta.X[i2,i1],'*x',i2,sep='')
      }
    }
    est.model <- paste(est.model,'xi',sep='')
    model.factor <- matrix(NA,no.K.x,1)
    for(i1 in 1:nrow(model.coef)){
      if(i1!=1){
        model.factor[i1,1] <- paste('xi',i1,'=~',sep='')
      } else {
        model.factor[i1,1] <- paste(i1,'=~',sep='')
      }
      for(i2 in 1:ncol(model.coef)){
        if(i2==1){
          model.factor[i1,1] <- paste(model.factor[i1,1],model.coef[i1,i2],sep='')
        } else if(i2==ncol(model.coef)){
          model.factor[i1,1] <- paste(model.factor[i1,1],'+',model.coef[i1,i2],';')
        } else {
          model.factor[i1,1] <- paste(model.factor[i1,1],'+',model.coef[i1,i2])
        }
      }
      est.model <- paste(est.model,model.factor[i1,1],sep='')
    }
    
    ####  If Omega is not a zero matrix, we need to define stand alone factors.
    
    
  }
  
  ####  Include Gamma and Omega
  if( is.null(est.pat$Gamma)==FALSE | is.null(est.pat$Omega)==FALSE ){
    
    for( i1 in 1:no.K.y ){
      ####  Gamma
      if( is.null(est.pat$Gamma)==FALSE ){
        for( i2 in 1:no.K.x ){
          if( i2==1 ){
            est.model <- paste( est.model, 'eta',i1,'~',est.pat$Gamma[i1,i2],'*xi',i2,sep='')
          } else if( i2==no.K.x ){
            est.model <- paste( est.model, '+',est.pat$Gamma[i1,i2],'*xi',i2,sep='')
          } else {
            est.model <- paste( est.model, '+',est.pat$Gamma[i1,i2],'*xi',i2,sep='')
          }
        }
      }
      ####  Omega
      if( is.null(est.pat$Omega)==FALSE ){
        
        omega.i <- est.pat$Omega[((i1-1)*no.K.x+1):(i1*no.K.x),((i1-1)*no.K.x+1):(i1*no.K.x)]
        if( sum(is.na(omega.i)==TRUE)==0 ){
          est.model <- paste( est.model,';',sep='')
        } else {
          omega.na.pos <- which( is.na(omega.i)==TRUE, arr.ind=TRUE)
          for( i2 in 1:nrow(omega.na.pos) ){
            if( i2==nrow(omega.na.pos) ){
              est.model <- paste( est.model, '+',omega.i[ omega.na.pos[i2,1],omega.na.pos[i2,2] ],'*xi',omega.na.pos[i2,1],'xi',omega.na.pos[i2,2],';',sep='')
            } else {
              est.model <- paste( est.model, '+',omega.i[ omega.na.pos[i2,1],omega.na.pos[i2,2] ],'*xi',omega.na.pos[i2,1],'xi',omega.na.pos[i2,2],sep='')
            }
          }
        }
        
      }
      
    }
  }
  
  est.model
}

#### skewness and execess kurtosis
fleishman <- function(n,skew,kurt){
  rx <- rnorm(n,0,1)
  
  object_fleish <- function(x){
    b<-x[1];c<-x[2];d<-x[3]
    eq1 <- b^2 + 6*b*d + 2*c^2 + 15*d^2 - 1
    eq2 <- 2*c*(b^2 + 24*b*d + 105*d^2 + 2) - skew
    eq3 <- 24*(b*d + c^2*(1 + b^2 + 28*b*d) +
                 d^2*(12 + 48*b*d + 141*c^2 + 225*d^2)) - kurt
    eq <- c(eq1,eq2,eq3)
    sum(eq^2)
  }
  
  out <- nlminb(start=c(1,0,0), objective=object_fleish,scale=10)
  if(out$convergence != 0) warning("no convergence")            
  b<-out$par[1];c<-out$par[2];d<-out$par[3]
  a <- -c
  a+b*rx+c*rx^2+d*rx^3
}
#### Compute kurtosis (not excess kurtosis)
# moments::kurtosis(fleishman(10000,0,0))

#### Maurelli (input is the excess kurtosis)
ValeMaurelli <- function(n, COR, skewness, kurtosis, debug = FALSE) {
  
  fleishman1978_abcd <- function(skewness, kurtosis) {
    system.function <- function(x, skewness, kurtosis) {
      b.=x[1L]; c.=x[2L]; d.=x[3L]
      eq1 <- b.^2 + 6*b.*d. + 2*c.^2 + 15*d.^2 - 1
      eq2 <- 2*c.*(b.^2 + 24*b.*d. + 105*d.^2 + 2) - skewness
      eq3 <- 24*(b.*d. + c.^2*(1 + b.^2 + 28*b.*d.) +
                   d.^2*(12 + 48*b.*d. + 141*c.^2 + 225*d.^2)) - kurtosis
      eq <- c(eq1,eq2,eq3)
      sum(eq^2) ## SS
    }
    
    out <- nlminb(start=c(1,0,0), objective=system.function,
                  scale=10,
                  control=list(trace=0),
                  skewness=skewness, kurtosis=kurtosis)
    if(out$convergence != 0) warning("no convergence")
    b. <- out$par[1L]; c. <- out$par[2L]; d. <- out$par[3L]; a. <- -c.
    c(a.,b.,c.,d.)
  }
  
  getICOV <- function(b1, c1, d1, b2, c2, d2, R) {
    objectiveFunction <- function(x, b1, c1, d1, b2, c2, d2, R) {
      rho=x[1L]
      eq <- rho*(b1*b2 + 3*b1*d2 + 3*d1*b2 + 9*d1*d2) +
        rho^2*(2*c1*c2) + rho^3*(6*d1*d2) - R
      eq^2
    }
    
    #gradientFunction <- function(x, bcd1, bcd2, R) {
    #
    #}
    
    out <- nlminb(start=R, objective=objectiveFunction,
                  scale=10, control=list(trace=0),
                  b1=b1, c1=c1, d1=d1, b2=b2, c2=c2, d2=d2, R=R)
    if(out$convergence != 0) warning("no convergence")
    rho <- out$par[1L]
    rho
  }
  
  # number of variables
  nvar <- ncol(COR)
  # check skewness
  if(length(skewness) == nvar) {
    SK <- skewness
  } else if(length(skewness == 1L)) {
    SK <- rep(skewness, nvar)
  } else {
    stop("skewness has wrong length")
  }
  
  if(length(kurtosis) == nvar) {
    KU <- kurtosis
  } else if(length(skewness == 1L)) {
    KU <- rep(kurtosis, nvar)
  } else {
    stop("kurtosis has wrong length")
  }
  
  # create Fleishman table
  FTable <- matrix(0, nvar, 4L)
  for(i in 1:nvar) {
    FTable[i,] <- fleishman1978_abcd(skewness=SK[i], kurtosis=KU[i])
  }
  
  # compute intermediate correlations between all pairs
  ICOR <- diag(nvar)
  for(j in 1:(nvar-1L)) {
    for(i in (j+1):nvar) {
      if(COR[i,j] == 0) next
      ICOR[i,j] <- ICOR[j,i] <-
        getICOV(FTable[i,2], FTable[i,3], FTable[i,4],
                FTable[j,2], FTable[j,3], FTable[j,4], R=COR[i,j])
    }
  }
  
  if(debug) {
    cat("\nOriginal correlations (for Vale-Maurelli):\n")
    print(COR)
    cat("\nIntermediate correlations (for Vale-Maurelli):\n")
    print(ICOR)
    cat("\nEigen values ICOR:\n")
    print( eigen(ICOR)$values )
  }
  
  # generate Z ## FIXME: replace by rmvnorm once we use that package
  #set.seed(seed)
  X <- Z <- MASS::mvrnorm(n=n, mu=rep(0,nvar), Sigma=ICOR)
  
  # transform Z using Fleishman constants
  for(i in 1:nvar) {
    X[,i] <- FTable[i,1L] + FTable[i,2L]*Z[,i] + FTable[i,3L]*Z[,i]^2 +
      FTable[i,4L]*Z[,i]^3
  }
  
  X
}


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









#Check for categories with few responses
#NQuest is the number of questions
NQuest <- dim(sallis)[2]
N <- dim(sallis)[1]   #Sample size
table_mat <- matrix(NA,nrow=NQuest,ncol=7)
for (k in 1:NQuest){
  table_mat[k,] <- table(sallis[,k])
}

#Observed variables, indicators of latent variables:
#Goal congruence (GC, xi1), Environmental uncertainty (EU, xi2), Relationship trust (RT, xi3): exogenous
#Relationship performance (RP, eta1), Relationship learning (RL, eta2): endogenous
OBS.X <- cbind(sallis$Q1,sallis$Q2,sallis$Q3,sallis$Q39,sallis$Q40,sallis$Q41,sallis$Q22,sallis$Q28,sallis$Q33)
OBS.Y <- cbind(sallis$Q44,sallis$Q45,sallis$Q46,sallis$Q14,sallis$Q15,sallis$Q16)


####  Try Lavaan for the linear SEM model
Linear.SEM.model <- ' 

# latent variable definitions
GC =~NA*X1 + X2 + X3
EU =~NA*X4 + X5 + X6
RT =~NA*X7 + X8 + X9
RP =~1*X10 + X11 + X12
RL =~1*X13 + X14 + X15

#Regressions
RL ~ GC + EU + RT
RP ~ RL + RT
GC ~~ 1*GC
EU ~~ 1*EU
RT ~~ 1*RT
'


DF_linear_SEM <- data.frame(cbind(OBS.X,OBS.Y))
sem.fit <- sem( Linear.SEM.model, data=DF_linear_SEM, ordered=c('X1','X2','X3','X4','X5','X6','X7','X8','X9','X10','X11','X12','X13','X14','X15'), zero.cell.warn=FALSE, estimator='WLSM' )
sumsem <- summary(sem.fit, fit.measure=TRUE )
semest_tmp <- sumsem$pe$est

Ini.Val <- list()
Ini.Val$Beta.X <- matrix(c(semest_tmp[1:3],rep(0,9),semest_tmp[4:6],rep(0,9),semest_tmp[7:9]),ncol=3)
semest_tmp <- semest_tmp[-c(1:9)]
Ini.Val$Beta.Y <- matrix(c(semest_tmp[1:3],rep(0,6),semest_tmp[4:6]),ncol=2)
semest_tmp <- semest_tmp[-c(1:6)]
Ini.Val$Gamma <- matrix(c(0,0,0,semest_tmp[1:3]),byrow=TRUE,nrow=2)
semest_tmp <- semest_tmp[-c(1:8)]
Ini.Val$Alpha.X <- matrix(semest_tmp[1:54],byrow=TRUE,ncol=6)
semest_tmp <- semest_tmp[-c(1:54)]
Ini.Val$Alpha.Y <- matrix(semest_tmp[1:36],byrow=TRUE,ncol=6)
semest_tmp <- semest_tmp[-c(1:36)]
semest_tmp <- semest_tmp[-c(1:15)]
Ini.Val$Psi <- diag(semest_tmp[1:2])
semest_tmp <- semest_tmp[-c(1:2)]
Ini.Val$Phi <- matrix(c(1,semest_tmp[1:2],semest_tmp[1],1,semest_tmp[3],semest_tmp[2:3],1),ncol=3)
Ini.Val$Omega <- matrix(0,nrow=6,ncol=3)
Ini.Val$Bmat <- matrix(rep(0,4),nrow=2)
Ini.Val$Pi <- matrix(rep(0,3),ncol=1)
Ini.Val$Zeta <- matrix(0)

J.X <- 9
K.X <- 3
J.Y <- 3
K.Y <- 2
Est.Pat <- list()
Est.Pat$Beta.X <- matrix( c( rep(NA,3), rep(0,9), rep(NA,3), rep(0,9), rep(NA,3) ),nrow=J.X,ncol=K.X )
Est.Pat$Phi <- matrix( NA, K.X, K.X )
diag(Est.Pat$Phi) <- 1
Est.Pat$Beta.Y <- matrix( c(1,NA,NA,rep(0,6),1,NA,NA),nrow=6,ncol=2 )   #Not flexible but works now
Est.Pat$Bmat <- matrix( c(0,0,NA,0), 2, 2 )
Est.Pat$Gamma <- matrix(c(0,NA,0,NA,NA,NA),2,3) #matrix(c(0,NA,0,NA,0,NA),K.Y,K.X)
Est.Pat$Omega <- matrix(0,6,3)
Est.Pat$Omega[3,3] <- NA
#Est.Pat$Omega[3,2] <- NA
Est.Pat$Pi <- matrix( c(0,0,NA), 3, 1 )
Est.Pat$Zeta <- matrix(NA,1,1)
Est.Pat$Psi <- diag(1,2)
Est.Pat$Psi[1,1] <- Est.Pat$Psi[2,2] <- NA

Control <- list(method='BFGS',crit='par',maxstep.latent=500,tol.latent=1e-10,maxstep.bfgs=1000,tol.bfgs=1e-04,verbose=TRUE,maxstep.em=5,maxupd=0.5,maxupd.bfgs=0.3,asy.cov=TRUE,line.search=FALSE,random.latent=1e03)

Estimator <- list(meth='ML',use.EM=FALSE,approx.meth='AGHQ',approx.order=5)

Binary.Response <- FALSE

Link <- 'probit'

No.Cat <- 7


Estimator$approx.order <- 5
Full.Est.5p <- QuadInter.SEM.Ordinal( y=OBS.Y, x=OBS.X, estimator=Estimator,binary.response = Binary.Response, link=Link, est.pat=Est.Pat, ini.val=Ini.Val, control=Control, sandwich.se=TRUE )



Full.Est.5p$par.mat$Gamma
Full.Est.5p$par.mat$Bmat
Full.Est.5p$par.mat$Omega
Full.Est.5p$par.mat$Pi
Full.Est.5p$par.mat$Zeta
Full.Est.5p$par.mat

Z_values <- Full.Est.5p$par/diag(Full.Est.5p$asy.cov)
cbind(Full.Est.5p$par,diag(Full.Est.5p$asy.cov),Z_values) 

#Gather results for simplicity
Par.mat <- Full.Est.5p$par.mat
Par.val <- Full.Est.5p$par
SD.val <- sqrt(diag(Full.Est.5p$asy.cov))

#Create a list of parameter indices in the Par.val vector for convenience
Ind.list <- c()
Ind.list[1] <- which(Par.val==Par.mat$Bmat[1,2])    #RL to RP
Ind.list[2] <- which(Par.val==Par.mat$Gamma[1,3])   #RT to RP
Ind.list[3] <- which(Par.val==Par.mat$Omega[3,3])   #RT^2 to RP
Ind.list[4] <- which(Par.val==Par.mat$Zeta[1,1])    #RL^2 to RP
Ind.list[5] <- which(Par.val==Par.mat$Pi[3,1])      #RL*RT to RP
Ind.list[6] <- which(Par.val==Par.mat$Gamma[2,1])   #GC to RL
Ind.list[7] <- which(Par.val==Par.mat$Gamma[2,2])   #EU to RL
Ind.list[8] <- which(Par.val==Par.mat$Gamma[2,3])   #RT to RL

cbind(Par.val[Ind.list],SD.val[Ind.list],Par.val[Ind.list]/SD.val[Ind.list])

Scales <- c("RL to RP", "RT to RP","RL x RT to RP","RT x RT to RP", "RL x RL to RP","GC to RL","EU to RL","RT to RL")

cbind(Par.val[Ind.list],SD.val[Ind.list],Par.val[Ind.list]/SD.val[Ind.list])
T_val <- Par.val[Ind.list]/SD.val[Ind.list]

P_val <- pnorm((1-abs(T_val))*2)

DF <- data.frame(Scales=Scales,Estimate=Par.val[Ind.list],SD=SD.val[Ind.list],P_val)

library(xtable)
xtable(DF,digits=3)


###For standardized estimates
xi_sim <- rmvnorm(1000,mean=c(0,0,0),sigma=Full.Est.5p$par.mat$Phi)
zeta1 <- rnorm(1000,sd=sqrt(Full.Est.5p$par.mat$Psi[1,1]))
zeta2 <- rnorm(1000,sd=sqrt(Full.Est.5p$par.mat$Psi[2,2]))
eta2 <- xi_sim%*%Full.Est.5p$par.mat$Gamma[2,] + zeta1
eta1 <- as.numeric(Full.Est.5p$par.mat$Bmat[1,2])*eta2 + xi_sim%*%Full.Est.5p$par.mat$Gamma[1,] + xi_sim[,3]*(diag(rep(Full.Est.5p$par.mat$Omega[3,3],1000))%*%xi_sim[,3]) + (xi_sim[,3]*eta2)*Full.Est.5p$par.mat$Pi[3,1] + (eta2*eta2)*as.numeric(Full.Est.5p$par.mat$Zeta) + zeta2

sd_eta1 <- sd(eta1)
sd_eta2 <- sd(eta2)

Ind.list.lin <- Ind.list[c(1,2,6,7,8)]
Par.val[Ind.list.lin]
SD.val[Ind.list.lin]

Par.val[Ind.list.lin[1]]

######################
Variablenames <- c("Goala congruence","Environmental uncertainty","Relationship trust","Relationship performance","Relationship learning")
Abbreviations <- c("GC","EU","RT","RP","RL")
Questions <- c("Q1,Q2,Q3","Q39,Q40,Q41","Q14,Q15,Q16","Q44,Q45,Q46","Q22,Q25,Q33")

xtable(cbind(Variablenames,Abbreviations,Questions))

##Try to plot

B12 <- Full.Est.5p$par.mat$Bmat[1,2]
Gamma13 <- Full.Est.5p$par.mat$Gamma[1,3]
Omega33 <- Full.Est.5p$par.mat$Omega[3,3]
Pi31 <- Full.Est.5p$par.mat$Pi[3,1]
Zeta <- as.numeric(Full.Est.5p$par.mat$Zeta)

#xi is RT and eta is RL
xi_lim <- c(-2,2)
eta_lim <- c(-2,2)
dxi <- 0.2
deta <- 0.1
xi_vec <- seq(xi_lim[1],xi_lim[2],by=dxi)
eta_vec <- seq(eta_lim[1],eta_lim[2],by=deta)
nxi <- length(xi_vec)
neta <- length(eta_vec)
Eetaxi <- c()

m <- 1
for(i in 1:nxi){
  for(j in 1:neta){
    Eetaxi[m] <- B12*eta_vec[j] + Gamma13*xi_vec[i] + Omega33*xi_vec[i]^2 + Pi31*xi_vec[i]*eta_vec[j] + Zeta*eta_vec[j]^2
    m <- m + 1
  }
}

etaxi <- expand.grid(eta_vec,xi_vec)

DF_QSEM <- data.frame(RT=etaxi[,2],RL=etaxi[,1],Eetaxi=Eetaxi)


library(ggplot2)
GGP_QSEM <- ggplot(DF_QSEM,aes(x=RL,y=Eetaxi,group=RT,color=RT)) + 
  geom_line() +
  theme_minimal() +
  xlab("RL") + ylab("E(RP)") +
  xlim(xi_lim) + ylim(eta_lim) +
  ggtitle("QSEM")

GGP_QSEM

















