#' Predict results for new exposure data for BKMR-DLM
#'
#' @param object An object of class bkmrdlm.
#' @param Xnew A new set of exposure data to predict at
#'
#' @return a dataframe containing predicted values.
#' @export
#'

## code from https://projecteuclid.org/journals/supplementalcontent/10.1214/21-AOAS1533/aoas1533suppb.zip
### I made the following edits: 
## 1. uncomment line 31 for scaling the new exposure data. 
## 2. change Xthetastar_new[,l] <- Xnew[[l]] %*% weights[[m]][s,] to Xthetastar_new[,l] <- Xnew[[l]] %*% weights[[l]][s,] in line 69
predictXnew <- function(object,Xnew){
  
  # setup
  M <- length(object$x)
  n <- length(object$y)
  n_new <- nrow(Xnew[[1]])
  n_iter <- nrow(object$beta)
  
  
  # rescale to divide by number of data times and rho
  # this is theta_star
  
  weights <- list()
  for(m in 1:M){
    weights[[m]] <- object$theta[[m]] %*% t(object$basis[[m]]$psi) / sqrt(nrow(object$basis[[m]]$psi)) /sqrt(object$rho[,m])
    Xnew[[m]] <- (Xnew[[m]]-object$xscale$mean[m])/object$xscale$sd[m]
  }
  
  Xthetastar <- matrix(NA,n,M)
  Xthetastar_new <- matrix(NA,n_new,M)
  I_tau2_Kold <- matrix(NA,n,n)
  h_all <- matrix(0,n_iter,n_new)
  for(s in 1:n_iter){
    
    # if(s%%100 == 0){message(s)}
    
    # resid
    r <- (object$y-object$z%*%object$beta[s,]) 
    
    # weighted exposures for data used to fit the model
    for(m in 1:M){
      Xthetastar[,m] <- object$x[[m]] %*% weights[[m]][s,]
    }
    
    # kernel for old data
    I_tau2_Kold <- matrix(NA,n,n)
    if(is.null(object$call$gaussian) || object$call$gaussian){
      for(i in 1:n){
        # I_tau2_Kold[i,] <- object$tau2[s]*exp(-rowSums(t(t(Xthetastar)-Xthetastar[i,]))^2)
        I_tau2_Kold[i,] <- object$tau2[s]*exp(-rowSums(t(t(Xthetastar)-Xthetastar[i,])^2))
      }
    }else{
      for(i in 1:n){
        I_tau2_Kold[i,] <- object$tau2[s]*(1+ Xthetastar%*%Xthetastar[i,] )^2
      }
    }
    
    # add I to Kernel and invert this is (I-tau^2*K_old)^{-1}
    diag(I_tau2_Kold) <- diag(I_tau2_Kold) +1
    I_tau2_Kold_inv <- chol2inv(chol(I_tau2_Kold))
    
    
    # Xthetastar_new has all exposures at the median level.
    for(l in 1:M){
      # Xthetastar_new[,l] <- Xnew[[l]] %*% weights[[m]][s,]
      Xthetastar_new[,l] <- Xnew[[l]] %*% weights[[l]][s,]
    }
    
    # kernels for new data and covariatnce kernel
    tau2_Koldnew <- matrix(NA,n_new,n)
    tau2_Knew <- matrix(NA,n_new,n_new)
    if(is.null(object$call$gaussian) || object$call$gaussian){
      for(i in 1:n_new){
        # tau2_Knew[i,] <- object$tau2[s]*exp(-rowSums(t(t(Xthetastar_new)-Xthetastar_new[i,]))^2)
        # tau2_Koldnew[i,] <- object$tau2[s]*exp(-rowSums(t(t(Xthetastar)-Xthetastar_new[i,]))^2)
        tau2_Knew[i,] <- object$tau2[s]*exp(-rowSums(t(t(Xthetastar_new)-Xthetastar_new[i,])^2))
        tau2_Koldnew[i,] <- object$tau2[s]*exp(-rowSums(t(t(Xthetastar)-Xthetastar_new[i,])^2))
      }
    }else{
      for(i in 1:n_new){
        tau2_Knew[i,] <- object$tau2[s]*(1+Xthetastar_new%*%Xthetastar_new[i,])^2
        tau2_Koldnew[i,] <- object$tau2[s]*(1+Xthetastar%*%Xthetastar_new[i,])^2
      }
    }
    
    
    
    # predict
    temp <- tau2_Koldnew%*%I_tau2_Kold_inv
    h_all[s,] <- drop(temp %*% r)
  }  # end S loop
  
  
  return(h_all)
  
}
