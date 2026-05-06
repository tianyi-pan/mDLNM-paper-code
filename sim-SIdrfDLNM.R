## libraries ##
library(mgcv)
library(parallel)
library(mDLNM) 
library(dlnm) ; library(mgcv) ; library(splines) ; library(tsModel)


Nt.list <- c(1000, 2000)
fsurface.type.list <- c("usefplane", "useftemp", "usefcomplex")
R <- 3000



para <- expand.grid(Nt = Nt.list,
                    fsurface.type = fsurface.type.list,
                    iter = 2000+(1:R))

para_run_list <- as.list(data.frame(t(para))) # convert matrix to list by row


run_lst <- function(lst) {
  tryCatch(
    expr = {
      
      i <- as.numeric(lst[3])
      
      set.seed(as.numeric(i))
      
      maxL <- 14
      theta <- 8
      Nt <- as.numeric(lst[1])
      fsurface.type <- lst[2]
      
      cat("start: ", lst, "\n")
      
      gt <- function(x) sin(x/150)
      
      index.weight.ture.uncon <- c(1, 0.5, 0.3)
      index.weight.ture <- index.weight.ture.uncon / sqrt(sum(index.weight.ture.uncon^2))
      
      
      ttmp <- 1:(maxL+Nt)
      ttmp <- ttmp[-(1:maxL)]
      meangt <- mean(gt(ttmp))
      otherterm <- data.frame(trend = gt(ttmp) - meangt,
                              intercept = 0)
      
      
      t <- 1:(Nt + maxL)
      x1 <- AirPollution.Waterloo$PM25[t]
      x1.std <- (x1-mean(x1))/sd(x1)
      x2 <- AirPollution.Waterloo$O3[t]
      x2.std <- (x2-mean(x2))/sd(x2)
      x3 <- AirPollution.Waterloo$NO2[t]
      x3.std <- (x3-mean(x3))/sd(x3)
      
      x.index <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3.std
      
      x.index.min <- min(x.index)
      x.index.max <- max(x.index)
      
      Q.index <- Lag(x.index,0:maxL)
      
      
      #### functions from "A penalized framework for distributed lag non-linear models"
      #   Biometrics
      #   Antonio Gasparrini, Fabian Scheipl, Ben Amstrong, and Michael G. Kenward
      # #####
      ## NOTE: in the original paper, data is from 0 to 10. we replace 5 by x.index.mid
      x.index.mid <- (x.index.min + x.index.max)/2
      # BASIC FUNCTIONS TO SIMULATE UNIDIMENSIONAL SHAPES
      ## NOTE: below are original function for x in [0,10]. We adjust them for x.inde
      # flin <- function(x) 0.1*x
      # fflex <- function(x) {
      #   coef <- c(0.2118881,0.1406585,-0.0982663,0.0153671,-0.0006265)
      #   as.numeric(outer(x,0:4,'^')%*%coef)
      # }
      # fdnorm <- function(x) (dnorm(x,1.5,2)+1.5*dnorm(x,7.5,1))
      flin <- function(x) {
        x <- (x-x.index.min)/(x.index.max - x.index.min)*10
        return(0.1*x)
      }
      fflex <- function(x) {
        x <- (x-x.index.min)/(x.index.max - x.index.min)*10
        coef <- c(0.2118881,0.1406585,-0.0982663,0.0153671,-0.0006265)
        return(as.numeric(outer(x,0:4,'^')%*%coef))
      }
      fdnorm <- function(x){
        x <- (x-x.index.min)/(x.index.max - x.index.min)*10
        return((dnorm(x,1.5,2)+1.5*dnorm(x,7.5,1)))
      }
      
      ## NOTE: below are original function for max lag 40. We adjust them for max lag 14
      # wconst <- function(lag) lag-lag+0.20
      # wdecay <- function(lag) exp(-lag/2)
      # wpeak1 <- function(lag) 12*dnorm(lag,8,5)
      # wpeak2 <- function(lag) 15*dnorm(lag,8,10)
      # wdnorm <- function(lag) 5*(dnorm(lag,4,6)+dnorm(lag,25,4))
      wconst <- function(lag) lag-lag+0.20
      wdecay <- function(lag) exp(-lag/2)
      wpeak1 <- function(lag) 3*dnorm(lag,8/3,5/3)
      wpeak2 <- function(lag) 5*dnorm(lag,8/3,10/3)
      wdnorm <- function(lag) 5/3*(dnorm(lag,4/3,6/3)+dnorm(lag,25/3,4/3))
      
      # FUNCTIONS TO SIMULATE THE BI-DIMENSIONAL EXPOSURE-LAG-RESPONSE
      ## we change the scale of the function since max lag is 14 and range of x is smaller. 
      ## but the shapes are the same
      ftemp <- function(x,lag) 1/15 + 3*(fflex(x)-fflex(x.index.mid)) * 
        ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdecay(lag),wpeak1(lag)))
      fplane <- function(x,lag) 2/15 + 4*(flin(x)-flin(2 /10 * (x.index.max - x.index.min) + x.index.min)) * wconst(lag)
      fcomplex <- function(x,lag) 6*(fdnorm(x)-fdnorm(x.index.mid)) * 
        ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdnorm(lag),wpeak2(lag)))
      ### END functions
      
      
      
      switch (fsurface.type, 
              usefplane = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fplane)
              },
              useftemp = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,ftemp)          
              },
              usefcomplex = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fcomplex)      
              }
      )
      
      
      eta.true <- cumeff[-(1:maxL)] + gt(ttmp) - meangt
      eta_E.true <- cumeff[-(1:maxL)]
      eta_other.true <- gt(ttmp) - meangt
      y.true <- sapply(eta.true, function(eta.) rnbinom(n = 1, size = theta, mu = exp(eta.)))
      
      
      
      dat.indexCRFDLNM <- data.frame(x1 = x1,
                                     x1.std = x1.std,
                                     x2 = x2,
                                     x2.std = x2.std,
                                     x3 = x3,
                                     x3.std = x3.std,
                                     t = t,
                                     y = c(rep(0,maxL), y.true))
      
      
      
      ### fit models ############################################################
      

      #### 1. DRF-DLNM with known index ######################
      
      cb <- crossbasis(Q.index[,1],lag=c(0,14),argvar=list(fun='ps',df=19),
                       arglag=list(fun='ps'))
      cbgamPen <- cbPen(cb)
      
      mod.DRFDLNM <- gam(y~cb + s(t, bs = "bs", k = 20),
                        data = dat.indexCRFDLNM,
                        family=nb(),
                        paraPen=list(cb=cbgamPen),method='REML')
      
      summ.DRFDLNM <- crosspred(cb,mod.DRFDLNM,from=min(x.index, na.rm = TRUE),
                                to=max(x.index, na.rm = TRUE),
                                by = (max(x.index, na.rm = TRUE) - min(x.index, na.rm = TRUE))/500,
                                bylag=1, cen = 2)
      
      #### 2. Single Index DRF-DLNM ######################
      start <- Sys.time()
      
      mod.sidDLNM <- SIdrfDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                            smooth = ~ s(t, bs = "bs", k = 20),
                            dat = dat.indexCRFDLNM,
                            maxL = 14,
                            kE = 20,
                            kw = 10,
                            verbose = FALSE,
                            eta = TRUE)
  

      
      
      time.indexDRFDLNM <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      
      
      
      switch (fsurface.type, 
              useftemp = {
                true.function <- list(surface = function(E,l) ftemp(E, l))
              }, 
              usefplane = {
                true.function <- list(surface = function(E,l) fplane(E, l))
              },
              usefcomplex = {
                true.function <- list(surface = function(E,l) fcomplex(E, l))
              }
      )
      
      
      true.function$smooth <- function(x,var){
        if(var == "t") gt(x) - meangt
      }
      summ.sidDLNM <- summary(mod.sidDLNM, 
                              cen = 2,
                              E.eval = summ.DRFDLNM$predvar,
                              plot = FALSE, true.function = true.function)
      
      
      
      
      
      index.sidDLNM <- mod.sidDLNM$index
      AIC.sidDLNM <- mod.sidDLNM$AIC$AIC
      index.sidDLNM$true <- index.weight.ture
      
      sidDLNM.eta_E.est <- mod.sidDLNM$eta_E$est
      sidDLNM.eta_E.ul <- mod.sidDLNM$eta_E$ul
      sidDLNM.eta_E.ll <- mod.sidDLNM$eta_E$ll
      
      sidDLNM.surface <- summ.sidDLNM$est$surface
      sidDLNM.surface <- dplyr::filter(sidDLNM.surface, !E %in% c(summ.sidDLNM$data$Q1, summ.sidDLNM$data$Q3))
      
      
      
      #### RETURN ###########
      out = list(para = c(lst),
                 sidDLNM = list(eta = list(est = sidDLNM.eta_E.est,
                                           ll = sidDLNM.eta_E.ll,
                                           ul = sidDLNM.eta_E.ul,
                                           eta_E.true = eta_E.true),
                                index = index.sidDLNM,
                                surface = sidDLNM.surface,
                                gt = summ.sidDLNM$est$smooth,
                                opt = mod.sidDLNM$opt,
                                convergence = mod.sidDLNM$opt$convergence,
                                opttime = mod.sidDLNM$opttime),
                 DRFDLNM = summ.DRFDLNM
      )
      cat("finish: ", lst, "\n")
      return(out)
    },
    error = function(e){
      cat("error in ", lst, ".\n")
      warning(e)
    }
  )
}


## set paths
resultpath <- "results"
if (!dir.exists(resultpath)) dir.create(resultpath, recursive = TRUE)


options(mc.cores = 50)


## run the simulation
len <- length(para_run_list)
para_run_list1 <- para_run_list[0+(1:(len/8))]
para_run_list2 <- para_run_list[(1*len/8)+(1:(len/8))]
para_run_list3 <- para_run_list[(2*len/8)+(1:(len/8))]
para_run_list4 <- para_run_list[(3*len/8)+(1:(len/8))]
para_run_list5 <- para_run_list[(4*len/8)+(1:(len/8))]
para_run_list6 <- para_run_list[(5*len/8)+(1:(len/8))]
para_run_list7 <- para_run_list[(6*len/8)+(1:(len/8))]
para_run_list8 <- para_run_list[(7*len/8)+(1:(len/8))]



simresults1 <- mclapply(para_run_list1, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIdrfDLNM-results-1.RData"))
rm(simresults1)

simresults2 <- mclapply(para_run_list2, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIdrfDLNM-results-2.RData"))
rm(simresults2)

simresults3 <- mclapply(para_run_list3, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIdrfDLNM-results-3.RData"))
rm(simresults3)

simresults4 <- mclapply(para_run_list4, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIdrfDLNM-results-4.RData"))
rm(simresults4)

simresults5 <- mclapply(para_run_list5, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIdrfDLNM-results-5.RData"))
rm(simresults5)

simresults6 <- mclapply(para_run_list6, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIdrfDLNM-results-6.RData"))
rm(simresults6)

simresults7 <- mclapply(para_run_list7, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIdrfDLNM-results-7.RData"))
rm(simresults7)

simresults8 <- mclapply(para_run_list8, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIdrfDLNM-results-8.RData"))
rm(simresults8)

cat("DONE!!!")