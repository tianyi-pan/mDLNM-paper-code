## libraries ##
library(mgcv)
library(mDLNM)
library(parallel)
library(tsModel)

c <- -0.1 # decrease all three raw exposures by 10 percent

Nt.list <- c(1000, 2000)
fsurface.type.list <- c("usefplanesmall", "useftemp", "usefcomplexlarge")



R <- 5000

para <- expand.grid(Nt = Nt.list,
                    fsurface.type = fsurface.type.list,
                    iter = 1:R)

para_run_list <- as.list(data.frame(t(para))) # convert matrix to list by row


## C3. data from indexCRFDLNM #########
### C3.1 generate data #########################################################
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

      ## Reduce raw exposures, using the original means and standard deviations.
      x1c <- x1 * (1 + c)
      x2c <- x2 * (1 + c)
      x3c <- x3 * (1 + c)
      x1c.std <- (x1c - mean(x1)) / sd(x1)
      x2c.std <- (x2c - mean(x2)) / sd(x2)
      x3c.std <- (x3c - mean(x3)) / sd(x3)
      x.index.c <- index.weight.ture[1] * x1c.std +
                   index.weight.ture[2] * x2c.std +
                   index.weight.ture[3] * x3c.std
      Q.index.c <- Lag(x.index.c,0:maxL)
      ## Keep x.index.min, x.index.max and x.index.mid from the observed exposures.
      
      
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
      
      #### functions from "A penalized framework for distributed lag non-linear models"
      #   Biometrics
      #   Antonio Gasparrini, Fabian Scheipl, Ben Amstrong, and Michael G. Kenward
      # #####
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
      fplane <- function(x,lag) 1.5/15 + 6*(flin(x)-flin(2 /10 * (x.index.max - x.index.min) + x.index.min)) * wconst(lag)
      # original: (flin(x)-flin(2)) for x in [0,10]
      # ( (2 /10 * (x.index.max - x.index.min) + x.index.min) -x.index.min)/(x.index.max - x.index.min)*10 == 2
      ftemp <- function(x,lag) 1/15 + 3*(fflex(x)-fflex(x.index.mid)) * 
        ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdecay(lag),wpeak1(lag)))
      fcomplex <- function(x,lag) 1/30 + 5*(fdnorm(x)-fdnorm(x.index.mid)) * 
        ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdnorm(lag),wpeak2(lag)))

      fplanesmall <- function(x,lag) 2/15 + 4*(flin(x)-flin(2 /10 * (x.index.max - x.index.min) + x.index.min)) * wconst(lag)
      fcomplexlarge <- function(x,lag) 6*(fdnorm(x)-fdnorm(x.index.mid)) * 
        ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdnorm(lag),wpeak2(lag)))
      
      fcomplexlargelarge <- function(x,lag) 7*(fdnorm(x)-fdnorm(x.index.mid)) * 
        ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdnorm(lag),wpeak2(lag)))
      
      fplanelarge <- function(x,lag) 1/15 + 8*(flin(x)-flin(2 /10 * (x.index.max - x.index.min) + x.index.min)) * wconst(lag)
      fcomplexsmall <- function(x,lag) 1/20 + 4*(fdnorm(x)-fdnorm(x.index.mid)) * 
        ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdnorm(lag),wpeak2(lag)))
      ### END functions
      
      
      
      switch (fsurface.type, 
              usefplane = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fplane)
                cumeff.c <- apply(Q.index.c,1,fcumeff,0:maxL,fplane)
              },
              usefplanesmall = {
                ## GOOD than other fplane
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fplanesmall)
                cumeff.c <- apply(Q.index.c,1,fcumeff,0:maxL,fplanesmall)
              },
              usefplanelarge = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fplanelarge)
                cumeff.c <- apply(Q.index.c,1,fcumeff,0:maxL,fplanelarge)
              },
              useftemp = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,ftemp)          
                cumeff.c <- apply(Q.index.c,1,fcumeff,0:maxL,ftemp)
              }, 
              usefcomplex = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fcomplex)      
                cumeff.c <- apply(Q.index.c,1,fcumeff,0:maxL,fcomplex)
              },
              usefcomplexlarge = {
                ## this is ok. But we try larger large one
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fcomplexlarge)      
                cumeff.c <- apply(Q.index.c,1,fcumeff,0:maxL,fcomplexlarge)
              },
              usefcomplexlargelarge = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fcomplexlargelarge)      
                cumeff.c <- apply(Q.index.c,1,fcumeff,0:maxL,fcomplexlargelarge)
              },
              usefcomplexsmall = {
                fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
                cumeff <- apply(Q.index,1,fcumeff,0:maxL,fcomplexsmall)      
                cumeff.c <- apply(Q.index.c,1,fcumeff,0:maxL,fcomplexsmall)
              }
      )
      
      
      eta.true <- cumeff[-(1:maxL)] + gt(ttmp) - meangt
      eta_other.true <- gt(ttmp) - meangt

      eta.true.c <- cumeff.c[-(1:maxL)] + eta_other.true
      par.true <- sum(exp(eta.true.c)) / sum(exp(eta.true))
      delta.true <- 1 - par.true

      y.true <- sapply(eta.true, function(eta.) rnbinom(n = 1, size = theta, mu = exp(eta.)))
      
      
      
      dat.indexCRFDLNM <- data.frame(x1 = x1,
                                     x1.std = x1.std,
                                     x2 = x2,
                                     x2.std = x2.std,
                                     x3 = x3,
                                     x3.std = x3.std,
                                     t = t,
                                     y = c(rep(0,maxL), y.true))
      
      
      
      dat.indexCRFDLNM.c <- dat.indexCRFDLNM
      dat.indexCRFDLNM.c$x1 <- x1c
      dat.indexCRFDLNM.c$x2 <- x2c
      dat.indexCRFDLNM.c$x3 <- x3c
      dat.indexCRFDLNM.c$x1.std <- x1c.std
      dat.indexCRFDLNM.c$x2.std <- x2c.std
      dat.indexCRFDLNM.c$x3.std <- x3c.std

      ### C3.2 fit models ############################################################

      ## Use the original time-smooth specification for all four models.
      if (Nt == 3000) {
        smooth.formula <- ~ s(t, bs = "bs", k = 30)
      } else {
        smooth.formula <- ~ s(t, bs = "bs", k = 20)
      }

      #### C3.2.1 Single-Index ACE-DLNM ###########
      mod.acmeDLNM <- SIaceDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                                         smooth = smooth.formula,
                                         dat = dat.indexCRFDLNM,
                                         maxL = 14,
                                         kw = 20,
                                         kE = 30,
                                         ifAIC = FALSE,
                                         ifNCV = FALSE,
                                         verbose = FALSE,
                                         eta = TRUE)

      eta.c.acmeDLNM <- predict(mod.acmeDLNM, dat = dat.indexCRFDLNM.c)
      R.CI <- nrow(mod.acmeDLNM$CI.sample$eta_sample_mat)
      par.sample.acmeDLNM <- sapply(seq_len(R.CI), function(ri) {
        sum(exp(eta.c.acmeDLNM$sample[ri, ])) /
          sum(exp(mod.acmeDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      par.est.acmeDLNM <- sum(exp(eta.c.acmeDLNM$eta$est)) /
                            sum(exp(mod.acmeDLNM$eta$est))
      par.ll.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.025)
      par.ul.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.975)

      delta.est.acmeDLNM <- 1 - par.est.acmeDLNM
      delta.ll.acmeDLNM <- 1 - par.ul.acmeDLNM
      delta.ul.acmeDLNM <- 1 - par.ll.acmeDLNM

      #### C3.2.2 Single-Index DRF-DLNM ###########
      mod.sidDLNM <- SIdrfDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                                         smooth = smooth.formula,
                                         dat = dat.indexCRFDLNM,
                                         maxL = 14,
                                         kw = 10,
                                         kE = 20,
                                         ifAIC = FALSE,
                                         ifNCV = FALSE,
                                         verbose = FALSE,
                                         eta = TRUE)

      eta.c.sidDLNM <- predict(mod.sidDLNM, dat = dat.indexCRFDLNM.c)
      R.CI <- nrow(mod.sidDLNM$CI.sample$eta_sample_mat)
      par.sample.sidDLNM <- sapply(seq_len(R.CI), function(ri) {
        sum(exp(eta.c.sidDLNM$sample[ri, ])) /
          sum(exp(mod.sidDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      par.est.sidDLNM <- sum(exp(eta.c.sidDLNM$eta$est)) /
                            sum(exp(mod.sidDLNM$eta$est))
      par.ll.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.025)
      par.ul.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.975)

      delta.est.sidDLNM <- 1 - par.est.sidDLNM
      delta.ll.sidDLNM <- 1 - par.ul.sidDLNM
      delta.ul.sidDLNM <- 1 - par.ll.sidDLNM

      #### C3.2.3 Additive ACE-DLNM ###########
      mod.aceDLNMadditive <- aceDLNMadditive(formula = y~sX(t, x1) + sX(t, x2) + sX(t, x3),
                                         smooth = smooth.formula,
                                         dat = dat.indexCRFDLNM,
                                         maxL = 14,
                                         kw = 10,
                                         kE = 20,
                                         ifAIC = FALSE,
                                         ifNCV = FALSE,
                                         verbose = FALSE,
                                         eta = TRUE)

      eta.c.aceDLNMadditive <- predict(mod.aceDLNMadditive, dat = dat.indexCRFDLNM.c)
      R.CI <- nrow(mod.aceDLNMadditive$CI.sample$eta_sample_mat)
      par.sample.aceDLNMadditive <- sapply(seq_len(R.CI), function(ri) {
        sum(exp(eta.c.aceDLNMadditive$sample[ri, ])) /
          sum(exp(mod.aceDLNMadditive$CI.sample$eta_sample_mat[ri, ]))
      })
      par.est.aceDLNMadditive <- sum(exp(eta.c.aceDLNMadditive$eta$est)) /
                            sum(exp(mod.aceDLNMadditive$eta$est))
      par.ll.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.025)
      par.ul.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.975)

      delta.est.aceDLNMadditive <- 1 - par.est.aceDLNMadditive
      delta.ll.aceDLNMadditive <- 1 - par.ul.aceDLNMadditive
      delta.ul.aceDLNMadditive <- 1 - par.ll.aceDLNMadditive

      #### C3.2.4 Additive DRF-DLNM ###########
      mod.drfDLNMadditive <- drfDLNMadditive(formula = y~sX(t, x1) + sX(t, x2) + sX(t, x3),
                                         smooth = smooth.formula,
                                         dat = dat.indexCRFDLNM,
                                         maxL = 14,
                                         kw = 10,
                                         kE = 10,
                                         ifAIC = FALSE,
                                         ifNCV = FALSE,
                                         verbose = FALSE,
                                         eta = TRUE)

      eta.c.drfDLNMadditive <- predict(mod.drfDLNMadditive, dat = dat.indexCRFDLNM.c)
      R.CI <- nrow(mod.drfDLNMadditive$CI.sample$eta_sample_mat)
      par.sample.drfDLNMadditive <- sapply(seq_len(R.CI), function(ri) {
        sum(exp(eta.c.drfDLNMadditive$sample[ri, ])) /
          sum(exp(mod.drfDLNMadditive$CI.sample$eta_sample_mat[ri, ]))
      })
      par.est.drfDLNMadditive <- sum(exp(eta.c.drfDLNMadditive$eta$est)) /
                            sum(exp(mod.drfDLNMadditive$eta$est))
      par.ll.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.025)
      par.ul.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.975)

      delta.est.drfDLNMadditive <- 1 - par.est.drfDLNMadditive
      delta.ll.drfDLNMadditive <- 1 - par.ul.drfDLNMadditive
      delta.ul.drfDLNMadditive <- 1 - par.ll.drfDLNMadditive

      #### RETURN: Delta(10%) only ###########
      out = list(para = c(lst),
                 delta.true = delta.true,
                 acmeDLNM = list(
                   delta = data.frame(est = delta.est.acmeDLNM,
                                      ll = delta.ll.acmeDLNM,
                                      ul = delta.ul.acmeDLNM,
                                      delta.true = delta.true)),
                 sidDLNM = list(
                   delta = data.frame(est = delta.est.sidDLNM,
                                      ll = delta.ll.sidDLNM,
                                      ul = delta.ul.sidDLNM,
                                      delta.true = delta.true)),
                 aceDLNMadditive = list(
                   delta = data.frame(est = delta.est.aceDLNMadditive,
                                      ll = delta.ll.aceDLNMadditive,
                                      ul = delta.ul.aceDLNMadditive,
                                      delta.true = delta.true)),
                 drfDLNMadditive = list(
                   delta = data.frame(est = delta.est.drfDLNMadditive,
                                      ll = delta.ll.drfDLNMadditive,
                                      ul = delta.ul.drfDLNMadditive,
                                      delta.true = delta.true))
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





options(mc.cores = 70)

simresults1 <- mclapply(para_run_list1, run_lst, mc.preschedule = FALSE)
save(simresults1, file = file.path(resultpath, "sim-SIdrfDLNM-delta-results-1.RData"))
rm(simresults1)

simresults2 <- mclapply(para_run_list2, run_lst, mc.preschedule = FALSE)
save(simresults2, file = file.path(resultpath, "sim-SIdrfDLNM-delta-results-2.RData"))
rm(simresults2)

simresults3 <- mclapply(para_run_list3, run_lst, mc.preschedule = FALSE)
save(simresults3, file = file.path(resultpath, "sim-SIdrfDLNM-delta-results-3.RData"))
rm(simresults3)

simresults4 <- mclapply(para_run_list4, run_lst, mc.preschedule = FALSE)
save(simresults4, file = file.path(resultpath, "sim-SIdrfDLNM-delta-results-4.RData"))
rm(simresults4)

simresults5 <- mclapply(para_run_list5, run_lst, mc.preschedule = FALSE)
save(simresults5, file = file.path(resultpath, "sim-SIdrfDLNM-delta-results-5.RData"))
rm(simresults5)

simresults6 <- mclapply(para_run_list6, run_lst, mc.preschedule = FALSE)
save(simresults6, file = file.path(resultpath, "sim-SIdrfDLNM-delta-results-6.RData"))
rm(simresults6)

simresults7 <- mclapply(para_run_list7, run_lst, mc.preschedule = FALSE)
save(simresults7, file = file.path(resultpath, "sim-SIdrfDLNM-delta-results-7.RData"))
rm(simresults7)

simresults8 <- mclapply(para_run_list8, run_lst, mc.preschedule = FALSE)
save(simresults8, file = file.path(resultpath, "sim-SIdrfDLNM-delta-results-8.RData"))
rm(simresults8)

cat("DONE!!!")
