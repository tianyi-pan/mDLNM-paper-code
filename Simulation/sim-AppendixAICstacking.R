## libraries ##
library(mgcv)
library(mDLNM)
library(parallel)
library(mgcv)
library(dplyr)


source("pBMA_weights.R")


reportAIC <- TRUE
ifmarginalAIC <- TRUE


c <- -0.1 # decrease 10 percent






Nt.list <- c(1000)


wltype.list <- c("type1")


a.list <- c(1)
R <- 1000

para <- expand.grid(Nt = Nt.list,
                    wltype = wltype.list,
                    ax = a.list,
                    aE = a.list,
                    iter = 1:R)





para_run_list <- as.list(data.frame(t(para)))

### C1.1 generate data #########################################################


run_lst <- function(lst) {
  tryCatch(
    expr = {
      i <- as.numeric(lst[5])
      
      set.seed(as.numeric(i))
      
      maxL <- 14
      theta <- 8
      Nt <- as.numeric(lst[1])
      wltype <- lst[2]
      
      ax <- as.numeric(lst[3])
      aE <- as.numeric(lst[4])
      
      scalex <- 1
      scaleE <- 1


      cat("start: ", lst, "\n")
      
      gt <- function(x) sin(x/150)
      index.weight.ture.uncon <- c(1,0.5,0.3)
      index.weight.ture <- index.weight.ture.uncon / sqrt(sum(index.weight.ture.uncon^2))
      # sum(index.weight.ture^2) # 1
      
      ttmp <- 1:(maxL+Nt)
      ttmp <- ttmp[-(1:maxL)]
      meangt <- mean(gt(ttmp))
      otherterm <- data.frame(trend = gt(ttmp) - meangt,
                              intercept = 0)
      
      
      maxLreal <- maxL + 1
      
      switch (wltype,
              type1 = {
                wlc <- function(l) dnorm(l, mean = 3, sd = 3.5)^2
                wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
                wl <- function(l) dnorm(l, mean = 3, sd = 3.5)/wl_de
              },
              type2 = {
                wlc <- function(l) (1/(1+exp(l-8)))^2
                wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
                wl <- function(l) 1/(1+exp(l-8))/wl_de
              },
              type3 = {
                wlc <- function(l) (1/(1+exp(l-1)))^2
                wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
                wl <- function(l) 1/(1+exp(l-1))/wl_de
              },
              type4 = {
                wlc <- function(l) (1/(1+exp(l-4)))^2
                wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
                wl <- function(l) 1/(1+exp(l-4))/wl_de
              },
              type5 = {
                wlc <- function(l) (1/(1+exp(0.3*l)))^2
                wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
                wl <- function(l) 1/(1+exp(0.3*l))/wl_de
              }
              
      )
      
      
      wl.discrete <- sapply((0:maxL)+0.5, wl)
      
      
      
      
      
      t <- 1:(Nt + maxL)
      x1 <- AirPollution.Waterloo$PM25[t]
      x1.std <- (x1-mean(x1))/sd(x1)
      x2 <- AirPollution.Waterloo$O3[t]
      x2.std <- (x2-mean(x2))/sd(x2)
      x3 <- AirPollution.Waterloo$NO2[t]
      x3.std <- (x3-mean(x3))/sd(x3)
      
      x.index <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3.std
      
      x1c <- x1 * (1 + c)
      x1c.std <- (x1c-mean(x1))/sd(x1)
      x2c <- x2 * (1 + c)
      x2c.std <- (x2c-mean(x2))/sd(x2)
      x3c <- x3 * (1 + c)
      x3c.std <- (x3c-mean(x3))/sd(x3)
      
      ## overall
      x.index.c <- index.weight.ture[1] * x1c.std + index.weight.ture[2]* x2c.std + index.weight.ture[3] * x3c.std
      
      ## single
      x.index.c1 <- index.weight.ture[1] * x1c.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3.std
      x.index.c2 <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2c.std + index.weight.ture[3] * x3.std
      x.index.c3 <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3c.std
      
      
      ## fE(\sum w fx(x.index)), where E = \sum w fx(x.index)
      xmax <- max(max(x.index, na.rm = TRUE), max(x.index.c, na.rm = TRUE))
      xmin <- min(min(x.index, na.rm = TRUE), min(x.index.c, na.rm = TRUE))
      ## association function. parameter "ax" controls the roughness of the function
      xmed <- (xmin + xmax)/2
      
      fx <- function(x) 0.6 * x + ax*0.024*(x-xmin)*(x-xmed)*(x-xmax)
      
      
      
      
      E.true <- sapply((1:Nt)+maxL, function(s)
        sum(fx(x.index[s-c(0:maxL)]) * wl.discrete)
      )
      
      E.true.c <- sapply((1:Nt)+maxL, function(s)
        sum(fx(x.index.c[s-c(0:maxL)]) * wl.discrete)
      )
      E.true.c1 <- sapply((1:Nt)+maxL, function(s)
        sum(fx(x.index.c1[s-c(0:maxL)]) * wl.discrete)
      )
      E.true.c2 <- sapply((1:Nt)+maxL, function(s)
        sum(fx(x.index.c2[s-c(0:maxL)]) * wl.discrete)
      )
      E.true.c3 <- sapply((1:Nt)+maxL, function(s)
        sum(fx(x.index.c3[s-c(0:maxL)]) * wl.discrete)
      )
      
      Emax <- max(max(E.true, na.rm = TRUE), max(E.true.c, na.rm = TRUE))
      Emin <- min(min(E.true, na.rm = TRUE), min(E.true.c, na.rm = TRUE))
      Emed <- (Emin + Emax)/2
      
      ## association function. parameter "aE" controls the roughness of the function
      ## after fixing scaleE, we can fix the Emax, Emin, and Emed
      
      fE <- function(x) 0.8 * x + aE*0.06*(x-Emin)*(x-Emed)*(x-Emax)

      # fE <- function(x) 0.6 * x + aE * 1.5 * sin(pi*((x-Emin)/(Emax - Emin))^(1))
      
      
      
      ## fE(\sum w fx(x.index)), where E = \sum w fx(x.index)
      eta_E.true <- fE(E.true) - min(fE(E.true))
      eta_other.true <- gt(ttmp) - meangt
      eta.true <- eta_E.true + eta_other.true
      
      eta_E.true.c.uncentered <- fE(E.true.c)
      eta.true.c <- fE(E.true.c) - min(fE(E.true)) + eta_other.true
      eta.true.c1 <- fE(E.true.c1) - min(fE(E.true)) + eta_other.true
      eta.true.c2 <- fE(E.true.c2) - min(fE(E.true)) + eta_other.true
      eta.true.c3 <- fE(E.true.c3) - min(fE(E.true)) + eta_other.true
      
      # range(eta.true)
      # quantile(eta.true)
      y.true <- sapply(eta.true, function(eta.) rnbinom(n = 1, size = theta, mu = exp(eta.)))
      # quantile(y.true)
      # mean(y.true)
      
      
      dat.fit <- data.frame(x1 = x1,
                            x1.std = x1.std,
                            x2 = x2,
                            x2.std = x2.std,
                            x3 = x3,
                            x3.std = x3.std,
                            t = t,
                            y = c(rep(0,maxL), y.true))
      
      
      par.true <- sum(exp(eta.true.c)) / sum(exp(eta.true))
      
      par.true.c1 <- sum(exp(eta.true.c1)) / sum(exp(eta.true))
      par.true.c2 <- sum(exp(eta.true.c2)) / sum(exp(eta.true))
      par.true.c3 <- sum(exp(eta.true.c3)) / sum(exp(eta.true))
      
      
      ### fit models ############################################################
      
      dat.fit.c <- data.frame(x1 = x1c,
                              x1.std = x1c.std,
                              x2 = x2c,
                              x2.std = x2c.std,
                              x3 = x3c,
                              x3.std = x3c.std,
                              t = t,
                              y = c(rep(0,maxL), y.true))
      dat.fit.c1 <- data.frame(x1 = x1c,
                               x1.std = x1c.std,
                               x2 = x2,
                               x2.std = x2.std,
                               x3 = x3,
                               x3.std = x3.std,
                               t = t,
                               y = c(rep(0,maxL), y.true))
      dat.fit.c2 <- data.frame(x1 = x1,
                               x1.std = x1.std,
                               x2 = x2c,
                               x2.std = x2c.std,
                               x3 = x3,
                               x3.std = x3.std,
                               t = t,
                               y = c(rep(0,maxL), y.true))
      dat.fit.c3 <- data.frame(x1 = x1,
                               x1.std = x1.std,
                               x2 = x2,
                               x2.std = x2.std,
                               x3 = x3c,
                               x3.std = x3c.std,
                               t = t,
                               y = c(rep(0,maxL), y.true))
      #### 1. ACME-DLNM ###########
      
      # load("test.RData")
      start <- Sys.time()
      ## note: if passing x1, x2, x3, the function will detect and standardize them.
      mod.acmeDLNM <- SIaceDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                               smooth = ~ s(t, bs = "bs", k = 20),
                               dat = dat.fit,
                               maxL = 14,
                               kw = 20,
                               kE = 30,
                               ifAIC = reportAIC,
                               marginalAIC = ifmarginalAIC,
                               ifNCV = TRUE,
                               kNCV = 0,
                               verbose = FALSE,
                               eta = TRUE)
      
      
      
      time.acmeDLNM <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      
      eta.c.acmeDLNM <- predict(mod.acmeDLNM, dat = dat.fit.c)
      eta.c1.acmeDLNM <- predict(mod.acmeDLNM, dat = dat.fit.c1)
      eta.c2.acmeDLNM <- predict(mod.acmeDLNM, dat = dat.fit.c2)
      eta.c3.acmeDLNM <- predict(mod.acmeDLNM, dat = dat.fit.c3)
      
      
      
      R.CI <- nrow(mod.acmeDLNM$CI.sample[[1]])
      
      par.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c.acmeDLNM$sample[ri, ])) / sum(exp(mod.acmeDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      par.c1.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c1.acmeDLNM$sample[ri, ])) / sum(exp(mod.acmeDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      par.c2.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c2.acmeDLNM$sample[ri, ])) / sum(exp(mod.acmeDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      par.c3.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c3.acmeDLNM$sample[ri, ])) / sum(exp(mod.acmeDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      
      par.est.acmeDLNM <- sum(exp(eta.c.acmeDLNM$eta$est)) / sum(exp(mod.acmeDLNM$eta$est))
      par.ll.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.025)
      par.ul.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.975)
      
      par.c1.est.acmeDLNM <- sum(exp(eta.c1.acmeDLNM$eta$est)) / sum(exp(mod.acmeDLNM$eta$est))
      par.c1.ll.acmeDLNM <- quantile(par.c1.sample.acmeDLNM, probs = 0.025)
      par.c1.ul.acmeDLNM <- quantile(par.c1.sample.acmeDLNM, probs = 0.975)
      par.c2.est.acmeDLNM <- sum(exp(eta.c2.acmeDLNM$eta$est)) / sum(exp(mod.acmeDLNM$eta$est))
      par.c2.ll.acmeDLNM <- quantile(par.c2.sample.acmeDLNM, probs = 0.025)
      par.c2.ul.acmeDLNM <- quantile(par.c2.sample.acmeDLNM, probs = 0.975)
      par.c3.est.acmeDLNM <- sum(exp(eta.c3.acmeDLNM$eta$est)) / sum(exp(mod.acmeDLNM$eta$est))
      par.c3.ll.acmeDLNM <- quantile(par.c3.sample.acmeDLNM, probs = 0.025)
      par.c3.ul.acmeDLNM <- quantile(par.c3.sample.acmeDLNM, probs = 0.975)
      
      AIC.acmeDLNM <- mod.acmeDLNM$AIC
      
      #### 2. Index CRF-DLNM ######################
      start <- Sys.time()
      
      mod.sidDLNM <- SIdrfDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                             smooth = ~ s(t, bs = "bs", k = 20),
                             dat = dat.fit,
                             maxL = 14,
                             kw = 10,
                             kE = 20,
                             ifAIC = reportAIC,
                             marginalAIC = ifmarginalAIC,
                             ifNCV = TRUE,
                             kNCV = 0,
                             verbose = FALSE,
                             eta = TRUE)
      
      time.sidDLNM <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      
      
      
      eta.c.sidDLNM <- predict(mod.sidDLNM, dat = dat.fit.c)
      eta.c1.sidDLNM <- predict(mod.sidDLNM, dat = dat.fit.c1)
      eta.c2.sidDLNM <- predict(mod.sidDLNM, dat = dat.fit.c2)
      eta.c3.sidDLNM <- predict(mod.sidDLNM, dat = dat.fit.c3)
      
      R.CI <- nrow(mod.sidDLNM$CI.sample[[1]])
      par.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c.sidDLNM$sample[ri, ])) / sum(exp(mod.sidDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      par.c1.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c1.sidDLNM$sample[ri, ])) / sum(exp(mod.sidDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      par.c2.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c2.sidDLNM$sample[ri, ])) / sum(exp(mod.sidDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      par.c3.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c3.sidDLNM$sample[ri, ])) / sum(exp(mod.sidDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      
      
      
      par.est.sidDLNM <- sum(exp(eta.c.sidDLNM$eta$est)) / sum(exp(mod.sidDLNM$eta$est))
      par.ll.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.025)
      par.ul.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.975)
      
      par.c1.est.sidDLNM <- sum(exp(eta.c1.sidDLNM$eta$est)) / sum(exp(mod.sidDLNM$eta$est))
      par.c1.ll.sidDLNM <- quantile(par.c1.sample.sidDLNM, probs = 0.025)
      par.c1.ul.sidDLNM <- quantile(par.c1.sample.sidDLNM, probs = 0.975)
      par.c2.est.sidDLNM <- sum(exp(eta.c2.sidDLNM$eta$est)) / sum(exp(mod.sidDLNM$eta$est))
      par.c2.ll.sidDLNM <- quantile(par.c2.sample.sidDLNM, probs = 0.025)
      par.c2.ul.sidDLNM <- quantile(par.c2.sample.sidDLNM, probs = 0.975)
      par.c3.est.sidDLNM <- sum(exp(eta.c3.sidDLNM$eta$est)) / sum(exp(mod.sidDLNM$eta$est))
      par.c3.ll.sidDLNM <- quantile(par.c3.sample.sidDLNM, probs = 0.025)
      par.c3.ul.sidDLNM <- quantile(par.c3.sample.sidDLNM, probs = 0.975)
      
      
      AIC.sidDLNM <- mod.sidDLNM$AIC
      
      p1 <- mod.acmeDLNM$NCVresults$Pnei
      p2 <- mod.sidDLNM$NCVresults$Pnei
      weights <- pBMA_weights(p1, p2)
      

      #### 3. Super Learner and AIC averaging ######################
      mod.list <- list(acmeDLNM = mod.acmeDLNM,
                       sidDLNM = mod.sidDLNM)
      SL.results <- list()
      AIC.results <- list()
      

      SL.data <- lapply(mod.list, SLdata, dat.c = dat.fit.c, nthreads = 1)
      AIC.data <- lapply(mod.list, AICdata, dat.c = dat.fit.c, nthreads = 1)

      ## Leave-one-out Super Learner
      SL.results$par <- SuperLearner(
        SL.data,
        CI = 0.95,
        K = NULL,
        nthreads = 1
      )

      ## 10-fold Super Learner
      SL.results$par.10fold <- SuperLearner(
        SL.data,
        CI = 0.95,
        K = 10,
        seed = 123,
        nthreads = 1
      )

      ## AIC averaging
      AIC.results$par <- lapply(
        AICaverage(AIC.data, CI = 0.95)[c("AIC_conventional", "AIC_cAIC")],
        "[", c("estimate", "ci", "ci.conventional", "weights")
      )


      #### RETURN ###########
      out = list(para = c(lst),
                 eta.true = eta.true,
                 eta.true.c = eta.true.c,
                 eta.true.c1 = eta.true.c1,
                 eta.true.c2 = eta.true.c2,
                 eta.true.c3 = eta.true.c3,
                 weights = weights, 
                 SL = SL.results,
                 AIC = AIC.results,
                 acmeDLNM = list(par.sample.acmeDLNM = par.sample.acmeDLNM,
                                 par.c1.sample.acmeDLNM = par.c1.sample.acmeDLNM,
                                 par.c2.sample.acmeDLNM = par.c2.sample.acmeDLNM,
                                 par.c3.sample.acmeDLNM = par.c3.sample.acmeDLNM,
                                 NCVresults = mod.acmeDLNM$NCVresults,
                                 par = data.frame(est = par.est.acmeDLNM,
                                                  ll = par.ll.acmeDLNM,
                                                  ul = par.ul.acmeDLNM,
                                                  par.true = par.true),
                                 par.c1 = data.frame(est = par.c1.est.acmeDLNM,
                                                     ll = par.c1.ll.acmeDLNM,
                                                     ul = par.c1.ul.acmeDLNM,
                                                     par.true = par.true.c1),
                                 par.c2 = data.frame(est = par.c2.est.acmeDLNM,
                                                     ll = par.c2.ll.acmeDLNM,
                                                     ul = par.c2.ul.acmeDLNM,
                                                     par.true = par.true.c2),
                                 par.c3 = data.frame(est = par.c3.est.acmeDLNM,
                                                     ll = par.c3.ll.acmeDLNM,
                                                     ul = par.c3.ul.acmeDLNM,
                                                     par.true = par.true.c3),
                                 opt = mod.acmeDLNM$opt,
                                 AIC = AIC.acmeDLNM,
                                 convergence = mod.acmeDLNM$opt$convergence,
                                 time = time.acmeDLNM,
                                 opttime = mod.acmeDLNM$opttime),
                 sidDLNM = list( par.sample.sidDLNM = par.sample.sidDLNM,
                                 par.c1.sample.sidDLNM = par.c1.sample.sidDLNM,
                                 par.c2.sample.sidDLNM = par.c2.sample.sidDLNM,
                                 par.c3.sample.sidDLNM = par.c3.sample.sidDLNM,
                                 NCVresults = mod.sidDLNM$NCVresults,
                                 par = data.frame(est = par.est.sidDLNM,
                                                  ll = par.ll.sidDLNM,
                                                  ul = par.ul.sidDLNM,
                                                  par.true = par.true),
                                 par.c1 = data.frame(est = par.c1.est.sidDLNM, 
                                                     ll = par.c1.ll.sidDLNM,
                                                     ul = par.c1.ul.sidDLNM,
                                                     par.true = par.true.c1),
                                 par.c2 = data.frame(est = par.c2.est.sidDLNM,
                                                     ll = par.c2.ll.sidDLNM,
                                                     ul = par.c2.ul.sidDLNM,
                                                     par.true = par.true.c2),
                                 par.c3 = data.frame(est = par.c3.est.sidDLNM,
                                                     ll = par.c3.ll.sidDLNM,
                                                     ul = par.c3.ul.sidDLNM,
                                                     par.true = par.true.c3),
                                 opt = mod.sidDLNM$opt,
                                 AIC = AIC.sidDLNM,
                                 convergence = mod.sidDLNM$opt$convergence,
                                 time = time.sidDLNM,
                                 opttime = mod.sidDLNM$opttime)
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


options(mc.cores = 30)

simresults1 <- mclapply(para_run_list[(1-1)*length(para_run_list)/6 + (1:(length(para_run_list)/6))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixAICstacking-results-1.RData")))
rm(simresults1)

simresults2 <- mclapply(para_run_list[(2-1)*length(para_run_list)/6 + (1:(length(para_run_list)/6))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixAICstacking-results-2.RData")))
rm(simresults2)

simresults3 <- mclapply(para_run_list[(3-1)*length(para_run_list)/6 + (1:(length(para_run_list)/6))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixAICstacking-results-3.RData")))
rm(simresults3)

simresults4 <- mclapply(para_run_list[(4-1)*length(para_run_list)/6 + (1:(length(para_run_list)/6))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixAICstacking-results-4.RData")))
rm(simresults4)


simresults5 <- mclapply(para_run_list[(5-1)*length(para_run_list)/6 + (1:(length(para_run_list)/6))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixAICstacking-results-5.RData")))
rm(simresults5)

simresults6 <- mclapply(para_run_list[(6-1)*length(para_run_list)/6 + (1:(length(para_run_list)/6))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixAICstacking-results-6.RData")))
rm(simresults6)

cat("Done!\n")