## libraries ##
library(mgcv)
library(mDLNM)
library(parallel)
library(mgcv)
library(dplyr)
library(regimes)

# In the function bkmrdlm2.R, I added `drop=FALSE` in lines 105 and 244 
#    to ensure that Z and beta are matrices even if they have only one column.
# No other changes were made to the original function.
source("otherfunctions/bkmrdlm2.R")
# predictXnew.R from https://projecteuclid.org/journals/supplementalcontent/10.1214/21-AOAS1533/aoas1533suppb.zip
source("otherfunctions/predictXnew.R")


reportAIC <- TRUE
ifmarginalAIC <- FALSE


c <- -0.1 # decrease 10 percent

Nt.list <- c(500)

R <- 1000

a.list <- c(0.8)


para <- expand.grid(Nt = Nt.list,
                    ax = a.list,
                    iter = 1000
                    )
para_run_list <- as.list(data.frame(t(para)))



run_lst <- function(lst) {
  tryCatch(
    expr = {
      ax <- as.numeric(lst[2])
      i <- as.numeric(lst[3])
      
      
      set.seed(as.numeric(i))
      
      maxL <- 14
      theta <- 8
      Nt <- as.numeric(lst[1])
      
      
      
      
      
      cat("start: ", lst, "\n")
      
      
      
      gt <- function(x) (x - (maxL+Nt)/2) / ((maxL+Nt)/2)
      # linear function, since BKMR-DLM does not support non-linear covariates effects.
      # The only way to include non-linear effects in BKMR-DLM is through basis expansion with fixed smoothness. 
      # On the other hand, our proposed models can accomodate both non-linear and linear effects. 
      
      
      ttmp <- 1:(maxL+Nt)
      ttmp <- ttmp[-(1:maxL)]
      meangt <- mean(gt(ttmp))
      trend <- gt(ttmp) - meangt
      
      
      maxLreal <- maxL + 1
      
      
      wlc1 <- function(l) dnorm(l, mean = 3, sd = 3.5)^2
      wl1_de <- sqrt(integrate(wlc1, lower = 0, upper = maxLreal)$value)
      wl1 <- function(l) dnorm(l, mean = 3, sd = 3.5)/wl1_de
      
      
      wlc2 <- function(l) (1/(1+exp(l-8)))^2
      wl2_de <- sqrt(integrate(wlc2, lower = 0, upper = maxLreal)$value)
      wl2 <- function(l) 1/(1+exp(l-8))/wl2_de
      
      
      wlc3 <- function(l) (1/(1+exp(0.3*l)))^2
      wl3_de <- sqrt(integrate(wlc3, lower = 0, upper = maxLreal)$value)
      wl3 <- function(l) 1/(1+exp(0.3*l))/wl3_de
      
      
      
      
      wl1.discrete <- sapply((0:maxL)+0.5, wl1)
      wl2.discrete <- sapply((0:maxL)+0.5, wl2)
      wl3.discrete <- sapply((0:maxL)+0.5, wl3)
      
      
      
      
      t <- 1:(Nt + maxL)
      x1 <- AirPollution.Waterloo$PM25[t]
      x1.std <- (x1-mean(x1))/sd(x1)
      x2 <- AirPollution.Waterloo$O3[t]
      x2.std <- (x2-mean(x2))/sd(x2)
      x3 <- AirPollution.Waterloo$NO2[t]
      x3.std <- (x3-mean(x3))/sd(x3)
      
      x1c <- x1 * (1 + c)
      x1c.std <- (x1c-mean(x1))/sd(x1)
      x2c <- x2 * (1 + c)
      x2c.std <- (x2c-mean(x2))/sd(x2)
      x3c <- x3 * (1 + c)
      x3c.std <- (x3c-mean(x3))/sd(x3)
      
      
      
      
      fx <- function(x)  4*x + ax*(sin(pi*((x+2)/4)) - 0.8)
      
      
      wx1 <- sapply((1:Nt)+maxL, function(s){
        sum(fx(x1.std[s-c(0:maxL)]) * wl1.discrete) / sum(wl1.discrete)
      })
      wx2 <- sapply((1:Nt)+maxL, function(s){
        sum(fx(x2.std[s-c(0:maxL)]) * wl2.discrete) / sum(wl2.discrete)
      })
      wx3 <- sapply((1:Nt)+maxL, function(s){
        sum(fx(x3.std[s-c(0:maxL)]) * wl3.discrete) / sum(wl3.discrete)
      })
      
      
      wx1.c <- sapply((1:Nt)+maxL, function(s){
        sum(fx(x1c.std[s-c(0:maxL)]) * wl1.discrete) / sum(wl1.discrete)
      })
      wx2.c <- sapply((1:Nt)+maxL, function(s){
        sum(fx(x2c.std[s-c(0:maxL)]) * wl2.discrete) / sum(wl2.discrete)
      })
      wx3.c <- sapply((1:Nt)+maxL, function(s){
        sum(fx(x3c.std[s-c(0:maxL)]) * wl3.discrete) / sum(wl3.discrete)
      })
      
      if(ax == 0.8) {
        g <- function(u) 4 + 4 * (pnorm(sqrt(pi / 2) * u / 150) - 0.5)
      }
      if(ax == 0) {
        g <- function(u) 4 + 0.01 * u
      }
      

      h <- g(wx1 + wx2 + wx3 +
             2*wx1*wx2 + 2*wx1*wx3 + 2*wx2*wx3 +
             2*wx1*wx2*wx3)

      h.c <- g(wx1.c + wx2.c + wx3.c +
               2*wx1.c*wx2.c + 2*wx1.c*wx3.c + 2*wx2.c*wx3.c +
               2*wx1.c*wx2.c*wx3.c)
      

      eta.true <- h
      eta.true.c <- h.c
      
      y.true <- sapply(eta.true, function(eta.) rnbinom(n = 1, size = theta, mu = exp(eta.)))
      
      
      quantile(y.true)
      
      # Delta(10%): reduce all raw exposures using the original means/SDs.
      par.true <- sum(exp(eta.true.c)) / sum(exp(eta.true))
      
      par.true
      
      dat.fit <- data.frame(x1 = x1,
                            x1.std = x1.std,
                            x2 = x2,
                            x2.std = x2.std,
                            x3 = x3,
                            x3.std = x3.std,
                            t = t,
                            y = c(rep(0,maxL), y.true))
      
      dat.fit$z <- c(rep(1, nrow(dat.fit)/2), rep(0, nrow(dat.fit)/2))
      
      
      
      ### fit models ############################################################
      
      dat.fit.c <- data.frame(x1 = x1c,
                              x1.std = x1c.std,
                              x2 = x2c,
                              x2.std = x2c.std,
                              x3 = x3c,
                              x3.std = x3c.std,
                              t = t,
                              y = c(rep(0,maxL), y.true),
                              z = dat.fit$z)
      
      #### 1. ACME-DLNM ###########
      # load("test.RData")
      start <- Sys.time()
      ## note: if passing x1, x2, x3, the function will detect and standardize them.
      mod.acmeDLNM <- SIaceDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                                fe.varying = ~ z,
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
      
      
      
      R.CI <- nrow(mod.acmeDLNM$CI.sample[[1]])
      
      par.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c.acmeDLNM$sample[ri, ])) / sum(exp(mod.acmeDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      
      par.est.acmeDLNM <- sum(exp(eta.c.acmeDLNM$eta$est)) / sum(exp(mod.acmeDLNM$eta$est))
      par.ll.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.025)
      par.ul.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.975)
      
      
      AIC.acmeDLNM <- mod.acmeDLNM$AIC
      
      cat("finished SIaceDLNM; ", lst, "\n")
      
      #### 2. Index CRF-DLNM ######################
      start <- Sys.time()
      
      mod.sidDLNM <- SIdrfDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                               fe.varying = ~ z,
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
      
      R.CI <- nrow(mod.sidDLNM$CI.sample[[1]])
      par.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c.sidDLNM$sample[ri, ])) / sum(exp(mod.sidDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      
      
      
      par.est.sidDLNM <- sum(exp(eta.c.sidDLNM$eta$est)) / sum(exp(mod.sidDLNM$eta$est))
      par.ll.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.025)
      par.ul.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.975)
      
      
      
      AIC.sidDLNM <- mod.sidDLNM$AIC
      cat("finished SIdrfDLNM; ", lst, "\n")
      
      #### 3. BKMR-DLM (quadratic kernel) ######################
      start <- Sys.time()
      # Columns are ordered from lag 0 to lag 14.
      x.bkmr <- lapply(list(x1=x1, x2=x2, x3=x3), function(x) {
        tsModel::Lag(x, 0:14)[-(1:14), , drop = FALSE]
      })
      xc.bkmr <- lapply(x.bkmr, function(x) x*(1+c))
      
      y.bkmrdlm <- y.true
      
      mod.bkmr <- bkmrdlm2(y = y.bkmrdlm,
                           x = x.bkmr,
                           z = matrix(dat.fit$z[-(1:14)], ncol = 1),
                           niter = 10000,
                           basis.opts = list(type = "ns", df = 4), # recommended in the BKMR-DLM paper (Wilson et al 2022). 
                           gaussian = FALSE,
                           polydegree = 2)
      
      time.bkmr <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      
      h.bkmr <- predictXnew(mod.bkmr, x.bkmr)
      hc.bkmr <- predictXnew(mod.bkmr, xc.bkmr)
      
      zbeta.bkmr <- mod.bkmr$beta %*% t(mod.bkmr$z)
      mu.bkmr <- h.bkmr + zbeta.bkmr
      muc.bkmr <- hc.bkmr + zbeta.bkmr
      
      par.sample.bkmr <- rowSums(muc.bkmr) / rowSums(mu.bkmr)
      par.est.bkmr <- sum(colMeans(muc.bkmr)) / sum(colMeans(mu.bkmr))
      
      par.ll.bkmr <- quantile(par.sample.bkmr, probs = 0.025)
      par.ul.bkmr <- quantile(par.sample.bkmr, probs = 0.975)
      
      cat("finished BKMR-DLM; ", lst, "\n")
      
      
      
      #### 4. Additive ACE-DLNM ######################
      start <- Sys.time()
      
      mod.aceDLNMadditive <- aceDLNMadditive(formula = y~sX(t, x1) + sX(t, x2) + sX(t, x3),
                                             fe.varying = ~ z,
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
      
      time.aceDLNMadditive <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      
      eta.c.aceDLNMadditive <- predict(mod.aceDLNMadditive, dat = dat.fit.c)
      
      R.CI <- nrow(mod.aceDLNMadditive$CI.sample[[1]])
      par.sample.aceDLNMadditive <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c.aceDLNMadditive$sample[ri, ])) / sum(exp(mod.aceDLNMadditive$CI.sample$eta_sample_mat[ri, ]))
      })
      
      par.est.aceDLNMadditive <- sum(exp(eta.c.aceDLNMadditive$eta$est)) / sum(exp(mod.aceDLNMadditive$eta$est))
      par.ll.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.025)
      par.ul.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.975)
      
      AIC.aceDLNMadditive <- mod.aceDLNMadditive$AIC
      cat("finished Additive ACE-DLNM; ", lst, "\n")
      
      #### 5. Additive DRF-DLNM ######################
      start <- Sys.time()
      
      mod.drfDLNMadditive <- drfDLNMadditive(formula = y~sX(t, x1) + sX(t, x2) + sX(t, x3),
                                             fe.varying = ~ z,
                                             dat = dat.fit,
                                             maxL = 14,
                                             kw = 10,
                                             kE = 10,
                                             ifAIC = reportAIC,
                                             ifNCV = TRUE,
                                             kNCV = 0,
                                             verbose = FALSE,
                                             eta = TRUE)
      
      time.drfDLNMadditive <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      
      eta.c.drfDLNMadditive <- predict(mod.drfDLNMadditive, dat = dat.fit.c)
      
      R.CI <- nrow(mod.drfDLNMadditive$CI.sample[[1]])
      par.sample.drfDLNMadditive <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c.drfDLNMadditive$sample[ri, ])) / sum(exp(mod.drfDLNMadditive$CI.sample$eta_sample_mat[ri, ]))
      })
      
      par.est.drfDLNMadditive <- sum(exp(eta.c.drfDLNMadditive$eta$est)) / sum(exp(mod.drfDLNMadditive$eta$est))
      par.ll.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.025)
      par.ul.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.975)
      
      AIC.drfDLNMadditive <- mod.drfDLNMadditive$AIC
      cat("finished Additive DRF-DLNM; ", lst, "\n")
      
      
      #### 6. Super Learner and AIC averaging ######################
      mod.list <- list(acmeDLNM = mod.acmeDLNM,
                 sidDLNM = mod.sidDLNM,
                 aceDLNMadditive = mod.aceDLNMadditive,
                 drfDLNMadditive = mod.drfDLNMadditive)

      SL.results <- list()
      AIC.results <- list()

      SL.data <- lapply(mod.list, SLdata, dat.c = dat.fit.c, nthreads = 1)
      AIC.data <- lapply(mod.list, AICdata, dat.c = dat.fit.c, nthreads = 1)

      ## Leave-one-out Super Learner
      SL.results$par <- SuperLearner(
        SL.data,
        CI = 0.95,
        K = NULL
      )

      ## 10-fold Super Learner
      SL.results$par.10fold <- SuperLearner(
        SL.data,
        CI = 0.95,
        K = 10,
        seed = 123
      )

      ## AIC averaging
      AIC.results$par <- lapply(
        AICaverage(AIC.data, CI = 0.95)[c("AIC_conventional", "AIC_cAIC")],
        "[", c("estimate", "ci", "ci.conventional")
      )

      #### RETURN ###########
      out = list(para = c(lst),
                 eta.true = eta.true,
                 eta.true.c = eta.true.c,
                 SL = SL.results,
                 AIC = AIC.results,
                 acmeDLNM = list(par.sample.acmeDLNM = par.sample.acmeDLNM,
                                 NCVresults = mod.acmeDLNM$NCVresults,
                                 par = data.frame(est = par.est.acmeDLNM,
                                                  ll = par.ll.acmeDLNM,
                                                  ul = par.ul.acmeDLNM,
                                                  par.true = par.true),
                                 opt = mod.acmeDLNM$opt,
                                 AIC = AIC.acmeDLNM,
                                 convergence = mod.acmeDLNM$opt$convergence,
                                 time = time.acmeDLNM,
                                 opttime = mod.acmeDLNM$opttime),
                 sidDLNM = list( par.sample.sidDLNM = par.sample.sidDLNM,
                                 NCVresults = mod.sidDLNM$NCVresults,
                                 par = data.frame(est = par.est.sidDLNM,
                                                  ll = par.ll.sidDLNM,
                                                  ul = par.ul.sidDLNM,
                                                  par.true = par.true),
                                 opt = mod.sidDLNM$opt,
                                 AIC = AIC.sidDLNM,
                                 convergence = mod.sidDLNM$opt$convergence,
                                 time = time.sidDLNM,
                                 opttime = mod.sidDLNM$opttime),
                 bkmrDLM = list(par.sample.bkmr = par.sample.bkmr,
                                par = data.frame(est = par.est.bkmr,
                                                 ll = par.ll.bkmr,
                                                 ul = par.ul.bkmr,
                                                 par.true = par.true),
                                time = time.bkmr),
                 aceDLNMadditive = list(par.sample.aceDLNMadditive = par.sample.aceDLNMadditive,
                                        NCVresults = mod.aceDLNMadditive$NCVresults,
                                        par = data.frame(est = par.est.aceDLNMadditive,
                                                         ll = par.ll.aceDLNMadditive,
                                                         ul = par.ul.aceDLNMadditive,
                                                         par.true = par.true),
                                        opt = mod.aceDLNMadditive$opt,
                                        AIC = AIC.aceDLNMadditive,
                                        convergence = mod.aceDLNMadditive$opt$convergence,
                                        time = time.aceDLNMadditive,
                                        opttime = mod.aceDLNMadditive$opttime),
                 drfDLNMadditive = list(par.sample.drfDLNMadditive = par.sample.drfDLNMadditive,
                                        NCVresults = mod.drfDLNMadditive$NCVresults,
                                        par = data.frame(est = par.est.drfDLNMadditive,
                                                         ll = par.ll.drfDLNMadditive,
                                                         ul = par.ul.drfDLNMadditive,
                                                         par.true = par.true),
                                        opt = mod.drfDLNMadditive$opt,
                                        AIC = AIC.drfDLNMadditive,
                                        convergence = mod.drfDLNMadditive$opt$convergence,
                                        time = time.drfDLNMadditive,
                                        opttime = mod.drfDLNMadditive$opttime)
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


simresults1 <- mclapply(para_run_list[(1-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-1.RData")))
rm(simresults1)

simresults2 <- mclapply(para_run_list[(2-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-2.RData")))
rm(simresults2)

simresults3 <- mclapply(para_run_list[(3-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-3.RData")))
rm(simresults3)

simresults4 <- mclapply(para_run_list[(4-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-4.RData")))
rm(simresults4)

simresults5 <- mclapply(para_run_list[(5-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-5.RData")))
rm(simresults5)

simresults6 <- mclapply(para_run_list[(6-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-6.RData")))
rm(simresults6)

simresults7 <- mclapply(para_run_list[(7-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-7.RData")))
rm(simresults7)

simresults8 <- mclapply(para_run_list[(8-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-8.RData")))
rm(simresults8)

simresults9 <- mclapply(para_run_list[(9-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-9.RData")))
rm(simresults9)

simresults10 <- mclapply(para_run_list[(10-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-10.RData")))
rm(simresults10)

simresults11 <- mclapply(para_run_list[(11-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-11.RData")))
rm(simresults11)

simresults12 <- mclapply(para_run_list[(12-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-12.RData")))
rm(simresults12)

simresults13 <- mclapply(para_run_list[(13-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-13.RData")))
rm(simresults13)

simresults14 <- mclapply(para_run_list[(14-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-14.RData")))
rm(simresults14)

simresults15 <- mclapply(para_run_list[(15-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-15.RData")))
rm(simresults15)

simresults16 <- mclapply(para_run_list[(16-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-16.RData")))
rm(simresults16)

simresults17 <- mclapply(para_run_list[(17-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-17.RData")))
rm(simresults17)

simresults18 <- mclapply(para_run_list[(18-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-18.RData")))
rm(simresults18)

simresults19 <- mclapply(para_run_list[(19-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-19.RData")))
rm(simresults19)

simresults20 <- mclapply(para_run_list[(20-1)*length(para_run_list)/20 + (1:(length(para_run_list)/20))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixInteraction-20.RData")))
rm(simresults20)

cat("Done!\n")