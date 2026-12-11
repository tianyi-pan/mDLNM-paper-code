## libraries ##
library(mgcv)
library(mDLNM)
library(parallel)
library(mgcv)
library(dplyr)



reportAIC <- TRUE
ifmarginalAIC <- FALSE

scalex <- 1
scaleE <- 1

c <- -0.1 # decrease 10 percent


Nt.list <- c(1000)
wltype.list <- c("type1")


R <- 1000

a.list <- c(0, 0.2, 0.4, 0.6, 0.8)

para <- expand.grid(Nt = Nt.list,
                    wltype = wltype.list,
                    ax = a.list,
                    aE = a.list,
                    iter = 1000)



para_run_list <- as.list(data.frame(t(para)))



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
      
      

      cat("start: ", lst, "\n")
      # if(ax == 1 | aE == 1) {
      #   cat("skip: ", lst, "\n")
      #   return(NULL)
      # }
      
      
      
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
      
      
      

      fx <- function(x) 0.6 * x + ax * 2.5 * sin(pi*((x-xmin)/(xmax - xmin))^(0.6))
      # ax*0.025*(x-xmin)*(x-xmed)*(x-xmax)
      # ax*(9*dnorm(x-xmed, mean = 0, sd = (xmed - xmin)/2))
      
      
      
      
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
      fE <- function(x) 0.8 * x + aE * 1.6 * sin(pi*((x-Emin)/(Emax - Emin))^(0.8))
      #  = (1-aE) 0.8 * x + (aE) (0.8 * x + 1.6 * sin(pi*((x-Emin)/(Emax - Emin))^(0.8)))
      #  = 0.8 * x + 
      
      
      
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

      pBMA_weights <- function(p1, p2, rseed = 123, Bnum = 1e4, alpha_sample = NULL) {
        n <- length(p1)
        if(length(p2) != n) stop("p1 and p2 must be of the same length. ")
        elpd1 <- sum(log(p1))
        elpdi1 <- log(p1)
        elpd2 <- sum(log(p2))
        elpdi2 <- log(p2)
        
        pBMA_weight <- c(1 / (1 + exp(elpd2-elpd1)), 1 / (exp(elpd1-elpd2) + 1))
        
        ## BB method
        if(is.null(alpha_sample)) {
          set.seed(rseed)
          alpha_sample <- gtools::rdirichlet(Bnum, rep(1, n))
        }
        zbarB1 <- apply(alpha_sample, 1, function(row.) {
          sum(row. * elpdi1)
        })
        zbarB2 <- apply(alpha_sample, 1, function(row.) {
          sum(row. * elpdi2)
        })
        w1B <- 1/(1+exp(n*(zbarB2 - zbarB1)))
        pBMAplus_weight <- c(mean(w1B), 1-mean(w1B))
        
        return(list(pBMA_weight = pBMA_weight,
                    pBMAplus_weight = pBMAplus_weight))
      }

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

simresults1 <- mclapply(para_run_list[(1-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-1.RData")))
rm(simresults1) 

simresults2 <- mclapply(para_run_list[(2-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-2.RData")))
rm(simresults2) 

simresults3 <- mclapply(para_run_list[(3-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-3.RData")))
rm(simresults3)

simresults4 <- mclapply(para_run_list[(4-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-4.RData")))
rm(simresults4)

simresults5 <- mclapply(para_run_list[(5-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-5.RData")))
rm(simresults5)

simresults6 <- mclapply(para_run_list[(6-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-6.RData")))
rm(simresults6)

simresults7 <- mclapply(para_run_list[(7-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-7.RData")))
rm(simresults7)

simresults8 <- mclapply(para_run_list[(8-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-8.RData")))
rm(simresults8)

simresults9 <- mclapply(para_run_list[(9-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-9.RData")))
rm(simresults9)

simresults10 <- mclapply(para_run_list[(10-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-10.RData")))
rm(simresults10)


simresults11 <- mclapply(para_run_list[(11-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-11.RData")))
rm(simresults11)

simresults12 <- mclapply(para_run_list[(12-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-12.RData")))
rm(simresults12)

simresults13 <- mclapply(para_run_list[(13-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-13.RData")))
rm(simresults13)

simresults14 <- mclapply(para_run_list[(14-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-14.RData")))
rm(simresults14)

simresults15 <- mclapply(para_run_list[(15-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-15.RData")))
rm(simresults15)

simresults16 <- mclapply(para_run_list[(16-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-16.RData")))
rm(simresults16) 

simresults17 <- mclapply(para_run_list[(17-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-17.RData")))
rm(simresults17) 

simresults18 <- mclapply(para_run_list[(18-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-18.RData")))
rm(simresults18)

simresults19 <- mclapply(para_run_list[(19-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-19.RData")))
rm(simresults19)

simresults20 <- mclapply(para_run_list[(20-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-20.RData")))
rm(simresults20)

simresults21 <- mclapply(para_run_list[(21-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-21.RData")))
rm(simresults21)

simresults22 <- mclapply(para_run_list[(22-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-22.RData")))
rm(simresults22)

simresults23 <- mclapply(para_run_list[(23-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-23.RData")))
rm(simresults23)

simresults24 <- mclapply(para_run_list[(24-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-24.RData")))
rm(simresults24)

simresults25 <- mclapply(para_run_list[(25-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-25.RData")))
rm(simresults25)

simresults26 <- mclapply(para_run_list[(26-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-26.RData")))
rm(simresults26)

simresults27 <- mclapply(para_run_list[(27-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-27.RData")))
rm(simresults27)

simresults28 <- mclapply(para_run_list[(28-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-28.RData")))
rm(simresults28)


simresults29 <- mclapply(para_run_list[(29-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-29.RData")))
rm(simresults29)

simresults30 <- mclapply(para_run_list[(30-1)*length(para_run_list)/30 + (1:(length(para_run_list)/30))], run_lst)
save.image(file = file.path(resultpath, paste0("sim-AICstacking-SL-results-30.RData")))
rm(simresults30)



cat("Done!\n")