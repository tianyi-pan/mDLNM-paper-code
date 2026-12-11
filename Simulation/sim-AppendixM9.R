## libraries ##
library(mgcv)
library(mDLNM)
library(parallel)
library(mgcv)
library(dplyr)



reportAIC <- TRUE
ifmarginalAIC <- FALSE

c <- -0.1 # decrease 10 percent


Nt.list <- c(1000)
wltype.list <- c("type1")
R <- 1000


a.list <- c(0, 0.8)


para <- expand.grid(Nt = Nt.list,
                    wltype = wltype.list,
                    ax = a.list,
                    aE = a.list,
                    iter = 1000)
para <- subset(para, !(ax == 0 & aE == 0))
para_run_list <- as.list(data.frame(t(para)))



run_lst <- function(lst) {
  tryCatch(
    expr = {
      i <- as.numeric(lst[5])
      
      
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
      index.weight.ture.uncon <- c(1, 0.5, 0.3, 0.2, 0, 0, 0, 0, 0)
      index.weight.ture <- index.weight.ture.uncon / sqrt(sum(index.weight.ture.uncon^2))
      # sum(index.weight.ture^2)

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

      set.seed(123) # same exposures across simulations
      x4 <- x1 + rnorm(length(x1), sd = sd(x1)/2)
      x4 <- x4 - min(x4)
      x4.std <- (x4-mean(x4))/sd(x4)
      x5 <- x2 + rnorm(length(x2), sd = sd(x2)/2)
      x5 <- x5 - min(x5)
      x5.std <- (x5-mean(x5))/sd(x5)
      x6 <- x3 + rnorm(length(x3), sd = sd(x3)/2)
      x6 <- x6 - min(x6)
      x6.std <- (x6-mean(x6))/sd(x6)

      x7 <- x1 + rnorm(length(x1), sd = sd(x1))
      x7 <- x7 - min(x7)
      x7.std <- (x7-mean(x7))/sd(x7)
      x8 <- x2 + rnorm(length(x2), sd = sd(x2))
      x8 <- x8 - min(x8)
      x8.std <- (x8-mean(x8))/sd(x8)
      x9 <- x3 + rnorm(length(x3), sd = sd(x3))
      x9 <- x9 - min(x9)
      x9.std <- (x9-mean(x9))/sd(x9)

      set.seed(as.numeric(i))
      x.index <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3.std + 
                index.weight.ture[4] * x4.std + index.weight.ture[5]* x5.std + index.weight.ture[6] * x6.std +
                index.weight.ture[7] * x7.std + index.weight.ture[8]* x8.std + index.weight.ture[9] * x9.std
      
      x1c <- x1 * (1 + c)
      x1c.std <- (x1c-mean(x1))/sd(x1)
      x2c <- x2 * (1 + c)
      x2c.std <- (x2c-mean(x2))/sd(x2)
      x3c <- x3 * (1 + c)
      x3c.std <- (x3c-mean(x3))/sd(x3)
      x4c <- x4 * (1 + c)
      x4c.std <- (x4c-mean(x4))/sd(x4)
      x5c <- x5 * (1 + c)
      x5c.std <- (x5c-mean(x5))/sd(x5)
      x6c <- x6 * (1 + c)
      x6c.std <- (x6c-mean(x6))/sd(x6)
      x7c <- x7 * (1 + c)
      x7c.std <- (x7c-mean(x7))/sd(x7)
      x8c <- x8 * (1 + c)
      x8c.std <- (x8c-mean(x8))/sd(x8)
      x9c <- x9 * (1 + c)
      x9c.std <- (x9c-mean(x9))/sd(x9)

      ## overall
      x.index.c <- index.weight.ture[1] * x1c.std + index.weight.ture[2]* x2c.std + index.weight.ture[3] * x3c.std +
                   index.weight.ture[4] * x4c.std + index.weight.ture[5]* x5c.std + index.weight.ture[6] * x6c.std +
                   index.weight.ture[7] * x7c.std + index.weight.ture[8]* x8c.std + index.weight.ture[9] * x9c.std
      
      
      
      ## fE(\sum w fx(x.index)), where E = \sum w fx(x.index)
      xmax <- max(max(x.index, na.rm = TRUE), max(x.index.c, na.rm = TRUE))
      xmin <- min(min(x.index, na.rm = TRUE), min(x.index.c, na.rm = TRUE))
      ## association function. parameter "ax" controls the roughness of the function
      xmed <- (xmin + xmax)/2
      
      
      

      fx <- function(x) 0.6 * x + ax * 2.5 * sin(pi*((x-xmin)/(xmax - xmin))^(0.6))
      
      
      
      
      E.true <- sapply((1:Nt)+maxL, function(s)
        sum(fx(x.index[s-c(0:maxL)]) * wl.discrete)
      )
      
      E.true.c <- sapply((1:Nt)+maxL, function(s)
        sum(fx(x.index.c[s-c(0:maxL)]) * wl.discrete)
      )
      
      Emax <- max(max(E.true, na.rm = TRUE), max(E.true.c, na.rm = TRUE))
      Emin <- min(min(E.true, na.rm = TRUE), min(E.true.c, na.rm = TRUE))
      Emed <- (Emin + Emax)/2
      
      ## association function. parameter "aE" controls the roughness of the function
      fE <- function(x) 0.8 * x + aE * 1.6 * sin(pi*((x-Emin)/(Emax - Emin))^(0.8))
      
      
      ## fE(\sum w fx(x.index)), where E = \sum w fx(x.index)
      eta_E.true <- fE(E.true) - min(fE(E.true))
      eta_other.true <- gt(ttmp) - meangt
      eta.true <- eta_E.true + eta_other.true
      
      eta_E.true.c.uncentered <- fE(E.true.c)
      eta.true.c <- fE(E.true.c) - min(fE(E.true)) + eta_other.true
      
      y.true <- sapply(eta.true, function(eta.) rnbinom(n = 1, size = theta, mu = exp(eta.)))
      
      
      dat.fit <- data.frame(x1 = x1,
                            x1.std = x1.std,
                            x2 = x2,
                            x2.std = x2.std,
                            x3 = x3,
                            x3.std = x3.std,
                            x4 = x4,
                            x4.std = x4.std,
                            x5 = x5,
                            x5.std = x5.std,
                            x6 = x6,
                            x6.std = x6.std,
                            x7 = x7,
                            x7.std = x7.std,
                            x8 = x8,
                            x8.std = x8.std,
                            x9 = x9,
                            x9.std = x9.std,
                            t = t,
                            y = c(rep(0,maxL), y.true))
      
      
      par.true <- sum(exp(eta.true.c)) / sum(exp(eta.true))
      
      
      
      ### fit models ############################################################
      
      dat.fit.c <- data.frame(x1 = x1c,
                              x1.std = x1c.std,
                              x2 = x2c,
                              x2.std = x2c.std,
                              x3 = x3c,
                              x3.std = x3c.std,
                              x4 = x4c,
                              x4.std = x4c.std,
                              x5 = x5c,
                              x5.std = x5c.std,
                              x6 = x6c,
                              x6.std = x6c.std,
                              x7 = x7c,
                              x7.std = x7c.std,
                              x8 = x8c,
                              x8.std = x8c.std,
                              x9 = x9c,
                              x9.std = x9c.std,
                              t = t,
                              y = c(rep(0,maxL), y.true))
      #### 1. ACME-DLNM ###########
      
      # load("test.RData")
      start <- Sys.time()
      ## note: if passing raw exposures x1 through x9, the function will detect and standardize them.
      mod.acmeDLNM <- SIaceDLNM(formula = y~sX(t, x1.std+x2.std+x3.std+x4.std+x5.std+x6.std+x7.std+x8.std+x9.std),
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
      
      
      
      R.CI <- nrow(mod.acmeDLNM$CI.sample[[1]])
      
      par.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c.acmeDLNM$sample[ri, ])) / sum(exp(mod.acmeDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      
      par.est.acmeDLNM <- sum(exp(eta.c.acmeDLNM$eta$est)) / sum(exp(mod.acmeDLNM$eta$est))
      par.ll.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.025)
      par.ul.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.975)
      
      
      AIC.acmeDLNM <- mod.acmeDLNM$AIC
      
      #### 2. Index CRF-DLNM ######################
      start <- Sys.time()
      mod.sidDLNM <- SIdrfDLNM(formula = y~sX(t, x1.std+x2.std+x3.std+x4.std+x5.std+x6.std+x7.std+x8.std+x9.std),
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
      
      R.CI <- nrow(mod.sidDLNM$CI.sample[[1]])
      par.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
        sum(exp(eta.c.sidDLNM$sample[ri, ])) / sum(exp(mod.sidDLNM$CI.sample$eta_sample_mat[ri, ]))
      })
      
      
      
      par.est.sidDLNM <- sum(exp(eta.c.sidDLNM$eta$est)) / sum(exp(mod.sidDLNM$eta$est))
      par.ll.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.025)
      par.ul.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.975)
      
      
      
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
      
      #### RETURN ###########
      out = list(para = c(lst),
                 eta.true = eta.true,
                 eta.true.c = eta.true.c,
                 weights = weights, 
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

options(mc.cores = 40)


## run the simulation
len <- length(para_run_list)
para_run_list1 <- para_run_list[0+(1:(len/6))]
para_run_list2 <- para_run_list[(1*len/6)+(1:(len/6))]
para_run_list3 <- para_run_list[(2*len/6)+(1:(len/6))]
para_run_list4 <- para_run_list[(3*len/6)+(1:(len/6))]
para_run_list5 <- para_run_list[(4*len/6)+(1:(len/6))]
para_run_list6 <- para_run_list[(5*len/6)+(1:(len/6))]



simresults1 <- mclapply(para_run_list1, run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixM9-1.RData")))
rm(simresults1)

simresults2 <- mclapply(para_run_list2, run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixM9-2.RData")))
rm(simresults2)

simresults3 <- mclapply(para_run_list3, run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixM9-3.RData")))
rm(simresults3)

simresults4 <- mclapply(para_run_list4, run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixM9-4.RData")))
rm(simresults4)

simresults5 <- mclapply(para_run_list5, run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixM9-5.RData")))
rm(simresults5)

simresults6 <- mclapply(para_run_list6, run_lst)
save.image(file = file.path(resultpath, paste0("sim-AppendixM9-6.RData")))
rm(simresults6)


cat("Done!\n")
