## libraries ##
library(mgcv)
library(mDLNM)
library(parallel)

c <- -0.1 # decrease all three raw exposures by 10 percent

Nt.list <- c(1000, 2000)
wltype.list <- c("type1", "type2", "type5") 
fEtype.list <- c("cubic", "quadratic", "linear08")


R <- 5000

para <- expand.grid(Nt = Nt.list,
                    wltype = wltype.list,
                    fEtype = fEtype.list,
                    iter = 1:R)

para_run_list <- as.list(data.frame(t(para))) # convert matrix to list by row

## C1. data from ACME-DLNM #########
### C1.1 generate data #########################################################


run_lst <- function(lst) {
    tryCatch(
      expr = {
        i <- as.numeric(lst[4])

        set.seed(as.numeric(i))

        maxL <- 14
        theta <- 8
        Nt <- as.numeric(lst[1])
        wltype <- lst[2]
        fEtype <- lst[3]
        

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
        E.true <- sapply((1:Nt)+maxL, function(s) sum(x.index[s - c(0:maxL)] * wl.discrete))


        ## Counterfactual exposures use the original means and standard deviations.
        x1c <- x1 * (1 + c)
        x2c <- x2 * (1 + c)
        x3c <- x3 * (1 + c)
        x1c.std <- (x1c - mean(x1)) / sd(x1)
        x2c.std <- (x2c - mean(x2)) / sd(x2)
        x3c.std <- (x3c - mean(x3)) / sd(x3)

        x.index.c <- index.weight.ture[1] * x1c.std +
                     index.weight.ture[2] * x2c.std +
                     index.weight.ture[3] * x3c.std
        E.true.c <- sapply((1:Nt)+maxL, function(s)
          sum(x.index.c[s - c(0:maxL)] * wl.discrete)
        )



        Emax <- ceiling(max(E.true, na.rm = TRUE))
        Emin <- floor(min(E.true, na.rm = TRUE))


        switch (fEtype,
                cubic = {
                  fEtmp <- function(E) (E-(Emin + (Emax-Emin)*0.3))*(E-(Emin + (Emax-Emin)*0.2))*(E-(Emin + (Emax-Emin)*0.9))
                  fE <- function(E) fEtmp(E) / (fEtmp(Emax)/2.5) + 2.5
                },
                linear = {
                  fEtmp <- function(E) 0
                  fE <- function(E) (E-(Emax+Emin)/2) / ((Emax - Emin)/3.5) + 3
                },
                linearlarge = {
                  fEtmp <- function(E) 0
                  fE <- function(E) 1.5*(E-(Emax+Emin)/2) / ((Emax - Emin)/3.5) + 3
                },
                linear05 = {
                  fEtmp <- function(E) 0
                  fE <- function(E) 0.5*(E-(Emax+Emin)/2) / ((Emax - Emin)/3.5) + 3
                },
                linear08 = {
                  fEtmp <- function(E) 0
                  fE <- function(E) 0.8*(E-(Emax+Emin)/2) / ((Emax - Emin)/3.5) + 3
                },
                linear03 = {
                  fEtmp <- function(E) 0
                  fE <- function(E) 0.3*(E-(Emax+Emin)/2) / ((Emax - Emin)/3.5) + 3
                },
                quadratic = {
                  fEtmp <- function(x){25*(dnorm(((2*((x-Emin)/(Emax-Emin)+0.18) - 1.1))))}
                  fE <- function(x) -fEtmp(x)+11
                }
                )



        eta.true <- fE(E.true) + gt(ttmp) - meangt
        eta_other.true <- gt(ttmp) - meangt

        ## Keep the same fE, Emin/Emax and time effect under the intervention.
        eta.true.c <- fE(E.true.c) + eta_other.true
        par.true <- sum(exp(eta.true.c)) / sum(exp(eta.true))
        delta.true <- 1 - par.true

        y.true <- sapply(eta.true, function(eta.) rnbinom(n = 1, size = theta, mu = exp(eta.)))

        dat.acmeDLNM <- data.frame(x1 = x1,
                                   x1.std = x1.std,
                                   x2 = x2,
                                   x2.std = x2.std,
                                   x3 = x3,
                                   x3.std = x3.std,
                                   t = t,
                                   y = c(rep(0,maxL), y.true))


        dat.acmeDLNM.c <- dat.acmeDLNM
        dat.acmeDLNM.c$x1 <- x1c
        dat.acmeDLNM.c$x2 <- x2c
        dat.acmeDLNM.c$x3 <- x3c
        dat.acmeDLNM.c$x1.std <- x1c.std
        dat.acmeDLNM.c$x2.std <- x2c.std
        dat.acmeDLNM.c$x3.std <- x3c.std


        ### C1.2 fit models ############################################################
        
        ## Use the original time-smooth specification for all four models.
        if (Nt == 3000) {
          smooth.formula <- ~ s(t, bs = "bs", k = 30)
        } else {
          smooth.formula <- ~ s(t, bs = "bs", k = 20)
        }

        #### C1.2.1 Single-Index ACE-DLNM ###########
        mod.acmeDLNM <- SIaceDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                                           smooth = smooth.formula,
                                           dat = dat.acmeDLNM,
                                           maxL = 14,
                                           kw = 20,
                                           kE = 30,
                                           ifAIC = FALSE,
                                           ifNCV = FALSE,
                                           verbose = FALSE,
                                           eta = TRUE)

        eta.c.acmeDLNM <- predict(mod.acmeDLNM, dat = dat.acmeDLNM.c)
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

        #### C1.2.2 Single-Index DRF-DLNM ###########
        mod.sidDLNM <- SIdrfDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                                           smooth = smooth.formula,
                                           dat = dat.acmeDLNM,
                                           maxL = 14,
                                           kw = 10,
                                           kE = 20,
                                           ifAIC = FALSE,
                                           ifNCV = FALSE,
                                           verbose = FALSE,
                                           eta = TRUE)

        eta.c.sidDLNM <- predict(mod.sidDLNM, dat = dat.acmeDLNM.c)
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

        #### C1.2.3 Additive ACE-DLNM ###########
        mod.aceDLNMadditive <- aceDLNMadditive(formula = y~sX(t, x1) + sX(t, x2) + sX(t, x3),
                                           smooth = smooth.formula,
                                           dat = dat.acmeDLNM,
                                           maxL = 14,
                                           kw = 10,
                                           kE = 20,
                                           ifAIC = FALSE,
                                           ifNCV = FALSE,
                                           verbose = FALSE,
                                           eta = TRUE)

        eta.c.aceDLNMadditive <- predict(mod.aceDLNMadditive, dat = dat.acmeDLNM.c)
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

        #### C1.2.4 Additive DRF-DLNM ###########
        mod.drfDLNMadditive <- drfDLNMadditive(formula = y~sX(t, x1) + sX(t, x2) + sX(t, x3),
                                           smooth = smooth.formula,
                                           dat = dat.acmeDLNM,
                                           maxL = 14,
                                           kw = 10,
                                           kE = 10,
                                           ifAIC = FALSE,
                                           ifNCV = FALSE,
                                           verbose = FALSE,
                                           eta = TRUE)

        eta.c.drfDLNMadditive <- predict(mod.drfDLNMadditive, dat = dat.acmeDLNM.c)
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
save(simresults1, file = file.path(resultpath, "sim-SIaceDLNM-delta-results-1.RData"))
rm(simresults1)

simresults2 <- mclapply(para_run_list2, run_lst, mc.preschedule = FALSE)
save(simresults2, file = file.path(resultpath, "sim-SIaceDLNM-delta-results-2.RData"))
rm(simresults2)

simresults3 <- mclapply(para_run_list3, run_lst, mc.preschedule = FALSE)
save(simresults3, file = file.path(resultpath, "sim-SIaceDLNM-delta-results-3.RData"))
rm(simresults3)

simresults4 <- mclapply(para_run_list4, run_lst, mc.preschedule = FALSE)
save(simresults4, file = file.path(resultpath, "sim-SIaceDLNM-delta-results-4.RData"))
rm(simresults4)

simresults5 <- mclapply(para_run_list5, run_lst, mc.preschedule = FALSE)
save(simresults5, file = file.path(resultpath, "sim-SIaceDLNM-delta-results-5.RData"))
rm(simresults5)

simresults6 <- mclapply(para_run_list6, run_lst, mc.preschedule = FALSE)
save(simresults6, file = file.path(resultpath, "sim-SIaceDLNM-delta-results-6.RData"))
rm(simresults6)

simresults7 <- mclapply(para_run_list7, run_lst, mc.preschedule = FALSE)
save(simresults7, file = file.path(resultpath, "sim-SIaceDLNM-delta-results-7.RData"))
rm(simresults7)

simresults8 <- mclapply(para_run_list8, run_lst, mc.preschedule = FALSE)
save(simresults8, file = file.path(resultpath, "sim-SIaceDLNM-delta-results-8.RData"))
rm(simresults8)

cat("DONE!!!")
