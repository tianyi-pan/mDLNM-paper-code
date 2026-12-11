## libraries ##
library(mgcv)

library(mDLNM)
library(parallel)
library(mgcv)



Nt.list <- c(1000, 2000)
wltype.list <- c("type1", "type2", "type3") 
fEtype.list <- c("cubic", "quadratic", "linear")

R <- 5000

para <- expand.grid(Nt = Nt.list,
                    wltype = wltype.list,
                    fEtype = fEtype.list,
                    iter = 1:R)

para_run_list <- as.list(data.frame(t(para))) # convert matrix to list by row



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



        Emax <- ceiling(max(E.true, na.rm = TRUE))
        Emin <- floor(min(E.true, na.rm = TRUE))


        switch (fEtype,
                cubic = {
                  fEtmp <- function(E) (E-(Emin + (Emax-Emin)*0.3))*(E-(Emin + (Emax-Emin)*0.2))*(E-(Emin + (Emax-Emin)*0.9))
                  fE <- function(E) fEtmp(E) / (fEtmp(Emax)/2.5) + 2.5
                },
                linear = {
                  fEtmp <- function(E) 0
                  fE <- function(E) 0.8*(E-(Emax+Emin)/2) / ((Emax - Emin)/3.5) + 3
                },
                quadratic = {
                  fEtmp <- function(x){25*(dnorm(((2*((x-Emin)/(Emax-Emin)+0.18) - 1.1))))}
                  fE <- function(x) -fEtmp(x)+11
                }
                )



        eta.true <- fE(E.true) + gt(ttmp) - meangt
        eta_E.true <- fE(E.true)
        eta_other.true <- gt(ttmp) - meangt
        y.true <- sapply(eta.true, function(eta.) rnbinom(n = 1, size = theta, mu = exp(eta.)))

        dat.acmeDLNM <- data.frame(x1 = x1,
                                   x1.std = x1.std,
                                   x2 = x2,
                                   x2.std = x2.std,
                                   x3 = x3,
                                   x3.std = x3.std,
                                   t = t,
                                   y = c(rep(0,maxL), y.true))


        true.function <- list(fE = fE, Emax = Emax, Emin = Emin, fEtmp = fEtmp,
                              wl = wl, wl_de = wl_de)

        true.function$smooth <- function(x,var){
          if(var == "t") gt(x) - meangt
        }
        


        ### C1.2 fit models ############################################################
        
        start <- Sys.time()
        
        
        mod.acmeDLNM <- SIaceDLNM(formula = y~sX(t, x1.std+x2.std+x3.std),
                                smooth = ~ s(t, bs = "bs", k = 20),
                                dat = dat.acmeDLNM,
                                maxL = 14,
                                kw = 20,
                                verbose = FALSE,
                                eta = TRUE)
        

        time.acmeDLNM <- as.numeric(difftime(Sys.time(), start, units = "secs"))

        summ.acmeDLNM <- summary(mod.acmeDLNM, 
                                 l.eval = "discrete", 
                                 E.eval = seq(min(E.true, na.rm = TRUE), max(E.true, na.rm = TRUE), length.out = 500),
                                 plot = FALSE, true.function = true.function)
        

        index.acmeDLNM <- mod.acmeDLNM$index
        AIC.acmeDLNM <- mod.acmeDLNM$AIC$AIC
        index.acmeDLNM$true <- index.weight.ture
        
        acmeDLNM.eta_E.est <- mod.acmeDLNM$eta_E$est
        acmeDLNM.eta_E.ul <- mod.acmeDLNM$eta_E$ul
        acmeDLNM.eta_E.ll <- mod.acmeDLNM$eta_E$ll
        
        
        #### RETURN ###########
        out = list(para = c(lst),
                   acmeDLNM = list(eta = list(est = acmeDLNM.eta_E.est,
                                              ll = acmeDLNM.eta_E.ll,
                                              ul = acmeDLNM.eta_E.ul,
                                              eta_E.true = eta_E.true),
                                   index = index.acmeDLNM,
                                   wl = summ.acmeDLNM$est$wl,
                                   fE = summ.acmeDLNM$est$fE,
                                   gt = summ.acmeDLNM$est$smooth,
                                   opt = mod.acmeDLNM$opt,
                                   convergence = mod.acmeDLNM$opt$convergence,
                                   opttime = mod.acmeDLNM$opttime)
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
save.image(file = file.path(resultpath, "sim-SIaceDLNM-results-1.RData"))
rm(simresults1)

simresults2 <- mclapply(para_run_list2, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIaceDLNM-results-2.RData"))
rm(simresults2)

simresults3 <- mclapply(para_run_list3, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIaceDLNM-results-3.RData"))
rm(simresults3)

simresults4 <- mclapply(para_run_list4, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIaceDLNM-results-4.RData"))
rm(simresults4)

simresults5 <- mclapply(para_run_list5, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIaceDLNM-results-5.RData"))
rm(simresults5)

simresults6 <- mclapply(para_run_list6, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIaceDLNM-results-6.RData"))
rm(simresults6)

simresults7 <- mclapply(para_run_list7, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIaceDLNM-results-7.RData"))
rm(simresults7)

simresults8 <- mclapply(para_run_list8, run_lst, mc.preschedule = FALSE)
save.image(file = file.path(resultpath, "sim-SIaceDLNM-results-8.RData"))
rm(simresults8)

cat("DONE!!!")