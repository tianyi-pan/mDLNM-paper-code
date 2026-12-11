## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(mDLNM)
library(aceDLNMcppadBFGS)
library(ggplot2)

region.choose <- "center"
response.type.list <- c("mort_all_count", "mort_cir_count", "mort_Pulm_count")

for (response.type in response.type.list) {
     ## single exposure
     for (exposure.choose in c("PM25", "O3", "NO2")) {
          ### single-exposure ACE-DLNM
         load(file.path("results", paste0("NAPS_aceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData")))
         

          summ_data_name <- file.path("summary", paste0("NAPS_aceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_-0.1.RData"))
          if(!file.exists(summ_data_name)) {
               cat("   Processing delta ", summ_data_name, "\n")

               dat.fit.c <- dat.fit
               c <- -0.1
               dat.fit.c$x <- dat.fit$x * (1 + c)

               eta.aceDLNM <- predict(results, dat = dat.fit)
               eta.c.aceDLNM <- predict(results, dat = dat.fit.c)

               total.aceDLNM.sample <- rowSums(exp(eta.aceDLNM$sample))
               total.c.aceDLNM.sample <- rowSums(exp(eta.c.aceDLNM$sample))

               estimand.aceDLNM.sample <- 1 - total.c.aceDLNM.sample / total.aceDLNM.sample

               estimand.aceDLNM <- data.frame(
                    Exposure = exposure.choose,
                    Estimate = 1 -
                         sum(exp(eta.c.aceDLNM$eta$est)) /
                         sum(exp(eta.aceDLNM$eta$est)),
                    LL = unname(quantile(estimand.aceDLNM.sample, 0.025)),
                    UL = unname(quantile(estimand.aceDLNM.sample, 0.975))
               )

               print(estimand.aceDLNM)
               save(estimand.aceDLNM, estimand.aceDLNM.sample,
                    file = summ_data_name)
               cat("finished: ", summ_data_name, "\n")
          }

          
          ### single-exposure DRF-DLNM
          load(file.path("results", paste0("NAPS_drfDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData")))
          
          summ_data_name <- file.path("summary", paste0("NAPS_drfDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_-0.1.RData"))
          if(!file.exists(summ_data_name)) {
               dat.fit.c <- dat.fit
               c <-  -0.1
               Q.c <- Q * (1 + c)
               cb.c <- dlnm::crossbasis(
                    Q.c,
                    lag = attr(cb, "lag"),
                    argvar = attr(cb, "argvar"),
                    arglag = attr(cb, "arglag")
               )

               dat.fit$cb <- cb
               dat.fit.c$cb <- cb.c

               lpmatrix.c <- predict(DRFDLNM.results, newdata = dat.fit.c, type = "lpmatrix")
               lpmatrix <- predict(DRFDLNM.results, newdata = dat.fit, type = "lpmatrix")

               
               DRFDLNM.beta.sample <- MASS::mvrnorm(n = 1000, mu = coef(DRFDLNM.results), Sigma = vcov(DRFDLNM.results))

               eta.c.drfDLNM <- list(
                    eta = c(lpmatrix.c %*% DRFDLNM.results$coefficients) + dat.fit.c$logpop,
                    sample = t(sweep(tcrossprod(lpmatrix.c, DRFDLNM.beta.sample),
                                     1, dat.fit.c$logpop, "+"))
               )
               eta.drfDLNM <- list(
                    eta = c(lpmatrix %*% DRFDLNM.results$coefficients) + dat.fit$logpop,
                    sample = t(sweep(tcrossprod(lpmatrix, DRFDLNM.beta.sample),
                                     1, dat.fit$logpop, "+"))
               )
               save(eta.c.drfDLNM, eta.drfDLNM, file = summ_data_name)
               cat("finished: ", summ_data_name, "\n")
          }
     }

     ## additive DLM
     modelname <- file.path("results", paste0("NAPS_DLMadditive_maxL14_",region.choose, "_", response.type, ".RData"))
     model.data <- new.env()
     load(modelname, envir = model.data)
     DLMadditive.results <- model.data$DLMadditive.results
     dat.fit <- model.data$dat.fit
     dat.fit$cb1 <- model.data$cb1
     dat.fit$cb2 <- model.data$cb2
     dat.fit$cb3 <- model.data$cb3

     lpmatrix <- predict(DLMadditive.results, newdata = dat.fit, type = "lpmatrix", na.action = na.pass)
     keep <- complete.cases(lpmatrix, dat.fit$logpop)
     lpmatrix <- lpmatrix[keep, , drop = FALSE]
     logpop <- dat.fit$logpop[keep]
     DLM.beta.sample <- MASS::mvrnorm(n = 1000,
                                    mu = coef(DLMadditive.results),
                                    Sigma = vcov(DLMadditive.results))

     total.DLM <- sum(exp(c(lpmatrix %*% coef(DLMadditive.results)) + logpop))
     total.DLM.sample <- numeric(1000)
     for (ri in 1:1000) {
          total.DLM.sample[ri] <- sum(exp(c(lpmatrix %*% DLM.beta.sample[ri, ]) + logpop))
     }

     for (case in c(1,2,3,4)) {
          if(case==1) {
               c1 <- -0.1; c2 <- 0; c3 <- 0
          } else if(case==2) {
               c1 <- 0; c2 <- -0.1; c3 <- 0
          } else if (case==3) {
               c1 <- 0; c2 <- 0; c3 <- -0.1
          } else if (case==4) {
               c1 <- -0.1; c2 <- -0.1; c3 <- -0.1
          }

          summ_data_name <- file.path("summary", paste0("NAPS_DLMadditive_maxL14_",region.choose, "_", response.type, "_", c1, "_", c2, "_", c3, ".RData"))
          if(!file.exists(summ_data_name)) {
               dat.fit.c <- dat.fit
               ## The exposure bases in DLMadditive.R are linear.
               dat.fit.c$cb1 <- model.data$cb1 * (1 + c1)
               dat.fit.c$cb2 <- model.data$cb2 * (1 + c2)
               dat.fit.c$cb3 <- model.data$cb3 * (1 + c3)
               lpmatrix.c <- predict(DLMadditive.results, newdata = dat.fit.c, type = "lpmatrix", na.action = na.pass)
               lpmatrix.c <- lpmatrix.c[keep, , drop = FALSE]

               total.c.DLM <- sum(exp(c(lpmatrix.c %*% coef(DLMadditive.results)) + logpop))
               total.c.DLM.sample <- numeric(1000)
               for (ri in 1:1000) {
                    total.c.DLM.sample[ri] <- sum(exp(c(lpmatrix.c %*% DLM.beta.sample[ri, ]) + logpop))
               }

               estimand.DLM.sample <- 1 - total.c.DLM.sample / total.DLM.sample
               estimand.DLM <- data.frame(
                    Estimate = 1 - total.c.DLM / total.DLM,
                    LL = unname(quantile(estimand.DLM.sample, 0.025)),
                    UL = unname(quantile(estimand.DLM.sample, 0.975))
               )
               print(estimand.DLM)
               save(estimand.DLM, estimand.DLM.sample, file = summ_data_name)
               cat("finished: ", summ_data_name, "\n")
          }
     }

     

     ## GAM with different windows
     for (window in 1:15) {
          modelname <- file.path("results", paste0("NAPS_GAM_window",window,"_",region.choose, "_", response.type, ".RData"))
          model.data <- new.env()
          load(modelname, envir = model.data)

          GAM.results <- model.data$GAM.results
          dat.fit <- model.data$dat.fit
          dat.fit$x1.avg <- model.data$x1.avg
          dat.fit$x2.avg <- model.data$x2.avg
          dat.fit$x3.avg <- model.data$x3.avg

          for (case in c(1,2,3,4)) {
               if(case==1) {
                    c1 <- -0.1; c2 <- 0; c3 <- 0
               } else if(case==2) {
                    c1 <- 0; c2 <- -0.1; c3 <- 0
               } else if(case==3) {
                    c1 <- 0; c2 <- 0; c3 <- -0.1
               } else if(case==4) {
                    c1 <- -0.1; c2 <- -0.1; c3 <- -0.1
               }

               summ_data_name <- file.path("summary", paste0("NAPS_GAM_window",window,"_",region.choose, "_", response.type, "_", c1, "_", c2, "_", c3, ".RData"))
               if(!file.exists(summ_data_name)) {
                    dat.fit.c <- dat.fit
                    dat.fit.c$x1.avg <- dat.fit$x1.avg * (1 + c1)
                    dat.fit.c$x2.avg <- dat.fit$x2.avg * (1 + c2)
                    dat.fit.c$x3.avg <- dat.fit$x3.avg * (1 + c3)

                    lpmatrix.c <- predict(GAM.results, newdata = dat.fit.c, type = "lpmatrix")
                    lpmatrix <- predict(GAM.results, newdata = dat.fit, type = "lpmatrix")


                    GAM.beta.sample <- MASS::mvrnorm(
                         n = 1000,
                         mu = coef(GAM.results),
                         Sigma = vcov(GAM.results)
                    )

                    eta.c.GAM <- list(
                         eta = c(lpmatrix.c %*% GAM.results$coefficients) + dat.fit.c$logpop,
                         sample = t(sweep(
                              tcrossprod(lpmatrix.c, GAM.beta.sample),
                              1, dat.fit.c$logpop, "+"
                         ))
                    )

                    eta.GAM <- list(
                         eta = c(lpmatrix %*% GAM.results$coefficients) + dat.fit$logpop,
                         sample = t(sweep(
                              tcrossprod(lpmatrix, GAM.beta.sample),
                              1, dat.fit$logpop, "+"
                         ))
                    )

                    save(eta.c.GAM, eta.GAM, file = summ_data_name)
                    cat("finished: ", summ_data_name, "\n")
               }
          }
     }


     ## BKMR-DLM Toronto 2011--2015: CD3520last5-bkmr-dlm-ns.R
     year_use <- c(2011, 2012, 2013, 2014, 2015)
     modelname <- file.path("results", paste0("NAPS_bkmrdlm_ns_", paste0(year_use, collapse=""), 10000, "_", "CD3520", "_maxL14_",region.choose, "_", response.type, "_", "PM25_O3_NO2", ".RData"))
     summ_data_name <- file.path("summary", sub("\\.RData$", "_-0.1.RData", basename(modelname)))
     if(!file.exists(summ_data_name)) {
          cat("starting: ", summ_data_name, "\n")
          source("otherfunctions/predictXnew.R")
          model.data <- new.env()
          load(modelname, envir = model.data)
          mod.bkmr <- model.data$fit
          x.bkmr <- model.data$x.list
          dat.use <- model.data$dat.use
          c <- -0.1

          h.bkmr <- predictXnew(mod.bkmr, x.bkmr)
          zbeta.bkmr <- mod.bkmr$beta %*% t(mod.bkmr$z)
          mu.bkmr <- h.bkmr + zbeta.bkmr

          ## This CD3520 fit predicts rates per million; convert to expected counts.
          pop.weight <- exp(dat.use$logpop) / 1000000
          mu.bkmr <- sweep(mu.bkmr, 2, pop.weight, "*")

          estimand.bkmrdlm.sample <- matrix(NA_real_, nrow(mu.bkmr), 4)
          colnames(estimand.bkmrdlm.sample) <- c("PM25", "O3", "NO2", "Overall")
          estimand.bkmrdlm <- data.frame(
               Exposure = c("PM25", "O3", "NO2", "Overall"),
               Estimate = NA_real_, LL = NA_real_, UL = NA_real_
          )

          for (case in c(1,2,3,4)) {
               xc.bkmr <- x.bkmr
               changed <- if(case==4) 1:3 else case
               for (j in changed) {
                    xc.bkmr[[j]] <- x.bkmr[[j]] * (1 + c)
               }

               hc.bkmr <- predictXnew(mod.bkmr, xc.bkmr)
               muc.bkmr <- hc.bkmr + zbeta.bkmr
               muc.bkmr <- sweep(muc.bkmr, 2, pop.weight, "*")

               par.sample.bkmr <- rowSums(muc.bkmr) / rowSums(mu.bkmr)
               par.est.bkmr <- sum(colMeans(muc.bkmr)) / sum(colMeans(mu.bkmr))

               estimand.bkmrdlm.sample[, case] <- 1 - par.sample.bkmr
               estimand.bkmrdlm$Estimate[case] <- 1 - par.est.bkmr
               estimand.bkmrdlm$LL[case] <- quantile(estimand.bkmrdlm.sample[, case], 0.025)
               estimand.bkmrdlm$UL[case] <- quantile(estimand.bkmrdlm.sample[, case], 0.975)
          }
          print(estimand.bkmrdlm)
          save(estimand.bkmrdlm, estimand.bkmrdlm.sample, file = summ_data_name)
          cat("finished: ", summ_data_name, "\n")
     }


     ## BKMR-DLM Toronto 2011--2015: CD3520last5-bkmr-dlm-ns-df5.R
     year_use <- c(2011, 2012, 2013, 2014, 2015)
     modelname <- file.path("results", paste0("NAPS_bkmrdlm_ns_df5_", paste0(year_use, collapse=""), 10000, "_", "CD3520", "_maxL14_",region.choose, "_", response.type, "_", "PM25_O3_NO2", ".RData"))
     summ_data_name <- file.path("summary", sub("\\.RData$", "_-0.1.RData", basename(modelname)))
     if(!file.exists(summ_data_name)) {
          source("otherfunctions/predictXnew.R")
          cat("starting: ", summ_data_name, "\n")
          model.data <- new.env()
          load(modelname, envir = model.data)
          mod.bkmr <- model.data$fit
          x.bkmr <- model.data$x.list
          dat.use <- model.data$dat.use
          c <- -0.1


          h.bkmr <- predictXnew(mod.bkmr, x.bkmr)
          zbeta.bkmr <- mod.bkmr$beta %*% t(mod.bkmr$z)
          mu.bkmr <- h.bkmr + zbeta.bkmr

          ## This CD3520 fit predicts rates per million; convert to expected counts.
          pop.weight <- exp(dat.use$logpop) / 1000000
          mu.bkmr <- sweep(mu.bkmr, 2, pop.weight, "*")

          estimand.bkmrdlm.sample <- matrix(NA_real_, nrow(mu.bkmr), 4)
          colnames(estimand.bkmrdlm.sample) <- c("PM25", "O3", "NO2", "Overall")
          estimand.bkmrdlm <- data.frame(
               Exposure = c("PM25", "O3", "NO2", "Overall"),
               Estimate = NA_real_, LL = NA_real_, UL = NA_real_
          )

          for (case in c(1,2,3,4)) {
               xc.bkmr <- x.bkmr
               changed <- if(case==4) 1:3 else case
               for (j in changed) {
                    xc.bkmr[[j]] <- x.bkmr[[j]] * (1 + c)
               }

               hc.bkmr <- predictXnew(mod.bkmr, xc.bkmr)
               muc.bkmr <- hc.bkmr + zbeta.bkmr
               muc.bkmr <- sweep(muc.bkmr, 2, pop.weight, "*")

               par.sample.bkmr <- rowSums(muc.bkmr) / rowSums(mu.bkmr)
               par.est.bkmr <- sum(colMeans(muc.bkmr)) / sum(colMeans(mu.bkmr))

               estimand.bkmrdlm.sample[, case] <- 1 - par.sample.bkmr
               estimand.bkmrdlm$Estimate[case] <- 1 - par.est.bkmr
               estimand.bkmrdlm$LL[case] <- quantile(estimand.bkmrdlm.sample[, case], 0.025)
               estimand.bkmrdlm$UL[case] <- quantile(estimand.bkmrdlm.sample[, case], 0.975)
          }
          print(estimand.bkmrdlm)
          save(estimand.bkmrdlm, estimand.bkmrdlm.sample, file = summ_data_name)
          cat("finished: ", summ_data_name, "\n")
     }


     ## aBKMR: abkmr-eff.R
     for (window in 1:15) {
          modelname <- file.path("results", paste0("NAPS_abkmr_eff_window", window, "_", 50, "_", 10000, "_", "all", "_maxL14_",region.choose, "_", response.type, "_", "PM25_O3_NO2", ".RData"))

          summ_data_name <- file.path("summary", sub("\\.RData$", "_-0.1.RData", basename(modelname)))
          if(!file.exists(summ_data_name)) {
               model.data <- new.env()
               load(modelname, envir = model.data)
               fit <- model.data$fit
               dat.use <- model.data$dat.use
               pop.weight <- exp(dat.use$logpop) / 1000000
               Z <- fit$Z
               X <- fit$X
               n <- nrow(Z)
               c <- -0.1

               exposure.mean <- c(model.data$PM25.mean, model.data$O3.mean, model.data$NO2.mean)
               exposure.sd <- c(model.data$PM25.sd, model.data$O3.sd, model.data$NO2.sd)

               sel <- seq(floor(fit$iter / 2) + 1, fit$iter)
               if(length(sel) > 1000) {
                    sel <- sel[round(seq(1, length(sel), length.out = 1000))]
               }

               Znew <- Z
               Xnew <- X
               for (case in c(1,2,3,4)) {
                    changed <- if(case==4) 1:3 else case
                    Z.c <- Z
                    for (j in changed) {
                         exposure.avg <- Z[, j] * exposure.sd[j] + exposure.mean[j]
                         Z.c[, j] <- (exposure.avg * (1 + c) - exposure.mean[j]) / exposure.sd[j]
                    }
                    Znew <- rbind(Znew, Z.c)
                    Xnew <- rbind(Xnew, X)
               }

               ## SamplePred returns h + X beta, with draws in rows.
               source("otherfunctions/SamplePred-new.R")
               cat("starting SamplePred\n")
               mu.abkmr <- SamplePred.new(fit, Znew = Znew, Xnew = Xnew, sel = sel)
               cat("finished SamplePred\n")

               ## Convert the fitted mortality rates per million to expected counts.
               total.abkmr.sample <- c(mu.abkmr[, 1:n, drop = FALSE] %*% pop.weight)
               total.c.abkmr.sample <- matrix(NA_real_, length(sel), 4)
               for (case in c(1,2,3,4)) {
                    total.c.abkmr.sample[, case] <- c(
                         mu.abkmr[, case * n + (1:n), drop = FALSE] %*% pop.weight
                    )
               }

               estimand.abkmr.sample <- 1 - sweep(total.c.abkmr.sample, 1, total.abkmr.sample, "/")
               colnames(estimand.abkmr.sample) <- c("PM25", "O3", "NO2", "Overall")
               estimand.abkmr <- data.frame(
                    Exposure = c("PM25", "O3", "NO2", "Overall"),
                    Estimate = 1 - colMeans(total.c.abkmr.sample) / mean(total.abkmr.sample),
                    LL = NA_real_, UL = NA_real_
               )
               for (case in c(1,2,3,4)) {
                    estimand.abkmr$LL[case] <- quantile(estimand.abkmr.sample[, case], 0.025)
                    estimand.abkmr$UL[case] <- quantile(estimand.abkmr.sample[, case], 0.975)
               }
               print(estimand.abkmr)
               save(estimand.abkmr, estimand.abkmr.sample, file = summ_data_name)
               cat("finished: ", summ_data_name, "\n")
          }
     }


     ## Added df5 models: use each fit's saved covariate design.
     ## aBKMR df5: abkmr-eff-df5.R
     for (window in 1:15) {
          modelname <- file.path("results", paste0("NAPS_abkmr_eff_df5_window", window, "_", 50, "_", 10000, "_", "all", "_maxL14_",region.choose, "_", response.type, "_", "PM25_O3_NO2", ".RData"))

          summ_data_name <- file.path("summary", sub("\\.RData$", "_-0.1.RData", basename(modelname)))
          if(!file.exists(summ_data_name)) {
               model.data <- new.env()
               load(modelname, envir = model.data)
               fit <- model.data$fit
               dat.use <- model.data$dat.use
               pop.weight <- exp(dat.use$logpop) / 1000000
               Z <- fit$Z
               X <- fit$X
               n <- nrow(Z)
               c <- -0.1


               exposure.mean <- c(model.data$PM25.mean, model.data$O3.mean, model.data$NO2.mean)
               exposure.sd <- c(model.data$PM25.sd, model.data$O3.sd, model.data$NO2.sd)


               sel <- seq(floor(fit$iter / 2) + 1, fit$iter)
               if(length(sel) > 1000) {
                    sel <- sel[round(seq(1, length(sel), length.out = 1000))]
               }


               Znew <- Z
               Xnew <- X
               for (case in c(1,2,3,4)) {
                    changed <- if(case==4) 1:3 else case
                    Z.c <- Z
                    for (j in changed) {
                         ## Reduce the original exposure average, then standardize as in fitting.
                         exposure.avg <- Z[, j] * exposure.sd[j] + exposure.mean[j]
                         Z.c[, j] <- (exposure.avg * (1 + c) - exposure.mean[j]) / exposure.sd[j]
                    }
                    Znew <- rbind(Znew, Z.c)
                    Xnew <- rbind(Xnew, X)
               }

               ## SamplePred returns h + X beta, with draws in rows.
               source("otherfunctions/SamplePred-new.R")
               cat("starting SamplePred\n")
               mu.abkmr <- SamplePred.new(fit, Znew = Znew, Xnew = Xnew, sel = sel)
               cat("finished SamplePred\n")

               ## Convert the fitted mortality rates per million to expected counts.
               total.abkmr.sample <- c(mu.abkmr[, 1:n, drop = FALSE] %*% pop.weight)
               total.c.abkmr.sample <- matrix(NA_real_, length(sel), 4)
               for (case in c(1,2,3,4)) {
                    total.c.abkmr.sample[, case] <- c(
                         mu.abkmr[, case * n + (1:n), drop = FALSE] %*% pop.weight
                    )
               }

               estimand.abkmr.sample <- 1 - sweep(total.c.abkmr.sample, 1, total.abkmr.sample, "/")
               colnames(estimand.abkmr.sample) <- c("PM25", "O3", "NO2", "Overall")
               estimand.abkmr <- data.frame(
                    Exposure = c("PM25", "O3", "NO2", "Overall"),
                    Estimate = 1 - colMeans(total.c.abkmr.sample) / mean(total.abkmr.sample),
                    LL = NA_real_, UL = NA_real_
               )
               for (case in c(1,2,3,4)) {
                    estimand.abkmr$LL[case] <- quantile(estimand.abkmr.sample[, case], 0.025)
                    estimand.abkmr$UL[case] <- quantile(estimand.abkmr.sample[, case], 0.975)
               }
               print(estimand.abkmr)
               save(estimand.abkmr, estimand.abkmr.sample, file = summ_data_name)
               cat("finished: ", summ_data_name, "\n")
          }
     }



}


