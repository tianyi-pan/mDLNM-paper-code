## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(mDLNM)


library(tsModel)


Sys.setenv(RETICULATE_PYTHON = "/usr/bin/python3")
library(aBKMR)

region.choose <- "center"


CDfit <- "all"
niter <- 10000
nd.use <- 50

# response.type <- "mort_all_count"
# response.type <- "mort_cir_count"
response.type <- "mort_Pulm_count"




for (window in 1:15) { 

exposure.choose <- "PM25_O3_NO2"
dataname <- file.path("data", paste0("NAPS_",exposure.choose, "_", response.type, "_data.RData"))
modelname <- file.path("results", paste0("NAPS_abkmr_eff_window", window, "_", nd.use, "_", niter, "_", CDfit, "_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))



cat(modelname, "\n")
if(file.exists(dataname)) {
     cat("Load data")
     load(file = dataname)
} else {
     stop("Data file does not exist: ", dataname)
}







### fit model
if(file.exists(modelname)) {
     cat("Load model data")
     load(modelname)
} else {
     
     cat("process data for abkrm\n")
     dat.fit <- filter(dat.fit.all, region == region.choose)
     
     
     
     starting.date <- as.Date("2001-01-01")
     
     dat.fit <- filter(dat.fit, (date >= starting.date))
     dat.fit$date.num <- as.numeric(difftime(dat.fit$date, starting.date, units = "days"))
     
     cat("max date num: ", max(dat.fit$date.num) + starting.date, "\n")

     if(response.type %in% c("mort_all_count", "mort_cir_count", "mort_Pulm_count")) {
          dat.fit <- filter(dat.fit, (date <= as.Date("2015-12-31")))
     }
     
     
     
     dat.fit <- dat.fit %>% mutate(y = replace_na(y, 0))


     cat(length(as.character(unique(dat.fit$CD))), " CDs: \n")
     cat(as.character(unique(dat.fit$CD)), "\n")

                    
     PM25.mean <- mean(dat.fit$PM25)
     PM25.sd <- sd(dat.fit$PM25)
     dat.fit$PM25.std <- (dat.fit$PM25 - PM25.mean)/PM25.sd
     O3.mean <- mean(dat.fit$O3)
     O3.sd <- sd(dat.fit$O3)
     dat.fit$O3.std <- (dat.fit$O3 - O3.mean)/O3.sd
     NO2.mean <- mean(dat.fit$NO2)
     NO2.sd <- sd(dat.fit$NO2)
     dat.fit$NO2.std <- (dat.fit$NO2 - NO2.mean)/NO2.sd


     dat.fit$CD <- as.character(dat.fit$CD)     
     dat.fit$x1 <- dat.fit$PM25.std
     dat.fit$x2 <- dat.fit$O3.std
     dat.fit$x3 <- dat.fit$NO2.std
     dat.fit$t <- dat.fit$date.num



     

     idx <- list()
     if(CDfit == "all") cd.list <- unique(dat.fit$CD)
     if(CDfit != "all") cd.list <- CDfit
     
     for (cd in cd.list) {
          cd_idx <- which(dat.fit$CD == cd)
          idx[[cd]] <- cd_idx
     }

     idx <- do.call(c, idx)
     
     dat.use <- dat.fit[idx, ]


     

     cd.list <- unique(dat.use$CD)
     Q.x1 <- list()
     Q.x2 <- list()
     Q.x3 <- list()
     idx <- list()
     for (cd in cd.list) {
          cd_idx <- which(dat.use$CD == cd)
          # Calculate lags for this specific CD
          Q_cd.x1 <- Lag(dat.use$x1[cd_idx], seq(0, window-1))
          Q_cd.x2 <- Lag(dat.use$x2[cd_idx], seq(0, window-1))
          Q_cd.x3 <- Lag(dat.use$x3[cd_idx], seq(0, window-1))
          if(window == 1) {
               Q_cd.x1 <- matrix(Q_cd.x1, ncol = 1)
               Q_cd.x2 <- matrix(Q_cd.x2, ncol = 1)
               Q_cd.x3 <- matrix(Q_cd.x3, ncol = 1)
          } else {
               Q_cd.x1 <- Q_cd.x1[-seq_len(window-1), , drop = FALSE]
               Q_cd.x2 <- Q_cd.x2[-seq_len(window-1), , drop = FALSE]
               Q_cd.x3 <- Q_cd.x3[-seq_len(window-1), , drop = FALSE]
               cd_idx <- cd_idx[-seq_len(window-1)]
          }
          
          Q.x1[[cd]] <- Q_cd.x1
          Q.x2[[cd]] <- Q_cd.x2
          Q.x3[[cd]] <- Q_cd.x3
          idx[[cd]] <- cd_idx
     }
     x1.avg <- rowMeans(do.call(rbind, Q.x1), na.rm = TRUE)
     x2.avg <- rowMeans(do.call(rbind, Q.x2), na.rm = TRUE)
     x3.avg <- rowMeans(do.call(rbind, Q.x3), na.rm = TRUE)
     idx <- do.call(c, idx)
     
     
     dat.use <- dat.use[idx, ]
     dat.use$CD <- factor(dat.use$CD)


     
     if(length(unique(dat.use$CD)) == 1) {
          gam_setup <- gam(y ~ s(temp, bs = "bs", k = 10) + 
                      s(t, bs = "bs", k = 10) + 
                      s(month, bs = "cc", k = 10) +
                      DOW, 
                  data = dat.use, 
                  fit = FALSE)
     } else {
          gam_setup <- gam(y ~ s(temp, bs = "bs", k = 10) + 
                      s(t, bs = "bs", k = 10) + 
                      s(month, bs = "cc", k = 10) +
                      CD + 
                      DOW, 
                  data = dat.use, 
                  fit = FALSE)
     }

     Covariates <- gam_setup$X
     Covariates <- Covariates[, colnames(Covariates) != "(Intercept)", drop = FALSE]

     Y <- 1000000 * dat.use$y / exp(dat.use$logpop) # convert to rate per million

     Exposures <- cbind(x1.avg, x2.avg, x3.avg)
     

     cat("Fit A-BKMR with window", window, "and", niter, "iterations ... \n", "CDfit:", CDfit, "\n", "number of observations: ", nrow(dat.use), "\n")

     
     k_id = sam_py_r(R = round(Exposures, 4), nd = nd.use, num_nn = 100, w = TRUE)
     
     start.time <- Sys.time()
     fit <- a_kmbayes(y = Y,
                      X = Covariates,
                      Z = Exposures,
                      knots = Exposures[k_id,],
                      iter = niter)
     end.time <- Sys.time()
     runtime <- end.time - start.time
     cat("Time taken: ", as.numeric(runtime, units = "mins"), "\n")
     
     save.image(file = modelname)
     
     cat("Finish: A-BKMR fit", modelname, "\n")
}


}