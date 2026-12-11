## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(mDLNM)

library(regimes)
library(tsModel)


region.choose <- "center"



niter <- 10000

CDfit <- "CD3520"
year_use <- c(2011, 2012, 2013, 2014, 2015)



# response.type <- "mort_all_count"
# response.type <- "mort_cir_count"
response.type <- "mort_Pulm_count"


exposure.choose <- "PM25_O3_NO2"
dataname <- file.path("data", paste0("NAPS_",exposure.choose, "_", response.type, "_data.RData"))
modelname <- file.path("results", paste0("NAPS_bkmrdlm_ns_", paste0(year_use, collapse=""), niter, "_", CDfit, "_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))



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
     



     cat("process data for bkrm-dlm\n")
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

     # sum(is.na(dat.fit$y))
     # sum(is.na(dat.fit$PM25))
                    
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
     dat.fit$x1 <- dat.fit$PM25
     dat.fit$x2 <- dat.fit$O3
     dat.fit$x3 <- dat.fit$NO2
     dat.fit$t <- dat.fit$date.num

     dat.fit$year <- year(dat.fit$date)



     dat.fit <- filter(dat.fit, year %in% year_use)

     X1_list <- list()
     X2_list <- list()
     X3_list <- list()
     idx <- list()
     if(CDfit == "all") cd.list <- unique(dat.fit$CD)
     if(CDfit != "all") cd.list <- CDfit
     
     for (cd in cd.list) {
          cd_idx <- which(dat.fit$CD == cd)
          
          # Calculate lags for this specific CD
          x1_lagged <- Lag(dat.fit$x1[cd_idx], 0:14)
          x2_lagged <- Lag(dat.fit$x2[cd_idx], 0:14)
          x3_lagged <- Lag(dat.fit$x3[cd_idx], 0:14)
          
          # Remove first 14 rows for this CD because of NA. 
          if (nrow(x1_lagged) > 14) {
               x1_lagged <- x1_lagged[-(1:14), ]
               x2_lagged <- x2_lagged[-(1:14), ]
               x3_lagged <- x3_lagged[-(1:14), ]
          }
          
          X1_list[[cd]] <- x1_lagged
          X2_list[[cd]] <- x2_lagged
          X3_list[[cd]] <- x3_lagged
          idx[[cd]] <- cd_idx[-(1:14)]
     }

     X1 <- do.call(rbind, X1_list)
     X2 <- do.call(rbind, X2_list)
     X3 <- do.call(rbind, X3_list)
     idx <- do.call(c, idx)
     
     
     x.list <- list(X1 = X1, X2 = X2, X3 = X3)
     dat.use <- dat.fit[idx, ]

     

     ## get the design matrix for the covariates
     dat.use$CD <- as.factor(dat.use$CD)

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

     Z <- gam_setup$X
     Z <- Z[, colnames(Z) != "(Intercept)", drop = FALSE]

     Y <- 1000000 * dat.use$y / exp(dat.use$logpop) # convert to rate per million

     cat("Fit model for year", year_use, "with", niter, "iterations ... \n", "CDfit:", CDfit, "\n", "number of observations: ", nrow(dat.use), "\n")

     start.time <- Sys.time()
     fit <- bkmrdlm(y = Y,
                    x = x.list,
                    z = Z,
                    niter = niter,
                    basis.opts = list(type = "ns", df = 4), # recommended in the BKMR-DLM paper (Wilson et al 2022). 
                    gaussian = FALSE,
                    polydegree = 2)

     
     end.time <- Sys.time()
     runtime <- end.time - start.time
     cat("Time taken: ", as.numeric(runtime, units = "mins"), "\n")
     
     save.image(file = modelname)
     
     cat("Finish. \n")
}


