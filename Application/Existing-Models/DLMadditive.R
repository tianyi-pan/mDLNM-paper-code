## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)



library(dlnm); library(splines); library(tsModel) ## libraries for DRF-DLNM (Gasparrini et.al. 2017)


region.choose <- "center"



# response.type <- "mort_all_count"
# response.type <- "mort_cir_count"
response.type <- "mort_Pulm_count"


dataname <- file.path("data", paste0("NAPS_","PM25_O3_NO2", "_", response.type, "_data.RData"))
modelname <- file.path("results", paste0("NAPS_DLMadditive_maxL14_",region.choose, "_", response.type, ".RData"))




cat(modelname, "\n")
if(file.exists(dataname)) {
     cat("Load data")
     load(file = dataname)
}






### fit model
if(file.exists(modelname)) {
     cat("Load model data")
     load(modelname)
     
} else {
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

     dat.fit$t <- dat.fit$date.num

     cat("Fit model... response: ", response.type, "\n")
     

     
     get_cb <- function(exposure.choose) {
          if(exposure.choose == "PM25") {
               dat.fit$x <- dat.fit$PM25
          } else if (exposure.choose == "O3") {
               dat.fit$x <- dat.fit$O3
          } else if (exposure.choose == "NO2") {
               dat.fit$x <- dat.fit$NO2
          }


          cd.list <- unique(dat.fit$CD)
          Q <- list()
          idx <- list()
          for (cd in cd.list) {
               cd_idx <- which(dat.fit$CD == cd)
               
               # Calculate lags for this specific CD
               Q_cd <- Lag(dat.fit$x[cd_idx], 0:14)
               
               # Remove first 14 rows for this CD because of NA. 
               if (nrow(Q_cd) > 14) {
                    Q_cd <- Q_cd[-(1:14), ]
               }
               
               Q[[cd]] <- Q_cd
               idx[[cd]] <- cd_idx[-(1:14)]
          }
          Q <- do.call(rbind, Q)
          idx <- do.call(c, idx)

          # DLM. linear model.
          cb <- crossbasis(Q,lag=c(0,14),argvar=list(fun='lin'),
                                   arglag=list(fun='ps', df=9)) 
          cbPen <- cbPen(cb)

          return(list(idx = idx, cb = cb, cbPen = cbPen))
     }
     
     cb1.list <- get_cb("PM25")
     cb2.list <- get_cb("O3")
     cb3.list <- get_cb("NO2")

     cb1 <- cb1.list$cb; cbPen1 <- cb1.list$cbPen
     cb2 <- cb2.list$cb; cbPen2 <- cb2.list$cbPen
     cb3 <- cb3.list$cb; cbPen3 <- cb3.list$cbPen

     dat.fit <- dat.fit[cb1.list$idx, ]
     dat.fit$CD <- factor(dat.fit$CD)
     

     start.time <- Sys.time()
     DLMadditive.results <- bam(y ~ cb1 + cb2 + cb3 + 
                              s(temp, bs = "bs", k = 10) + 
                              s(t, bs = "bs", k = 10) + 
                              s(month, bs = "cc", k = 10) +
                              s(CD, bs = "re") + 
                              DOW + 
                              offset(logpop),
                         data = dat.fit,
                         family = nb(),
                         method = 'REML',
                         paraPen = list(cb1 = cbPen1,
                                        cb2 = cbPen2,
                                        cb3 = cbPen3))

     end.time <- Sys.time()
     runtime <- end.time - start.time
     save.image(modelname)
     cat("Finish. DLMadditive Model... response: ", response.type, "\n")
     cat("Runtime: ", as.numeric(runtime, units = "mins"), "\n")
}

