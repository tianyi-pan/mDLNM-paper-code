## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(aceDLNMcppadBFGS)




region.choose <- "center"
response.type <- "mort_Pulm_count"
# response.type <- "mort_all_count"
# response.type <- "mort_cir_count"

# exposure.choose <- "PM25"
# exposure.choose <- "O3"
exposure.choose <- "NO2"


dataname <- file.path("data", paste0("NAPS_","PM25_O3_NO2", "_", response.type, "_data.RData"))
modelname <- file.path("results", paste0("NAPS_aceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))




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

     dat.fit$t <- dat.fit$date.num

     if(exposure.choose == "PM25") {
          dat.fit$x <- dat.fit$PM25
     } else if (exposure.choose == "O3") {
          dat.fit$x <- dat.fit$O3
     } else if (exposure.choose == "NO2") {
          dat.fit$x <- dat.fit$NO2
     }

     cat("Fit model: ", exposure.choose, ", response: ", response.type, "\n")
     
     
     results <- aceDLNM(formula = y~sX(t, x, by = CD),
                                   smooth = ~ s(temp, bs = "bs", k = 10) + 
                                             s(t, bs = "bs", k = 10) + 
                                             s(month, bs = "cc", k = 10) +
                                             s(CD, bs = "re"),
                                   fe.varying = ~ DOW,
                                   offset = ~ logpop,
                                   maxL = 14,
                                   kw = 10, kE = 20, 
                                   eta = TRUE,
                                   dat = dat.fit,
                                   verbose = TRUE)

     save.image(modelname)
     cat("Finish. Model: ", exposure.choose, ", response: ", response.type, "\n")
}

