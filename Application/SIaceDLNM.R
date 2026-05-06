## fit model for the 24 CDs in Canada

## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(mDLNM)




region.choose <- "center"
response.type <- "mort_Pulm_count"


# mort_all_count
# mort_cir_count
# mort_Pulm_count



exposure.choose <- "PM25_O3_NO2"


dataname <- file.path("data", paste0("NAPS_",exposure.choose, "_", response.type, "_data.RData"))
modelname <- file.path("results", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
modelname_tmp <- file.path("results", paste0("tmp_NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))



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
     next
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
     dat.fit$x1 <- dat.fit$PM25.std
     dat.fit$x2 <- dat.fit$O3.std
     dat.fit$x3 <- dat.fit$NO2.std
     dat.fit$t <- dat.fit$date.num


     cat("Fit model ... \n")
     
     results <- SIaceDLNM(formula = y~sX(t, x1+x2+x3, by = CD),
               smooth = ~ s(temp, bs = "bs", k = 10) + 
                          s(t, bs = "bs", k = 10) + 
                          s(month, bs = "cc", k = 10) +
                          s(CD, bs = "re"),
               fe.varying = ~ DOW,
               offset = ~ logpop,
               maxL = 14,
               kw = 10, kE = 30, 
               ifAIC = TRUE,
               marginalAIC = FALSE,
               ifNCV = TRUE,
               NCV.nthreads = 120,
               tmp.file = modelname_tmp,
               eta = TRUE,
               dat = dat.fit,
               verbose = TRUE)

     # save.image(modelname)
     cat("Finish model. \n")
}




if(TRUE) {



if(is.null(results$AIC)) {
     cat("Start AIC \n")
     AICresults <- AIC(results, verbose = TRUE, marginalAIC = FALSE)
     results$AIC <- AICresults
     save.image(modelname)
     cat("Finish AIC")
}




if(is.null(results$NCVresults)) {
     cat("Start NCV \n")
     NCVresults <- NCV(results, NCV.nthreads = 120, verbose = TRUE)
     results$NCVresults <- NCVresults
     save.image(modelname)
     cat("Finish NCV \n")
}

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

     summ_data_name <- file.path("summary", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, ".RData"))
     if(!file.exists(summ_data_name)) {
          cat("   Processing delta ", summ_data_name, "\n")

          dat.fit.c <- dat.fit
          
          dat.fit.c$x1 <- (dat.fit$PM25 * (1 + c1) - PM25.mean)/ PM25.sd

          dat.fit.c$x2 <- (dat.fit$O3 * (1 + c2) - O3.mean)/ O3.sd

          dat.fit.c$x3 <- (dat.fit$NO2 * (1 + c3) - NO2.mean)/ NO2.sd
          
          eta.c.SIaceDLNM <- predict(results, dat = dat.fit.c)

          save(eta.c.SIaceDLNM, file = summ_data_name)
     }

     # truncate at minimum
     summ_truncated_data_name <- file.path("summary", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, "_truncated.RData"))
     if(!file.exists(summ_truncated_data_name)) {
     
          cat("   Processing delta ", summ_truncated_data_name, "\n")
          # get the annual mimum exposure levels for each pollutant in each census division
          minimum <- dat.fit %>%
               mutate(year = year(date)) %>%
               group_by(CD, year) %>%
               summarize(
                    PM25.min = min(PM25, na.rm=TRUE),
                    O3.min = min(O3, na.rm=TRUE),
                    NO2.min = min(NO2, na.rm=TRUE)
               ) %>% select(CD, year, PM25.min, O3.min, NO2.min) %>%
               ungroup()
          
          dat.fit.c <- dat.fit
          
          dat.fit.c$x1 <- (dat.fit$PM25 * (1 + c1) - PM25.mean)/ PM25.sd
          dat.fit.c$x2 <- (dat.fit$O3 * (1 + c2) - O3.mean)/ O3.sd
          dat.fit.c$x3 <- (dat.fit$NO2 * (1 + c3) - NO2.mean)/ NO2.sd
          
          # truncate at minimum
          dat.fit.c <- dat.fit.c %>%
               mutate(year = year(date)) %>%
               left_join(minimum, by = c("CD", "year"))
          
          dat.fit.c <- dat.fit.c %>%
               mutate(
                    x1 = pmax(dat.fit.c$x1, (PM25.min - PM25.mean)/ PM25.sd), 
                    x2 = pmax(dat.fit.c$x2, (O3.min - O3.mean)/ O3.sd),
                    x3 = pmax(dat.fit.c$x3, (NO2.min - NO2.mean)/ NO2.sd)
               )

          eta.c.truncated.SIaceDLNM <- predict(results, dat = dat.fit.c)

          save(eta.c.truncated.SIaceDLNM, file = summ_truncated_data_name)
     }

}

cat("Finish all. \n")