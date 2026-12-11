## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(mDLNM)






CDfit <- "CD3520"
year_use <- c(2011, 2012, 2013, 2014, 2015)


region.choose <- "center"


for (response.type in c("mort_all_count", "mort_Pulm_count", "mort_cir_count")) {
exposure.choose <- "PM25_O3_NO2"

dataname <- file.path("data", paste0("NAPS_",exposure.choose, "_", response.type, "_data.RData"))
modelname <- file.path("results", paste0("CD3520last5_NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
modelname_tmp <- file.path("results", paste0("tmp_CD3520last5_NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))


cat(modelname, "\n")
if(file.exists(dataname)) {
     cat("Load data")
     load(file = dataname)
} else {
     cat("Create data")
     ### Data Processing #############
     data.dir <- '/u/astringe/healthcanada/hcairpollution/datasets/'

     outcome.dat.all <- readr::read_csv(paste0(data.dir, "health_outcome_dataset.csv"))
     exposure.dat <- readr::read_csv(paste0(data.dir, "naps_cmaq_pollution_dataset.csv"))

     population.dat <- readr::read_csv(file.path(data.dir, "popcounts_age_sex_2001_2024.csv"))


    population.dat <- population.dat %>% 
        pivot_longer(cols = starts_with("20"), 
                    names_to = "year", 
                    values_to = "population") %>% 
        select(division, year, population, sex, age_group) %>% 
        mutate(year = as.numeric(year))
    
    ## age 0 is not included in the health outcome data 
    population.dat <- population.dat %>%
        group_by(year, division) %>%
        summarize(
            population = sum(
                population[age_group == "00_04"] +
                population[age_group == "05_09"] + 
                population[age_group == "10_14"] + 
                population[age_group == "15_19"] +
                population[age_group == "20_24"] +
                population[age_group == "25_29"] +
                population[age_group == "30_34"] +
                population[age_group == "35_39"] +
                population[age_group == "40_44"] +
                population[age_group == "45_49"] +
                population[age_group == "50_54"] +
                population[age_group == "55_59"] +
                population[age_group == "60_64"] +
                population[age_group == "65_69"] +
                population[age_group == "70_74"] +
                population[age_group == "75_79"] +
                population[age_group == "80_84"] +
                population[age_group == "85_89"] + 
                population[age_group == "90plus"] - 
                population[age_group == "0"]
            )
        )

     outcome.dat <- outcome.dat.all
          
     if (response.type == "mort_all_count") {
          outcome.dat <- mutate(outcome.dat, outcome = mort_CP_count+mort_NCP_count)
     }else if (response.type == "morb_all_count") {
          outcome.dat <- mutate(outcome.dat, outcome = morb_CP_count+morb_NCP_count)
     }else {
          outcome.dat <- mutate(outcome.dat, outcome = get(response.type))
     }


     outcome.dat <- outcome.dat %>% 
          group_by(division, date) %>% 
          summarize(outcome_count.day = sum(outcome)) 
     

     exposure.dat.clean <- exposure.dat %>%
          group_by(division, date) %>%
          slice(1)

     combined.dat <- left_join(outcome.dat, exposure.dat.clean, by = c("date","division"))
     
     combined.dat <- filter(combined.dat, 
                    !is.na(naps_avg24h_PM25),
                    !is.na(naps_max8h_O3),
                    !is.na(naps_avg24h_NO2),
                    !is.na(naps_avg24h_temp))
     

     

     combined.dat.select <- combined.dat 
     
     # add Day of Week (DOW)
     combined.dat.select <- mutate(combined.dat.select, DOW = as.factor(wday(date)))
     # add month
     combined.dat.select <- mutate(combined.dat.select, month = as.numeric(month(date)))
     # add year
     combined.dat.select <- mutate(combined.dat.select, year = as.numeric(year(date)))
     

     get_region <- function(cd) {
          cd_num <- as.numeric(substring(cd, 3,4))
          if(cd_num == 35) return("center")
          if(cd_num < 35) return("east")
          if(cd_num > 35) return("west")
          return(NaN)
     }

     combined.dat.select$region <- sapply(combined.dat.select$division, get_region)

     combined.dat.select <- left_join(combined.dat.select, population.dat, by = c("division", "year"))
     combined.dat.select <- mutate(combined.dat.select, PM25 = naps_avg24h_PM25, 
                                                       O3 = naps_max8h_O3,
                                                       NO2 = naps_avg24h_NO2)

     
     

     dat.fit.all <- data.frame(y = combined.dat.select$outcome_count.day,
                              PM25 = combined.dat.select$PM25,
                              O3 = combined.dat.select$O3,
                              NO2 = combined.dat.select$NO2,
                              date = combined.dat.select$date,
                              DOW = combined.dat.select$DOW,
                              month = combined.dat.select$month,
                              temp = combined.dat.select$naps_avg24h_temp,
                              region = combined.dat.select$region,
                              logpop = log(combined.dat.select$population),
                              CD = as.factor(combined.dat.select$division)
                              )

     dat.fit.all <- dat.fit.all %>% filter(CD != "CD3501") # remove CD3501 with incorrect outcome data

     save(combined.dat.select, dat.fit.all, file = dataname)
     cat("Finish model data")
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


     dat.fit <- filter(dat.fit, CD == "CD3520")
     dat.fit$year <- year(dat.fit$date)
     dat.fit <- filter(dat.fit, year %in% year_use)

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



     cat("Fit model ... \n")
     
     
     results <- aceDLNMadditive(formula = y~sX(t, x1, by = CD) + sX(t, x2, by = CD) + sX(t, x3, by = CD),
                                   smooth = ~ s(temp, bs = "bs", k = 10) + 
                                             s(t, bs = "bs", k = 10) + 
                                             s(month, bs = "cc", k = 10),
                                   fe.varying = ~ DOW,
                                   offset = ~ logpop,
                                   maxL = 14,
                                   kw = 10, kE = 20, 
                                   ifAIC = TRUE,
                                   marginalAIC = FALSE,
                                   ifNCV = TRUE,
                                   NCV.nthreads = 120,
                                   eta = TRUE,
                                   dat = dat.fit,
                                   verbose = TRUE)

     save.image(modelname)
     cat("Finish. \n")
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

     summ_data_name <- file.path("summary", paste0("CD3520last5_NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, ".RData"))
     if(!file.exists(summ_data_name)) {
          cat("   Processing delta ", summ_data_name, "\n")

          dat.fit.c <- dat.fit
          
          dat.fit.c$x1 <- dat.fit$PM25 * (1 + c1)

          dat.fit.c$x2 <- dat.fit$O3 * (1 + c2)

          dat.fit.c$x3 <- dat.fit$NO2 * (1 + c3)
          
          eta.c.aceDLNMadditive <- predict(results, dat = dat.fit.c)

          save(eta.c.aceDLNMadditive, file = summ_data_name)
     }


}

}
cat("\n All done.\n")