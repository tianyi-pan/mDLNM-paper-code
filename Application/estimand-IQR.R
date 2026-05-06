## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(mDLNM)

region.choose <- "center"

exposure.choose <- "PM25_O3_NO2"


response.list <- c("mort_all_count", "mort_Pulm_count", "mort_cir_count")

for (response.type in c("mort_all_count", "mort_Pulm_count", "mort_cir_count")) {



     cat("Processing ", response.type, "\n")



     dataname <- file.path("data", paste0("NAPS_",exposure.choose, "_", response.type, "_data.RData"))
     
     modelname_acme <- file.path("results", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
     
     modelname_sid <- file.path("results", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
     
     modelname_aceDLNMadditive <- file.path("results", paste0("NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
     
     modelname_drfDLNMadditive <- file.path("results", paste0("NAPS_drfDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
     



     summ_data_name <- file.path("summary", paste0("IQR_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
     if(file.exists(summ_data_name)) {
          cat("Summary data exists:", summ_data_name, "\n")
          load(summ_data_name)
     } else {
          
          ### load model
          if(file.exists(modelname_acme)) {
               cat("Load acmeDLNM model data", "\n")
               load(modelname_acme)
               results_acmeDLNM <- results
          }

          if(file.exists(modelname_sid)) {
               cat("Load sidDLNM model data", "\n")
               load(modelname_sid)
               results_sidDLNM <- results
          }

          if(file.exists(modelname_aceDLNMadditive)) {
               cat("Load aceDLNMadditive model data", "\n")
               load(modelname_aceDLNMadditive)
               results_aceDLNMadditive <- results    
          }

          if(file.exists(modelname_drfDLNMadditive)) {
               cat("Load drfDLNMadditive model data", "\n")
               load(modelname_drfDLNMadditive)
               results_drfDLNMadditive <- results
          }
          
          p1 <- results_aceDLNMadditive$NCVresults$Pnei
          p2 <- results_drfDLNMadditive$NCVresults$Pnei
          p3 <- results_acmeDLNM$NCVresults$Pnei
          p4 <- results_sidDLNM$NCVresults$Pnei
                    
          logPnei_matrix <- cbind(
               log(p1),
               log(p2),
               log(p3),
               log(p4)
          )

          weight.pBStacking <- stacking_weights(logPnei_matrix)
          

          ## population quartiles
          dat.fit$year <- dat.fit$date %>% year()
          dat.fit.choose <- dat.fit %>% filter(date <= "2015-12-31")
          PM25.Q1 <- quantile(dat.fit.choose$PM25, probs = 0.25)
          PM25.Q3 <- quantile(dat.fit.choose$PM25, probs = 0.75)
          O3.Q1 <- quantile(dat.fit.choose$O3, probs = 0.25)
          O3.Q3 <- quantile(dat.fit.choose$O3, probs = 0.75)
          NO2.Q1 <- quantile(dat.fit.choose$NO2, probs = 0.25)
          NO2.Q3 <- quantile(dat.fit.choose$NO2, probs = 0.75)

          df.x0.std <- data.frame(
               x1 = rep((PM25.Q1 - PM25.mean)/ PM25.sd, 15),
               x2 = rep((O3.Q1 - O3.mean)/ O3.sd, 15),
               x3 = rep((NO2.Q1 - NO2.mean)/ NO2.sd, 15)
          )
          df.x1.std <- data.frame(
               x1 = rep((PM25.Q3 - PM25.mean)/ PM25.sd, 15),
               x2 = rep((O3.Q3 - O3.mean)/ O3.sd, 15),
               x3 = rep((NO2.Q3 - NO2.mean)/ NO2.sd, 15)
          )
          df.x0 <- data.frame(
               x1 = rep(PM25.Q1, 15),
               x2 = rep(O3.Q1, 15),
               x3 = rep(NO2.Q1, 15)
          )
          df.x1 <- data.frame(
               x1 = rep(PM25.Q3, 15),
               x2 = rep(O3.Q3, 15),
               x3 = rep(NO2.Q3, 15)
          )
          
          cat("   Predicting for acmeDLNM...\n")
          rr.acmeDLNM <- RateRatio(results_acmeDLNM, x0 = df.x0.std, x1 = df.x1.std, verbose = TRUE)
          cat("   Predicting for sidDLNM...\n")
          rr.sidDLNM <- RateRatio(results_sidDLNM, x0 = df.x0.std, x1 = df.x1.std, verbose = TRUE)
          
          cat("   Predicting for aceDLNMadditive...\n")
          rr.aceDLNMadditive <- RateRatio(results_aceDLNMadditive, x0 = df.x0, x1 = df.x1, verbose = TRUE)

          cat("   Predicting for drfDLNMadditive...\n")
          rr.drfDLNMadditive <- RateRatio(results_drfDLNMadditive, x0 = df.x0, x1 = df.x1, verbose = TRUE)
          
          
          
          ind <- sample(1:4, size=nrow(rr.acmeDLNM$RR.sample), replace=TRUE, prob=weight.pBStacking)

          rr.aceDLNMadditive$RR.sample$RR <- rr.aceDLNMadditive[[1]]$RR.sample$RR * rr.aceDLNMadditive[[2]]$RR.sample$RR * rr.aceDLNMadditive[[3]]$RR.sample$RR
          rr.drfDLNMadditive$RR.sample$RR <- rr.drfDLNMadditive[[1]]$RR.sample$RR * rr.drfDLNMadditive[[2]]$RR.sample$RR * rr.drfDLNMadditive[[3]]$RR.sample$RR
          
          sapply(1:nrow(rr.acmeDLNM$RR.sample), function(i) {
               if(ind[i]==1) {
                    rr.aceDLNMadditive$RR.sample$RR[i]
               } else if(ind[i]==2) {
                    rr.drfDLNMadditive$RR.sample$RR[i]
               } else if(ind[i]==3) {
                    rr.acmeDLNM$RR.sample$RR[i]
               } else {
                    rr.sidDLNM$RR.sample$RR[i]
               }
          }) -> par.sample.pBStacking
          
          
          par.ul.pBStacking.avg <- quantile(par.sample.pBStacking, 0.975)
          par.ll.pBStacking.avg <- quantile(par.sample.pBStacking, 0.025)
          par.est.pBStacking.avg <- mean(par.sample.pBStacking)



          df.c <- data.frame(
               Model = c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF","BStacking"),
               Estimate = c(rr.acmeDLNM$RR.est$RR, rr.sidDLNM$RR.est$RR, 
                              rr.aceDLNMadditive[[1]]$RR.est$RR * rr.aceDLNMadditive[[2]]$RR.est$RR * rr.aceDLNMadditive[[3]]$RR.est$RR, 
                              rr.drfDLNMadditive[[1]]$RR.est$RR * rr.drfDLNMadditive[[2]]$RR.est$RR * rr.drfDLNMadditive[[3]]$RR.est$RR, 
                              par.est.pBStacking.avg),
               LL = c(quantile(rr.acmeDLNM$RR.sample$RR,0.025), quantile(rr.sidDLNM$RR.sample$RR,0.025), 
                         quantile(rr.aceDLNMadditive$RR.sample$RR,0.025), 
                         quantile(rr.drfDLNMadditive$RR.sample$RR,0.025), 
                         par.ll.pBStacking.avg),
               UL = c(quantile(rr.acmeDLNM$RR.sample$RR,0.975), quantile(rr.sidDLNM$RR.sample$RR,0.975), 
                         quantile(rr.aceDLNMadditive$RR.sample$RR,0.975), 
                         quantile(rr.drfDLNMadditive$RR.sample$RR,0.975), 
                         par.ul.pBStacking.avg),
               pBStackingWeight = c(weight.pBStacking[3], weight.pBStacking[4], weight.pBStacking[1], weight.pBStacking[2], 1)
          )
          

          df.c$pBStackingWeight <- sprintf("(%.2f)", df.c$pBStackingWeight)
          df.c$pBStackingWeight[5] <- ""
          df.c$Model <- factor(df.c$Model, levels = df.c$Model, labels = paste0(df.c$Model, df.c$pBStackingWeight))

          save(df.c, file = summ_data_name)
     }
     
     library(ggplot2)
     theme_set(theme_bw())
     theme_replace(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
     GGPLOTTEXTSIZE <- 35
     GGPLOTSTSIZE <- 40
     GGPLOTLEGENDSIZE <- 23
     PLOTWIDTH <- 12
     PLOTHEIGHT <- 9
     
     levels(df.c$Model) <- levels(df.c$Model) |>
          gsub("^SI", "Single-Index\n", x = _) |>
          gsub("^Ad", "Additive\n", x = _) |>
          gsub("ACE", "ACE-DLNM", x = _) |>
          gsub("DRF", "DRF-DLNM", x = _) |>
          gsub("BStacking", "Stacking", x = _) |>
          gsub("\\(", "\n(", x = _)
          

     switch(response.type,
            "mort_all_count" = {response.label <- "All-Cause Mortality"},
            "mort_cir_count" = {response.label <- "Circulatory Mortality"},
            "mort_Pulm_count" = {response.label <- "Respiratory Mortality"}, 
            "morb_all_count" = {response.label <- "All-Cause Hospitalization"},
            "morb_cir_count" = {response.label <- "Circulatory Hospitalization"},
            "morb_Pulm_count" = {response.label <- "Respiratory Hospitalization"}
     )

     p <- ggplot(df.c, aes(x=Model, y=Estimate)) + 
          geom_point(size = 8) +
          geom_errorbar(aes(ymin=LL, ymax=UL), width=0.2, linewidth = 2) +
          # ggtitle(title) +
          ylab("Rate Ratio") +
          xlab("Model") +
          theme(text = element_text(size = GGPLOTTEXTSIZE),
          legend.text=element_text(size=GGPLOTLEGENDSIZE),
          plot.title = element_text(size = 0.8*GGPLOTSTSIZE, face = "bold"),
          plot.subtitle=element_text(size=GGPLOTSTSIZE),
          legend.spacing.y = unit(0.3, 'cm') ) + 
          geom_hline(yintercept = 1, linewidth = 2, alpha = 0.8) + 
          ggtitle(paste0(response.label, " Rate Ratio Using Pooled Exposure Quantiles"))
          # ylim(c(-0.002, 0.004))
          # theme(axis.text.x = element_text(angle = 0, hjust = 1, vjust = 0.5))
     if(response.type == "mort_all_count") {
          p <- p + ylim(c(0.93, 1.05))
          ggsave(filename = file.path("figures/sensitive", paste0("summary_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_RRoverall.pdf")), 
               plot = p, width = PLOTWIDTH*1.5, height = 1.2*PLOTHEIGHT)
     } else {
          ggsave(filename = file.path("figures/sensitive", paste0("summary_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_RRoverall.pdf")), 
               plot = p, width = PLOTWIDTH*1.5, height = PLOTHEIGHT)
     }
     
     cat("saved figure for overall IQR RR summary in ", file.path("figures/sensitive", paste0("summary_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_RRoverall.pdf")), "\n")

     
     #### year-specific IQR ###############################
     for(year.choose in 2001:2015) {
          summ_data_year_name <- file.path("summary", paste0("IQR_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", year.choose, ".RData"))
          if(file.exists(summ_data_year_name)) {
               cat("Summary data exists:", summ_data_year_name, "\n")
               load(summ_data_year_name)
          } else {
               cat("Processing year =", year.choose, "\n")
               dat.fit.choose <- dat.fit %>% filter(year == year.choose)
               PM25.Q1 <- quantile(dat.fit.choose$PM25, probs = 0.25)
               PM25.Q3 <- quantile(dat.fit.choose$PM25, probs = 0.75)
               O3.Q1 <- quantile(dat.fit.choose$O3, probs = 0.25)
               O3.Q3 <- quantile(dat.fit.choose$O3, probs = 0.75)
               NO2.Q1 <- quantile(dat.fit.choose$NO2, probs = 0.25)
               NO2.Q3 <- quantile(dat.fit.choose$NO2, probs = 0.75)

               df.x0.std <- data.frame(
                    x1 = rep((PM25.Q1 - PM25.mean)/ PM25.sd, 15),
                    x2 = rep((O3.Q1 - O3.mean)/ O3.sd, 15),
                    x3 = rep((NO2.Q1 - NO2.mean)/ NO2.sd, 15)
               )
               df.x1.std <- data.frame(
                    x1 = rep((PM25.Q3 - PM25.mean)/ PM25.sd, 15),
                    x2 = rep((O3.Q3 - O3.mean)/ O3.sd, 15),
                    x3 = rep((NO2.Q3 - NO2.mean)/ NO2.sd, 15)
               )
               df.x0 <- data.frame(
                    x1 = rep(PM25.Q1, 15),
                    x2 = rep(O3.Q1, 15),
                    x3 = rep(NO2.Q1, 15)
               )
               df.x1 <- data.frame(
                    x1 = rep(PM25.Q3, 15),
                    x2 = rep(O3.Q3, 15),
                    x3 = rep(NO2.Q3, 15)
               )
               
               cat("   Predicting for acmeDLNM...\n")
               rr.acmeDLNM <- RateRatio(results_acmeDLNM, x0 = df.x0.std, x1 = df.x1.std, verbose = TRUE)
               cat("   Predicting for sidDLNM...\n")
               rr.sidDLNM <- RateRatio(results_sidDLNM, x0 = df.x0.std, x1 = df.x1.std, verbose = TRUE)
               
               cat("   Predicting for aceDLNMadditive...\n")
               rr.aceDLNMadditive <- RateRatio(results_aceDLNMadditive, x0 = df.x0, x1 = df.x1, verbose = TRUE)

               cat("   Predicting for drfDLNMadditive...\n")
               rr.drfDLNMadditive <- RateRatio(results_drfDLNMadditive, x0 = df.x0, x1 = df.x1, verbose = TRUE)
               


               
               
               # set.seed(12345)
               # ind <- sample(1:4, size=length(par.sample.sidDLNM), replace=TRUE, prob=weight.pBStacking)

               ind <- sample(1:4, size=nrow(rr.acmeDLNM$RR.sample), replace=TRUE, prob=weight.pBStacking)

               rr.aceDLNMadditive$RR.sample$RR <- rr.aceDLNMadditive[[1]]$RR.sample$RR * rr.aceDLNMadditive[[2]]$RR.sample$RR * rr.aceDLNMadditive[[3]]$RR.sample$RR
               rr.drfDLNMadditive$RR.sample$RR <- rr.drfDLNMadditive[[1]]$RR.sample$RR * rr.drfDLNMadditive[[2]]$RR.sample$RR * rr.drfDLNMadditive[[3]]$RR.sample$RR
               
               sapply(1:nrow(rr.acmeDLNM$RR.sample), function(i) {
                    if(ind[i]==1) {
                         rr.aceDLNMadditive$RR.sample$RR[i]
                    } else if(ind[i]==2) {
                         rr.drfDLNMadditive$RR.sample$RR[i]
                    } else if(ind[i]==3) {
                         rr.acmeDLNM$RR.sample$RR[i]
                    } else {
                         rr.sidDLNM$RR.sample$RR[i]
                    }
               }) -> par.sample.pBStacking
               # par.sample.pBStacking <- p.pBStacking * par.sample.sidDLNM + (1 - p.pBStacking) * par.sample.acmeDLNM     
               
               par.ul.pBStacking.avg <- quantile(par.sample.pBStacking, 0.975)
               par.ll.pBStacking.avg <- quantile(par.sample.pBStacking, 0.025)
               par.est.pBStacking.avg <- mean(par.sample.pBStacking)



               df.c <- data.frame(
                    Model = c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF","BStacking"),
                    Estimate = c(rr.acmeDLNM$RR.est$RR, rr.sidDLNM$RR.est$RR, 
                                   rr.aceDLNMadditive[[1]]$RR.est$RR * rr.aceDLNMadditive[[2]]$RR.est$RR * rr.aceDLNMadditive[[3]]$RR.est$RR, 
                                   rr.drfDLNMadditive[[1]]$RR.est$RR * rr.drfDLNMadditive[[2]]$RR.est$RR * rr.drfDLNMadditive[[3]]$RR.est$RR, 
                                   par.est.pBStacking.avg),
                    LL = c(quantile(rr.acmeDLNM$RR.sample$RR,0.025), quantile(rr.sidDLNM$RR.sample$RR,0.025), 
                              quantile(rr.aceDLNMadditive$RR.sample$RR,0.025), 
                              quantile(rr.drfDLNMadditive$RR.sample$RR,0.025), 
                              par.ll.pBStacking.avg),
                    UL = c(quantile(rr.acmeDLNM$RR.sample$RR,0.975), quantile(rr.sidDLNM$RR.sample$RR,0.975), 
                              quantile(rr.aceDLNMadditive$RR.sample$RR,0.975), 
                              quantile(rr.drfDLNMadditive$RR.sample$RR,0.975), 
                              par.ul.pBStacking.avg),
                    pBStackingWeight = c(weight.pBStacking[3], weight.pBStacking[4], weight.pBStacking[1], weight.pBStacking[2], 1)
               )
               

               df.c$pBStackingWeight <- sprintf("(%.2f)", df.c$pBStackingWeight)
               df.c$pBStackingWeight[5] <- ""
               df.c$Model <- factor(df.c$Model, levels = df.c$Model, labels = paste0(df.c$Model, df.c$pBStackingWeight))

               save(df.c, file = summ_data_year_name)
          }     

          library(ggplot2)
          theme_set(theme_bw())
          theme_replace(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
          GGPLOTTEXTSIZE <- 35
          GGPLOTSTSIZE <- 40
          GGPLOTLEGENDSIZE <- 23
          PLOTWIDTH <- 12
          PLOTHEIGHT <- 9
               
                    
          levels(df.c$Model) <- levels(df.c$Model) |>
               gsub("^SI", "Single-Index\n", x = _) |>
               gsub("^Ad", "Additive\n", x = _) |>
               gsub("ACE", "ACE-DLNM", x = _) |>
               gsub("DRF", "DRF-DLNM", x = _) |>
               gsub("BStacking", "Stacking", x = _) |>
               gsub("\\(", "\n(", x = _)
               


          p <- ggplot(df.c, aes(x=Model, y=Estimate)) + 
               geom_point(size = 8) +
               geom_errorbar(aes(ymin=LL, ymax=UL), width=0.2, linewidth = 2) +
               ylab("Rate Ratio") +
               xlab("Model") +
               theme(text = element_text(size = GGPLOTTEXTSIZE),
               legend.text=element_text(size=GGPLOTLEGENDSIZE),
               plot.title = element_text(size = 0.8*GGPLOTSTSIZE, face = "bold"),
               plot.subtitle=element_text(size=GGPLOTSTSIZE),
               legend.spacing.y = unit(0.3, 'cm') ) + 
               geom_hline(yintercept = 1, linewidth = 2, alpha = 0.8) + 
               ggtitle(paste0(response.label, " Rate Ratio Using ", year.choose ," Exposure Quantiles"))
          if(response.type == "mort_all_count") {
               p <- p + ylim(c(0.93, 1.05))
               ggsave(filename = file.path("figures/sensitive", paste0("summary_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_RR_", year.choose, ".pdf")), 
                    plot = p, width = PLOTWIDTH*1.5, height = 1.2*PLOTHEIGHT)
          } else {
               ggsave(filename = file.path("figures/sensitive", paste0("summary_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_RR_", year.choose, ".pdf")), 
                    plot = p, width = PLOTWIDTH*1.5, height = PLOTHEIGHT)
          }
          
     }

}

