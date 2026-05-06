## load packages
library(tidyverse)
library(dplyr)
library(mgcv)
library(lubridate) # for Day Of Week (DOW)

library(mDLNM)

library(ggplot2)

region.choose <- "center"

exposure.choose <- "PM25_O3_NO2"

for (response.type in c("mort_all_count", "mort_cir_count", "mort_Pulm_count")) {

    cat("Processing ", response.type, "\n")
    draw_data_name <- file.path("summary", paste0("draw_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_byyear_truncated.RData"))
    if(!file.exists(draw_data_name)) {
        df.draw.list <- lapply(1:4, function(case) {
               if(case==1) {
                    c1 <- -0.1; c2 <- -0.1; c3 <- -0.1
               } else if(case==2) {
                    c1 <- -0.1; c2 <- -0; c3 <- -0
               } else if (case==3) {
                    c1 <- -0; c2 <- -0.1; c3 <- -0
               } else if (case==4) {
                    c1 <- 0; c2 <- 0; c3 <- -0.1
               }
               # acmeDLNM
               summ_data_name <- file.path("summary", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, "_truncated.RData"))
               load(summ_data_name)                     
               modelname <- file.path("results", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
               load(modelname)
               results_acmeDLNM <- results
               eta.acmeDLNM <- list(eta = results_acmeDLNM$eta,
                                    sample = results_acmeDLNM$CI.sample$eta_sample_mat)
               year.partition <- year(results_acmeDLNM$modeldata$date)
               
               # sidDLNM
               summ_data_name <- file.path("summary", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, "_truncated.RData"))
               load(summ_data_name)
               etaname_sid <- file.path("summary", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_eta.RData"))
               load(etaname_sid)
               modelname <- file.path("results", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
               load(modelname)
               results_sidDLNM <- results

               # aceDLNMadditive
               summ_data_name <- file.path("summary", paste0("NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, "_truncated.RData"))
               load(summ_data_name)                     
               modelname <- file.path("results", paste0("NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
               load(modelname)
               results_aceDLNMadditive <- results
               eta.aceDLNMadditive <- list(eta = results_aceDLNMadditive$eta,
                                    sample = results_aceDLNMadditive$CI.sample$eta_sample_mat)
     
               # drfDLNMadditive
               summ_data_name <- file.path("summary", paste0("NAPS_drfDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, "_truncated.RData"))
               load(summ_data_name)                     
               modelname <- file.path("results", paste0("NAPS_drfDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
               load(modelname)
               results_drfDLNMadditive <- results
               eta.drfDLNMadditive <- list(eta = results_drfDLNMadditive$eta,
                                    sample = results_drfDLNMadditive$CI.sample$eta_sample_mat)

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



               year.list <- as.character(unique(year.partition))
               
               ## RR
               results.list <- lapply(year.list, function(yr) {
                    cat("Processing year ", yr, "\n")
                    idx <- which(year.partition == yr)
               


                    R.CI <- 1000
                    par.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
                         sum(exp(eta.c.truncated.SIaceDLNM$sample[ri, idx])) / sum(exp(eta.acmeDLNM$sample[ri, idx]))
                    })
                         
                    
                    par.est.acmeDLNM <- sum(exp(eta.c.truncated.SIaceDLNM$eta$est[idx])) / sum(exp(eta.acmeDLNM$eta$est[idx]))
                    par.ll.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.025)
                    par.ul.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.975)

                    par.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
                         sum(exp(eta.c.truncated.sidDLNM$sample[ri, idx])) / sum(exp(eta.sidDLNM$sample[ri, idx]))
                    })
                    par.est.sidDLNM <- sum(exp(eta.c.truncated.sidDLNM$eta$est[idx])) / sum(exp(eta.sidDLNM$eta$est[idx]))
                    par.ll.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.025)
                    par.ul.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.975)

                    par.sample.aceDLNMadditive <- sapply(1:R.CI, function(ri) {
                         sum(exp(eta.c.truncated.aceDLNMadditive$sample[ri, idx])) / sum(exp(eta.aceDLNMadditive$sample[ri, idx]))
                    })
                         
                    
                    par.est.aceDLNMadditive <- sum(exp(eta.c.truncated.aceDLNMadditive$eta$est[idx])) / sum(exp(eta.aceDLNMadditive$eta$est[idx]))
                    par.ll.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.025)
                    par.ul.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.975)
                    

                    par.sample.drfDLNMadditive <- sapply(1:R.CI, function(ri) {
                         sum(exp(eta.c.truncated.drfDLNMadditive$sample[ri, idx])) / sum(exp(eta.drfDLNMadditive$sample[ri, idx]))
                    })
                         
                    
                    par.est.drfDLNMadditive <- sum(exp(eta.c.truncated.drfDLNMadditive$eta$est[idx])) / sum(exp(eta.drfDLNMadditive$eta$est[idx]))
                    par.ll.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.025)
                    par.ul.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.975)


                    ## rate ratio: sum mu_t / sum mu_t0
                    
                    set.seed(12345)
                    ind <- sample(1:4, size=length(par.sample.sidDLNM), replace=TRUE, prob=weight.pBStacking)
                    sapply(1:length(par.sample.sidDLNM), function(i) {
                         if(ind[i]==1) {
                              par.sample.aceDLNMadditive[i]
                         } else if(ind[i]==2) {
                              par.sample.drfDLNMadditive[i]
                         } else if(ind[i]==3) {
                              par.sample.acmeDLNM[i]                         
                         } else {
                              par.sample.sidDLNM[i]
                         }
                    }) -> par.sample.pBStacking
                    # par.sample.pBStacking <- p.pBStacking * par.sample.sidDLNM + (1 - p.pBStacking) * par.sample.acmeDLNM     
                    
                    par.ul.pBStacking.avg <- quantile(par.sample.pBStacking, 0.975)
                    par.ll.pBStacking.avg <- quantile(par.sample.pBStacking, 0.025)
                    
                    par.est.pBStacking.avg <- weight.pBStacking %*% c(par.est.aceDLNMadditive, par.est.drfDLNMadditive, par.est.acmeDLNM, par.est.sidDLNM) %>% as.numeric()


                    df.c <- data.frame(
                         Model = c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF","BStacking"),
                         Estimate = c(par.est.acmeDLNM, par.est.sidDLNM, par.est.aceDLNMadditive, par.est.drfDLNMadditive, par.est.pBStacking.avg),
                         LL = c(par.ll.acmeDLNM, par.ll.sidDLNM, par.ll.aceDLNMadditive, par.ll.drfDLNMadditive, par.ll.pBStacking.avg),
                         UL = c(par.ul.acmeDLNM, par.ul.sidDLNM, par.ul.aceDLNMadditive, par.ul.drfDLNMadditive, par.ul.pBStacking.avg),
                         DeltaC = rep(paste0(c1, "_", c2, "_", c3), 5),
                         pBStackingWeight = c(weight.pBStacking[3], weight.pBStacking[4], weight.pBStacking[1], weight.pBStacking[2], 1),
                         year = yr
                    )

                    df.c$pBStackingWeight <- sprintf("(%.2f)", df.c$pBStackingWeight)
                    df.c$pBStackingWeight[5] <- ""
                    df.c$Model <- factor(df.c$Model, levels = df.c$Model, labels = paste0(df.c$Model, df.c$pBStackingWeight))
                    

                    ## exceed numbers
                    R.CI <- 1000
                    par.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
                         sum(exp(eta.c.truncated.SIaceDLNM$sample[ri, idx])) - sum(exp(eta.acmeDLNM$sample[ri, idx]))
                    })
                         
                    
                    par.est.acmeDLNM <- sum(exp(eta.c.truncated.SIaceDLNM$eta$est[idx])) - sum(exp(eta.acmeDLNM$eta$est[idx]))
                    par.ll.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.025)
                    par.ul.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.975)

                    par.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
                         sum(exp(eta.c.truncated.sidDLNM$sample[ri, idx])) - sum(exp(eta.sidDLNM$sample[ri, idx]))
                    })
                    par.est.sidDLNM <- sum(exp(eta.c.truncated.sidDLNM$eta$est[idx])) - sum(exp(eta.sidDLNM$eta$est[idx]))
                    par.ll.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.025)
                    par.ul.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.975)

                    par.sample.aceDLNMadditive <- sapply(1:R.CI, function(ri) {
                         sum(exp(eta.c.truncated.aceDLNMadditive$sample[ri, idx])) - sum(exp(eta.aceDLNMadditive$sample[ri, idx]))
                    })
                         
                    
                    par.est.aceDLNMadditive <- sum(exp(eta.c.truncated.aceDLNMadditive$eta$est[idx])) - sum(exp(eta.aceDLNMadditive$eta$est[idx]))
                    par.ll.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.025)
                    par.ul.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.975)
                    

                    par.sample.drfDLNMadditive <- sapply(1:R.CI, function(ri) {
                         sum(exp(eta.c.truncated.drfDLNMadditive$sample[ri, idx])) - sum(exp(eta.drfDLNMadditive$sample[ri, idx]))
                    })
                         
                    
                    par.est.drfDLNMadditive <- sum(exp(eta.c.truncated.drfDLNMadditive$eta$est[idx])) - sum(exp(eta.drfDLNMadditive$eta$est[idx]))
                    par.ll.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.025)
                    par.ul.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.975)


                    ## exceed numbers: sum mu_t - sum mu_t0
                    
                    set.seed(12345)
                    # ind <- sample(1:4, size=length(par.sample.sidDLNM), replace=TRUE, prob=weight.pBStacking)
                    ind <- sample(1:4, size=length(par.sample.sidDLNM), replace=TRUE, prob=weight.pBStacking)
                    sapply(1:length(par.sample.sidDLNM), function(i) {
                         if(ind[i]==1) {
                              par.sample.aceDLNMadditive[i]
                         } else if(ind[i]==2) {
                              par.sample.drfDLNMadditive[i]
                         } else if(ind[i]==3) {
                              par.sample.acmeDLNM[i]                         
                         } else {
                              par.sample.sidDLNM[i]
                         }
                    }) -> par.sample.pBStacking
                    # par.sample.pBStacking <- p.pBStacking * par.sample.sidDLNM + (1 - p.pBStacking) * par.sample.acmeDLNM     
                    
                    par.ul.pBStacking.avg <- quantile(par.sample.pBStacking, 0.975)
                    par.ll.pBStacking.avg <- quantile(par.sample.pBStacking, 0.025)
                    
                    par.est.pBStacking.avg <- weight.pBStacking %*% c(par.est.aceDLNMadditive, par.est.drfDLNMadditive, par.est.acmeDLNM, par.est.sidDLNM) %>% as.numeric()


                    df.c.count <- data.frame(
                         Model = c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF","BStacking"),
                         Estimate = c(par.est.acmeDLNM, par.est.sidDLNM, par.est.aceDLNMadditive, par.est.drfDLNMadditive, par.est.pBStacking.avg),
                         LL = c(par.ll.acmeDLNM, par.ll.sidDLNM, par.ll.aceDLNMadditive, par.ll.drfDLNMadditive, par.ll.pBStacking.avg),
                         UL = c(par.ul.acmeDLNM, par.ul.sidDLNM, par.ul.aceDLNMadditive, par.ul.drfDLNMadditive, par.ul.pBStacking.avg),
                         DeltaC = rep(paste0(c1, "_", c2, "_", c3), 5),
                         pBStackingWeight = c(weight.pBStacking[3], weight.pBStacking[4], weight.pBStacking[1], weight.pBStacking[2], 1),
                         year = yr
                    )

                    df.c.count$pBStackingWeight <- sprintf("(%.2f)", df.c.count$pBStackingWeight)
                    df.c.count$pBStackingWeight[5] <- ""
                    df.c.count$Model <- factor(df.c.count$Model, levels = df.c.count$Model, labels = paste0(df.c.count$Model, df.c.count$pBStackingWeight))
                    
                    if(case==1) {
                         df.c$exposure <- "All"
                         df.c.count$exposure <- "All"
                    } else if(case==2) {
                         df.c$exposure <- "PM2.5"
                         df.c.count$exposure <- "PM2.5"
                    } else if (case==3) {
                         df.c$exposure <- "O3"
                         df.c.count$exposure <- "O3"
                    } else if (case==4) {
                         df.c$exposure <- "NO2"
                         df.c.count$exposure <- "NO2"
                    }
                    
                    return(list(df.c, df.c.count))
               })
               df.c <- do.call(rbind, lapply(results.list, function(x) x[[1]]))
               df.c.count <- do.call(rbind, lapply(results.list, function(x) x[[2]]))
               return(list(df.c, df.c.count))
            }
        )
        save(df.draw.list, file = draw_data_name)
    } 
}






######### Plot ##################
GGPLOTTEXTSIZE <- 35
GGPLOTSTSIZE <- 40
GGPLOTLEGENDSIZE <- 23
PLOTWIDTH <- 12
PLOTHEIGHT <- 9
library(ggtext)

p.list <- list()


for (response.type in c("mort_Pulm_count", "mort_cir_count", "mort_all_count")) {
     
     cat("Processing ", response.type, "\n")



     dataname <- file.path("data", paste0("NAPS_",exposure.choose, "_", response.type, "_data.RData"))
     
     draw_data_name <- file.path("summary", paste0("draw_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_byyear_truncated.RData"))
     
     load(file = draw_data_name)
     


     df.c.draw <- do.call(rbind, lapply(df.draw.list, function(x) x[[1]]))
     df.c.count.draw <- do.call(rbind, lapply(df.draw.list, function(x) x[[2]]))
     


     
     df.c.draw$DeltaC <- factor(df.c.draw$DeltaC, 
                                   levels = c("-0.1_-0.1_-0.1", "0_0_-0.1", "0_-0.1_0", "-0.1_0_0"), 
                                   labels = c("Overall", "NO2", "O3", "PM2.5"))
     df.c.count.draw$DeltaC <- factor(df.c.count.draw$DeltaC, 
                                   levels = c("-0.1_-0.1_-0.1", "0_0_-0.1", "0_-0.1_0", "-0.1_0_0"), 
                                   labels = c("Overall", "NO2", "O3", "PM2.5"))
     
     
     df.c.draw$Model <- df.c.draw$Model |>
          gsub("\\s*\\([^)]*\\)", "", x = _) |> 
          gsub("^SI ACE$", "Single-Index\nACE-DLNM", x = _) |>
          gsub("^SI DRF$", "Single-Index\nDRF-DLNM", x = _) |>
          gsub("^Ad ACE$", "Additive\nACE-DLNM", x = _) |>
          gsub("^Ad DRF$", "Additive\nDRF-DLNM", x = _) |>
          gsub("^BStacking$", "Stacking", x = _)

     df.c.draw$Model <- factor(df.c.draw$Model, levels = df.c.draw$Model, labels = paste0(df.c.draw$Model, "\n", df.c.draw$pBStackingWeight))
     levels(df.c.draw$Model) <- sub("^Stacking\\n$", "Stacking", levels(df.c.draw$Model))

     switch(response.type,
            "mort_all_count" = {response.label <- "All-Cause Mortality"},
            "mort_cir_count" = {response.label <- "Circulatory Mortality"},
            "mort_Pulm_count" = {response.label <- "Respiratory Mortality"}, 
            "morb_all_count" = {response.label <- "All-Cause Hospitalization"},
            "morb_cir_count" = {response.label <- "Circulatory Hospitalization"},
            "morb_Pulm_count" = {response.label <- "Respiratory Hospitalization"}
     )

     
     xlabs <- "Estimate"

     df.c.draw$Estimate2 <- 1-df.c.draw$Estimate
     df.c.draw$LL2 <- 1-df.c.draw$UL
     df.c.draw$UL2 <- 1-df.c.draw$LL
     

     
     df.c.draw$year <- factor(df.c.draw$year)
     

     df.c.draw.stacking <- filter(df.c.draw, Model == "Stacking")
     
     theme_set(theme_bw())
     theme_update(
          panel.grid.major.x = element_line(colour = "grey80", linewidth = 0.3),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank()
     )
     df.c.draw.stacking$DeltaC <- forcats::fct_rev(df.c.draw.stacking$DeltaC)
     p <- ggplot(df.c.draw.stacking, aes(y = Estimate2, x = year, color = DeltaC, linetype = DeltaC)) +
          geom_point(aes(shape = DeltaC), size = 2.5, position = position_dodge(width = 0.4)) +
          geom_errorbar(aes(ymin=LL2, ymax=UL2), 
                        width=0.4, linewidth = 1,
                        position = position_dodge(width = 0.4)) +
          geom_hline(yintercept = 0, linewidth = 0.8, alpha = 0.6, color = "grey40") + 
          labs(title = "Relative Mortality Reduction under a 10% Exposure Reduction for Each Year",
               subtitle = paste0(response.label, " - Stacking Estimate"),
               x = "Year",
               y = "Stacking Estimate") + 
          # scale_x_continuous(breaks = seq(min(df.c.draw.stacking$LL2), max(df.c.draw.stacking$UL2), length.out = 10),
          #                     labels = scales::number_format(accuracy = 0.001)) + 
          scale_color_manual(
               values = c(
               "Overall"   = "#000000", 
               "PM2.5"   = "#9E9AC8",
               "O3"      = "#6BAED6",
               "NO2"     = "#FDAE6B"
                )
               ) + 
          scale_linetype_manual(
               values = c(
                    "PM2.5" = "solid", #"22",
                    "O3"    = "solid", #"22",
                    "NO2"   = "solid", #"22",
                    "Overall"   = "solid"
                )
               ) + 
          scale_shape_manual(
               values = c(
                    "PM2.5" = 17, # triangle
                    "O3"    = 18, # diamond
                    "NO2"   = 15, # square
                    "Overall"   = 16 # circle
                )
               ) +
          theme(text = element_text(size = 15),
                legend.text=element_text(size=15),
                plot.title = element_text(size = 23, face = "bold", 
                                          margin = margin(b = 10)),
                plot.subtitle=element_text(size=23),
               #  legend.spacing.y = unit(2, 'cm'),
                axis.text.x = element_text(
                    size = 20
                ),
                axis.title.x = element_text(
                    size = 20
                ),
                axis.text.y = element_text(
                    size = 15,
                    color = "black"
                ),
                axis.title.y = element_text(
                    size = 20
                ),
               legend.title = element_blank()) +
               scale_y_continuous(
                    # limits = c(-0.01, 0.038),
                    # breaks = seq(-0.010, 0.030, by = 0.005),
                    # labels = scales::number_format(accuracy = 0.001)
                    labels = scales::percent_format(accuracy = 0.1)
               )
     ggsave(filename = file.path("figures/", paste0("RR2_byyear_NAPS_maxL14_",region.choose, "_", exposure.choose,"_",response.type, "_truncated.pdf")), 
            plot = p, width = 15, height = 6)    


}
