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
    draw_data_name <- file.path("summary", paste0("draw_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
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
               summ_data_name <- file.path("summary", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, ".RData"))
               load(summ_data_name)                     
               modelname <- file.path("results", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
               load(modelname)
               results_acmeDLNM <- results
               eta.acmeDLNM <- list(eta = results_acmeDLNM$eta,
                                    sample = results_acmeDLNM$CI.sample$eta_sample_mat)
               # sidDLNM
               summ_data_name <- file.path("summary", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, ".RData"))
               load(summ_data_name)
               etaname_sid <- file.path("summary", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_eta.RData"))
               load(etaname_sid)
               modelname <- file.path("results", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
               load(modelname)
               results_sidDLNM <- results

               # aceDLNMadditive
               summ_data_name <- file.path("summary", paste0("NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, ".RData"))
               load(summ_data_name)                     
               modelname <- file.path("results", paste0("NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
               load(modelname)
               results_aceDLNMadditive <- results
               eta.aceDLNMadditive <- list(eta = results_aceDLNMadditive$eta,
                                    sample = results_aceDLNMadditive$CI.sample$eta_sample_mat)

               # drfDLNMadditive
               summ_data_name <- file.path("summary", paste0("NAPS_drfDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, "_", c1, "_", c2, "_", c3, ".RData"))
               load(summ_data_name)                     
               modelname <- file.path("results", paste0("NAPS_drfDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
               load(modelname)
               results_drfDLNMadditive <- results
               eta.drfDLNMadditive <- list(eta = results_drfDLNMadditive$eta,
                                    sample = results_drfDLNMadditive$CI.sample$eta_sample_mat)





               ## RR
               R.CI <- 1000
               par.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
                    sum(exp(eta.c.SIaceDLNM$sample[ri, ])) / sum(exp(eta.acmeDLNM$sample[ri, ]))
               })
                    
               
               par.est.acmeDLNM <- sum(exp(eta.c.SIaceDLNM$eta$est)) / sum(exp(eta.acmeDLNM$eta$est))
               par.ll.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.025)
               par.ul.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.975)

               par.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
                    sum(exp(eta.c.sidDLNM$sample[ri, ])) / sum(exp(eta.sidDLNM$sample[ri, ]))
               })
               par.est.sidDLNM <- sum(exp(eta.c.sidDLNM$eta$est)) / sum(exp(eta.sidDLNM$eta$est))
               par.ll.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.025)
               par.ul.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.975)

               par.sample.aceDLNMadditive <- sapply(1:R.CI, function(ri) {
                    sum(exp(eta.c.aceDLNMadditive$sample[ri, ])) / sum(exp(eta.aceDLNMadditive$sample[ri, ]))
               })
                    
               
               par.est.aceDLNMadditive <- sum(exp(eta.c.aceDLNMadditive$eta$est)) / sum(exp(eta.aceDLNMadditive$eta$est))
               par.ll.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.025)
               par.ul.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.975)
               

               par.sample.drfDLNMadditive <- sapply(1:R.CI, function(ri) {
                    sum(exp(eta.c.drfDLNMadditive$sample[ri, ])) / sum(exp(eta.drfDLNMadditive$sample[ri, ]))
               })
                    
               
               par.est.drfDLNMadditive <- sum(exp(eta.c.drfDLNMadditive$eta$est)) / sum(exp(eta.drfDLNMadditive$eta$est))
               par.ll.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.025)
               par.ul.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.975)


               ## rate ratio: sum mu_t / sum mu_t0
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
                    pBStackingWeight = c(weight.pBStacking[3], weight.pBStacking[4], weight.pBStacking[1], weight.pBStacking[2], 1)
               )

               df.c$pBStackingWeight <- sprintf("(%.2f)", df.c$pBStackingWeight)
               df.c$pBStackingWeight[5] <- ""
               df.c$Model <- factor(df.c$Model, levels = df.c$Model, labels = paste0(df.c$Model, df.c$pBStackingWeight))
               

               ## exceed numbers
               R.CI <- 1000
               par.sample.acmeDLNM <- sapply(1:R.CI, function(ri) {
                    sum(exp(eta.c.SIaceDLNM$sample[ri, ])) - sum(exp(eta.acmeDLNM$sample[ri, ]))
               })
                    
               
               par.est.acmeDLNM <- sum(exp(eta.c.SIaceDLNM$eta$est)) - sum(exp(eta.acmeDLNM$eta$est))
               par.ll.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.025)
               par.ul.acmeDLNM <- quantile(par.sample.acmeDLNM, probs = 0.975)

               par.sample.sidDLNM <- sapply(1:R.CI, function(ri) {
                    sum(exp(eta.c.sidDLNM$sample[ri, ])) - sum(exp(eta.sidDLNM$sample[ri, ]))
               })
               par.est.sidDLNM <- sum(exp(eta.c.sidDLNM$eta$est)) - sum(exp(eta.sidDLNM$eta$est))
               par.ll.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.025)
               par.ul.sidDLNM <- quantile(par.sample.sidDLNM, probs = 0.975)

               par.sample.aceDLNMadditive <- sapply(1:R.CI, function(ri) {
                    sum(exp(eta.c.aceDLNMadditive$sample[ri, ])) - sum(exp(eta.aceDLNMadditive$sample[ri, ]))
               })
                    
               
               par.est.aceDLNMadditive <- sum(exp(eta.c.aceDLNMadditive$eta$est)) - sum(exp(eta.aceDLNMadditive$eta$est))
               par.ll.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.025)
               par.ul.aceDLNMadditive <- quantile(par.sample.aceDLNMadditive, probs = 0.975)
               

               par.sample.drfDLNMadditive <- sapply(1:R.CI, function(ri) {
                    sum(exp(eta.c.drfDLNMadditive$sample[ri, ])) - sum(exp(eta.drfDLNMadditive$sample[ri, ]))
               })
                    
               
               par.est.drfDLNMadditive <- sum(exp(eta.c.drfDLNMadditive$eta$est)) - sum(exp(eta.drfDLNMadditive$eta$est))
               par.ll.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.025)
               par.ul.drfDLNMadditive <- quantile(par.sample.drfDLNMadditive, probs = 0.975)


               ## exceed numbers: sum mu_t - sum mu_t0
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
                    pBStackingWeight = c(weight.pBStacking[3], weight.pBStacking[4], weight.pBStacking[1], weight.pBStacking[2], 1)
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
                
            }
        )
        save(df.draw.list, file = draw_data_name)
    }
}



######### Plot ##################
theme_set(theme_bw())
theme_update(
  panel.grid.major.y = element_line(colour = "grey75", linewidth = 0.9),
  panel.grid.major.x = element_blank(),
  panel.grid.minor = element_blank()
)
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
     
     draw_data_name <- file.path("summary", paste0("draw_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
     
     load(file = draw_data_name)
     
     
     AIC_name <- file.path("summary", paste0("AIC_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
     if(file.exists(AIC_name)) {
          load(AIC_name)
     } else {
          modelname <- file.path("results", paste0("NAPS_SIaceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
          load(modelname)
          results_acmeDLNM <- results
          
          modelname <- file.path("results", paste0("NAPS_sidDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
          load(modelname)
          results_sidDLNM <- results

          modelname <- file.path("results", paste0("NAPS_aceDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
          load(modelname)
          results_aceDLNMadditive <- results

          modelname <- file.path("results", paste0("NAPS_drfDLNMadditive_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
          load(modelname)
          results_drfDLNMadditive <- results

          AIC_results <- data.frame(
               Model = c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF"),
               AIC = c(results_acmeDLNM$AIC$AIC_cAIC, results_sidDLNM$AIC$AIC_cAIC, results_aceDLNMadditive$AIC$AIC_cAIC, results_drfDLNMadditive$AIC$AIC_cAIC)
          )
          save(AIC_results, file = AIC_name)
     }

     df.c.draw <- do.call(rbind, lapply(df.draw.list, function(x) x[[1]]))
     df.c.count.draw <- do.call(rbind, lapply(df.draw.list, function(x) x[[2]]))
     
     # filter(df.c.draw, Model == "BStacking") %>% mutate(Estimate = (1-Estimate)*100, LL = (1-LL)*100, UL = (1-UL)*100)
     # filter(df.c.count.draw, Model == "BStacking") 
     
     df.c.draw$DeltaC <- factor(df.c.draw$DeltaC, 
                                   levels = c("-0.1_-0.1_-0.1", "0_0_-0.1", "0_-0.1_0", "-0.1_0_0"), 
                                   labels = c("Overall", "NO2", "O3", "PM2.5"))
     df.c.count.draw$DeltaC <- factor(df.c.count.draw$DeltaC, 
                                   levels = c("-0.1_-0.1_-0.1", "0_0_-0.1", "0_-0.1_0", "-0.1_0_0"), 
                                   labels = c("Overall", "NO2", "O3", "PM2.5"))
     
     AIC_results$AIC_diff <- AIC_results$AIC - min(AIC_results$AIC)

     df.c.draw$Model <- df.c.draw$Model |>
          gsub("\\s*\\([^)]*\\)", "", x = _) |> 
          gsub("^SI ACE$", paste0("Single-Index\nACE-DLNM\n", "&Delta;AIC = ", round(AIC_results$AIC_diff[AIC_results$Model == "SI ACE"], 0)), x = _) |>
          gsub("^SI DRF$", paste0("Single-Index\nDRF-DLNM\n", "&Delta;AIC = ", round(AIC_results$AIC_diff[AIC_results$Model == "SI DRF"], 0)), x = _) |>
          gsub("^Ad ACE$", paste0("Additive\nACE-DLNM\n", "&Delta;AIC = ", round(AIC_results$AIC_diff[AIC_results$Model == "Ad ACE"], 0)), x = _) |>
          gsub("^Ad DRF$", paste0("Additive\nDRF-DLNM\n", "&Delta;AIC = ", round(AIC_results$AIC_diff[AIC_results$Model == "Ad DRF"], 0)), x = _) |>
          gsub("^BStacking$", "Stacking", x = _)
     
     
     
     # df.c.draw$pBStackingWeight <- 
     #      ifelse(
     #           grepl("^\\(", df.c.draw$pBStackingWeight),
     #           paste0("\n", df.c.draw$pBStackingWeight),
     #           df.c.draw$pBStackingWeight
     #      )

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

     
     xlabs <- ifelse(length(p.list) == 2, "Estimate", "")

     df.c.draw$Estimate2 <- 1-df.c.draw$Estimate
     df.c.draw$LL2 <- 1-df.c.draw$UL
     df.c.draw$UL2 <- 1-df.c.draw$LL
     p2 <- ggplot(df.c.draw, aes(y=Model, x=Estimate2, color = DeltaC, linetype = DeltaC)) + 
          geom_point(aes(shape = DeltaC), size = 12, position = position_dodge(width = 0.3)) +
          geom_errorbar(aes(xmin=LL2, xmax=UL2), width=0.4, linewidth = 3.5,
                        position = position_dodge(width = 0.3)) +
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
          labs(y = NULL, x = xlabs) + 
          theme(text = element_text(size = 1.5*GGPLOTTEXTSIZE),
                legend.text=element_text(size=2.3*GGPLOTLEGENDSIZE),
                plot.title = element_text(size = 1.7 * GGPLOTSTSIZE, # face = "bold", 
                                          margin = margin(b = 10)),
               #  plot.subtitle=element_text(size=GGPLOTSTSIZE),
               #  legend.spacing.y = unit(2, 'cm'),
                axis.text.x = element_text(
                    size = 1.6*GGPLOTTEXTSIZE
                ),
                axis.text.y = element_text(
                    # face = "bold",
                    size = 1.6*GGPLOTTEXTSIZE,
                    color = "black"
               ),
                axis.title.x = element_text(
                    size = 1.8*GGPLOTTEXTSIZE
                ),
               legend.title = element_blank()) + 
          geom_vline(xintercept = 0, linewidth = 2, alpha = 0.8, color = "grey40") + 
          ggtitle(response.label) + 
          scale_x_continuous(
               limits = c(-0.008, 0.025),
               breaks = seq(-0.005, 0.025, by = 0.005),
               # labels = scales::number_format(accuracy = 0.001)
               labels = scales::percent_format(accuracy = 0.1)
          ) + 
          scale_y_discrete(
               limits = rev,
               labels = function(x) {
                    x <- gsub("\n", "<br>", x, fixed = TRUE) 
                    x <- ifelse(
                         grepl("^Single-Index<br>ACE-DLNM", x),
                         sub("^Single-Index<br>ACE-DLNM",
                              "<b>Single-Index</b><br><b>ACE-DLNM</b>", x),
                         x
                    )
                    x <- ifelse(
                         grepl("^Single-Index<br>DRF-DLNM", x),
                         sub("^Single-Index<br>DRF-DLNM",
                              "<b>Single-Index</b><br><b>DRF-DLNM</b>", x),
                         x
                    )
                    x <- ifelse(
                         grepl("^Additive<br>ACE-DLNM", x),
                         sub("^Additive<br>ACE-DLNM",
                              "<b>Additive</b><br><b>ACE-DLNM</b>", x),
                         x
                    )
                    x <- ifelse(
                         grepl("^Additive<br>DRF-DLNM", x),
                         sub("^Additive<br>DRF-DLNM",
                              "<b>Additive</b><br><b>DRF-DLNM</b>", x),
                         x
                    )
                    ifelse(x == "Stacking",
                              "<b><span style='color:#A50F15'>Stacking</span></b>",
                              x)
                    }
               ) +
          guides(
               color    = guide_legend(reverse = TRUE),
               linetype = guide_legend(reverse = TRUE),
               shape    = guide_legend(reverse = TRUE)
          ) + 
          theme(
               axis.text.y = element_markdown(),
               panel.border = element_rect(
                    color = "black",
                    fill  = NA,
                    linewidth = 1.5   # increase for more solid border
               )
               )

          # theme(axis.text.x = element_text(angle = 0, hjust = 1, vjust = 0.5))
     # ggsave(filename = file.path("figures", paste0("RR2_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".pdf")), 
     #        plot = p2, width = 38, height = 15)
     
     p.list <- c(p.list, list(p2))

}

library(patchwork)
p_all <-
  (p.list[[1]] / p.list[[2]] / p.list[[3]])
#   plot_layout(guides = "collect") &
#   theme(legend.position = "right")

p_all <- p_all +
  plot_annotation(
    title = "Relative Mortality Reduction under a 10% Exposure Reduction",
    theme = theme(
      plot.title = element_text(
        hjust = 0.385,
        size  = 2 * GGPLOTSTSIZE,
        face  = "bold",
        margin = margin(b = 12)
      )
    )
  )


ggsave(filename = file.path("figures/", paste0("RR2_NAPS_maxL14_",region.choose, "_", exposure.choose, ".pdf")), 
       plot = p_all, width = 48, height = 65, limitsize = FALSE, device = cairo_pdf)


# p.slides <- p.list[[3]]
# p.slides <- p.slides + scale_x_continuous(
#                # limits = c(-0.008, 0.025),
#                # breaks = seq(-0.005, 0.025, by = 0.005),
#                # labels = scales::number_format(accuracy = 0.001)
#                labels = scales::percent_format(accuracy = 0.1)
#           )
# p.slides <- p.slides + 
#      labs(title = "Relative Mortality Reduction under a 10% Exposure Reduction", 
#           subtitle = "All-Cause Mortality") + 
#      theme(
#           plot.title = element_text(
#                size  = 2 * GGPLOTSTSIZE,
#                face  = "bold",
#                margin = margin(b = 12)
#           ),
#           plot.subtitle = element_text(
#                size  = 2 * GGPLOTSTSIZE,
#                margin = margin(b = 10)
#           )
#      )
  
# ggsave(filename = file.path("figures/", paste0("RR2_NAPS_maxL14_",region.choose, "_", exposure.choose, "_all_slides.pdf")), 
#        plot = p.slides, width = 48, height = 25, limitsize = FALSE, device = cairo_pdf)

