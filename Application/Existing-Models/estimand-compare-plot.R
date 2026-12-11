## load packages
library(dplyr)
library(ggplot2)
library(ggtext)


region.choose <- "center"
exposure.choose <- "PM25_O3_NO2"
response.type.list <- c("mort_Pulm_count", "mort_cir_count", "mort_all_count")
window.list <- 1:15
include.main <- TRUE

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
PLOTWIDTH <- 48
dir.create(file.path("figures", "compare"), recursive=TRUE, showWarnings=FALSE)

for (response.type in response.type.list) {
     cat("Processing ", response.type, "\n")
     df.draw.list <- list()

     ## The five methods already plotted in estimand-main.R.
     if(include.main) {
          draw_data_name <- file.path("summary", paste0("draw_NAPS_maxL14_",region.choose, "_", response.type, "_", exposure.choose, ".RData"))
          summary.data <- new.env()
          load(draw_data_name, envir = summary.data)

          ## Stacking weights already saved with the main comparison summaries.
          main.info <- summary.data$df.draw.list[[1]][[1]]
          stacking.labels <- setNames(as.character(main.info$pBStackingWeight),
               gsub("\\s*\\([^)]*\\)", "", as.character(main.info$Model)))

          AIC_data_name <- file.path("summary", paste0(
               "AIC_NAPS_maxL14_", region.choose, "_", response.type, "_",
               exposure.choose, ".RData"
          ))
          load(AIC_data_name, envir = summary.data)
          AIC.results <- summary.data$AIC_results
          AIC.diff <- setNames(AIC.results$AIC - min(AIC.results$AIC),
               as.character(AIC.results$Model))
          for (case in 1:4) {
               df.c <- summary.data$df.draw.list[[case]][[1]]
               df.c <- data.frame(
                    Model = gsub("\\s*\\([^)]*\\)", "", as.character(df.c$Model)),
                    Estimate = 1 - df.c$Estimate,
                    LL = 1 - df.c$UL,
                    UL = 1 - df.c$LL,
                    DeltaC = as.character(df.c$DeltaC)
               )
               df.draw.list[[length(df.draw.list) + 1]] <- df.c
          }
          rm(summary.data)
     }

     ## Single-exposure models have individual effects, but no Overall effect.
     for (exposure.single in c("PM25", "O3", "NO2")) {
          DeltaC <- c("-0.1_0_0", "0_-0.1_0", "0_0_-0.1")[
               match(exposure.single, c("PM25", "O3", "NO2"))
          ]

          ## single-exposure ACE-DLNM
          summ_data_name <- file.path("summary", paste0("NAPS_aceDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.single, "_-0.1.RData"))
          summary.data <- new.env()
          load(summ_data_name, envir = summary.data)
          df.c <- data.frame(
               Model = "Single ACE",
               summary.data$estimand.aceDLNM[, c("Estimate", "LL", "UL")],
               DeltaC = DeltaC
          )
          df.draw.list[[length(df.draw.list) + 1]] <- df.c
          rm(summary.data)

          ## single-exposure DRF-DLNM
          summ_data_name_df <- file.path("summary", paste0("NAPS_drfDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.single, "_-0.1_df.RData"))
          
          if(file.exists(summ_data_name_df)) {
               summary.data <- new.env()
               load(summ_data_name_df, envir = summary.data)
               df.c <- summary.data$df.c
               rm(summary.data)
          } else {
               summ_data_name <- file.path("summary", paste0("NAPS_drfDLNM_maxL14_",region.choose, "_", response.type, "_", exposure.single, "_-0.1.RData"))
               summary.data <- new.env()
               load(summ_data_name, envir = summary.data)

               eta.drfDLNM <- summary.data$eta.drfDLNM
               eta.c.drfDLNM <- summary.data$eta.c.drfDLNM
               rm(summary.data)

               R.CI <- nrow(eta.drfDLNM$sample)
               par.sample.drfDLNM <- numeric(R.CI)
               for (ri in 1:R.CI) {
                    par.sample.drfDLNM[ri] <- 1 -
                         sum(exp(eta.c.drfDLNM$sample[ri, ])) /
                         sum(exp(eta.drfDLNM$sample[ri, ]))
               }
               par.est.drfDLNM <- 1 - sum(exp(eta.c.drfDLNM$eta)) /
                    sum(exp(eta.drfDLNM$eta))
               df.c <- data.frame(
                    Model = "Single DRF",
                    Estimate = par.est.drfDLNM,
                    LL = unname(quantile(par.sample.drfDLNM, 0.025)),
                    UL = unname(quantile(par.sample.drfDLNM, 0.975)),
                    DeltaC = DeltaC
               )
               rm(eta.drfDLNM, eta.c.drfDLNM)
               save(df.c, file = summ_data_name_df)
          }
          df.draw.list[[length(df.draw.list) + 1]] <- df.c
     }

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
          DeltaC <- paste0(c1, "_", c2, "_", c3)

          ## Super Learner
          summ_data_name <- file.path("summary", paste0(
               "NAPS_SL_AIC_maxL14_", region.choose, "_",
               response.type, "_", exposure.choose, "_",
               c1, "_", c2, "_", c3, ".RData"
          ))

          SL.methods <- c("least.squares", "poisson")
          df.c <- data.frame(
               Model = paste("SL", SL.methods),
               Estimate = 0,
               LL = 0,
               UL = 0,
               DeltaC = DeltaC
          )

          if(file.exists(summ_data_name)) {
               summary.data <- new.env()
               load(summ_data_name, envir = summary.data)

               for (j in 1:2) {
                    SL.result <- summary.data$SL.results$par[[SL.methods[j]]]
                    df.c$Estimate[j] <- 1 - SL.result$estimate
                    df.c$LL[j] <- 1 - SL.result$ci["upper"]
                    df.c$UL[j] <- 1 - SL.result$ci["lower"]
               }

               rm(summary.data)
          }

          df.draw.list[[length(df.draw.list) + 1]] <- df.c

          ## additive DLM
          summ_data_name <- file.path("summary", paste0("NAPS_DLMadditive_maxL14_",region.choose, "_", response.type, "_", c1, "_", c2, "_", c3, ".RData"))
          summary.data <- new.env()
          load(summ_data_name, envir = summary.data)
          df.c <- data.frame(
               Model = "DLM",
               summary.data$estimand.DLM[, c("Estimate", "LL", "UL")],
               DeltaC = DeltaC
          )
          df.draw.list[[length(df.draw.list) + 1]] <- df.c
          rm(summary.data)

          ## GAM with different windows
          for (window in window.list) {
               summ_data_name_df <- file.path("summary", paste0("NAPS_GAM_window",window,"_",region.choose, "_", response.type, "_", c1, "_", c2, "_", c3, "_df.RData"))
               if(file.exists(summ_data_name_df)) {
                    summary.data <- new.env()
                    load(summ_data_name_df, envir = summary.data)
                    df.c <- summary.data$df.c
                    rm(summary.data)
               } else {
                    summ_data_name <- file.path("summary", paste0("NAPS_GAM_window",window,"_",region.choose, "_", response.type, "_", c1, "_", c2, "_", c3, ".RData"))
                    summary.data <- new.env()
                    load(summ_data_name, envir = summary.data)
                    eta.GAM <- summary.data$eta.GAM
                    eta.c.GAM <- summary.data$eta.c.GAM
                    rm(summary.data)

                    R.CI <- nrow(eta.GAM$sample)
                    par.sample.GAM <- numeric(R.CI)
                    for (ri in 1:R.CI) {
                         par.sample.GAM[ri] <- 1 -
                              sum(exp(eta.c.GAM$sample[ri, ])) /
                              sum(exp(eta.GAM$sample[ri, ]))
                    }
                    par.est.GAM <- 1 - sum(exp(eta.c.GAM$eta)) / sum(exp(eta.GAM$eta))
                    df.c <- data.frame(
                         Model = paste0("GAM ", window),
                         Estimate = par.est.GAM,
                         LL = unname(quantile(par.sample.GAM, 0.025)),
                         UL = unname(quantile(par.sample.GAM, 0.975)),
                         DeltaC = DeltaC
                    )
                    rm(eta.GAM, eta.c.GAM)
                    save(df.c, file = summ_data_name_df)
                    cat("Saved df.c to", summ_data_name_df, "\n")
               }
               df.draw.list[[length(df.draw.list) + 1]] <- df.c
          }
     }

     ## aBKMR
     for (window in window.list) {
          summ_data_name <- file.path("summary", paste0("NAPS_abkmr_eff_window",window,"_",50,"_",10000,"_all_maxL14_",region.choose,"_",response.type,"_",exposure.choose,"_-0.1.RData"))
          summary.data <- new.env()
          load(summ_data_name, envir = summary.data)
          estimand.abkmr <- summary.data$estimand.abkmr
          df.c <- data.frame(
               Model = paste0("aBKMR ", window),
               estimand.abkmr[, c("Estimate", "LL", "UL")],
               DeltaC = c("-0.1_0_0", "0_-0.1_0", "0_0_-0.1", "-0.1_-0.1_-0.1")[
                    match(estimand.abkmr$Exposure, c("PM25", "O3", "NO2", "Overall"))
               ]
          )
          df.draw.list[[length(df.draw.list) + 1]] <- df.c
          rm(summary.data)
     }

     ## aBKMR df5
     for (window in window.list) {
          summ_data_name <- file.path("summary", paste0("NAPS_abkmr_eff_df5_window",window,"_",50,"_",10000,"_all_maxL14_",region.choose,"_",response.type,"_",exposure.choose,"_-0.1.RData"))
          summary.data <- new.env()
          load(summ_data_name, envir = summary.data)
          estimand.abkmr <- summary.data$estimand.abkmr
          df.c <- data.frame(
               Model = paste0("aBKMR df5 ", window),
               estimand.abkmr[, c("Estimate", "LL", "UL")],
               DeltaC = c("-0.1_0_0", "0_-0.1_0", "0_0_-0.1", "-0.1_-0.1_-0.1")[
                    match(estimand.abkmr$Exposure, c("PM25", "O3", "NO2", "Overall"))
               ]
          )
          df.draw.list[[length(df.draw.list) + 1]] <- df.c
          rm(summary.data)
     }

     df.c.draw <- do.call(rbind, df.draw.list)
     df.c.draw$DeltaC <- factor(df.c.draw$DeltaC,
          levels = c("-0.1_-0.1_-0.1", "0_0_-0.1", "0_-0.1_0", "-0.1_0_0"),
          labels = c("Overall", "NO2", "O3", "PM2.5")
     )

     model.levels <- c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF", "BStacking",
          "Single ACE", "Single DRF", "DLM", paste0("GAM ", window.list),
          paste0("aBKMR ", window.list), paste0("aBKMR df5 ", window.list))
     model.levels <- append(model.levels,
          c("SL least.squares", "SL poisson"), after = 5)
     df.c.draw$Model <- factor(df.c.draw$Model, levels = model.levels)
     model.labels <- setNames(paste0("<b>", model.levels, "</b>"), model.levels)
     model.labels[c("SL least.squares", "SL poisson")] <- c(
          "<b>Super Learner (10-fold)</b><br>Least-squares loss",
          "<b>Super Learner (10-fold)</b><br>Poisson loss"
     )
     model.labels[c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF", "BStacking")] <- c(
          "<b>Single-Index<br>ACE-DLNM</b>",
          "<b>Single-Index<br>DRF-DLNM</b>",
          "<b>Additive<br>ACE-DLNM</b>",
          "<b>Additive<br>DRF-DLNM</b>",
          "<b><span style='color:#A50F15'>Stacking</span></b>"
     )
     if(include.main) {
          dlnm.models <- c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF")
          model.labels[dlnm.models] <- paste0(model.labels[dlnm.models],
               "<br>&#916;AIC = ", round(AIC.diff[dlnm.models], 0),
               "<br>", stacking.labels[dlnm.models])
     }
     model.labels[c("Single ACE", "Single DRF", "DLM")] <- c(
          "<b>Single-Exposure<br>ACE-DLNM</b>",
          "<b>Single-Exposure<br>DRF-DLNM</b>",
          "<b>Additive DLM</b>"
     )
     model.labels[paste0("GAM ", window.list)] <- paste0("<b>GAM</b><br>Window = ", window.list)
     model.labels[paste0("aBKMR ", window.list)] <- paste0("<b>BKMR (df=9)</b><br>Window = ", window.list)
     model.labels[paste0("aBKMR df5 ", window.list)] <- paste0("<b>BKMR (df=4)</b><br>Window = ", window.list)
     switch(response.type,
          "mort_all_count" = {response.label <- "All-Cause Mortality"},
          "mort_cir_count" = {response.label <- "Circulatory Mortality"},
          "mort_Pulm_count" = {response.label <- "Respiratory Mortality"}
     )

     


     
     df.c.draw.all <- df.c.draw
     window.selected <- c(1, 2, 5, 15)
     main.models <- c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF", "BStacking")

     
     model.groups <- list(
          "windows-1-2-5-15_without-TDLMM" = c(
               main.models,
               "Single ACE", "Single DRF",
               paste0("GAM ", window.selected),
               paste0("aBKMR df5 ", window.selected),
               "DLM"
          ),

          "GAM-windows-1-15" = paste0("GAM ", window.list),

          "BKMR-windows-1-15" = paste0("aBKMR ", window.list),

          "BKMR-df5-windows-1-15" = paste0("aBKMR df5 ", window.list),

          "DLNM-stacking-SuperLearner" = c(
               main.models, "SL least.squares", "SL poisson"
          )
     )

     for (figure.type in names(model.groups)) {
          plot.models <- model.groups[[figure.type]]
          df.c.draw <- df.c.draw.all[df.c.draw.all$Model %in% plot.models, ]

          df.c.draw$Model <- factor(as.character(df.c.draw$Model),
               levels = rev(plot.models))

          p2 <- ggplot(df.c.draw, aes(y=Model, x=Estimate, color=DeltaC, linetype=DeltaC)) +
               geom_point(aes(shape=DeltaC), size=12, position=position_dodge(width=0.3)) +
               geom_errorbar(aes(xmin=LL, xmax=UL), width=0.4, linewidth=3.5,
                    position=position_dodge(width=0.3)) +
               scale_color_manual(values=c(
                    "Overall"="#000000", "PM2.5"="#9E9AC8", "O3"="#6BAED6", "NO2"="#FDAE6B"
               )) +
               scale_linetype_manual(values=c(
                    "PM2.5"="solid", "O3"="solid", "NO2"="solid", "Overall"="solid"
               )) +
               scale_shape_manual(values=c(
                    "PM2.5"=17, "O3"=18, "NO2"=15, "Overall"=16
               )) +
               labs(y=NULL, x="Estimate", title=response.label,
                    subtitle="Relative Mortality Reduction under a 10% Exposure Reduction") +
               theme(
                    text=element_text(size=1.5*GGPLOTTEXTSIZE),
                    legend.text=element_text(size=2.3*GGPLOTLEGENDSIZE),
                    plot.title=element_text(size=1.7*GGPLOTSTSIZE, margin=margin(b=10)),
                    plot.subtitle=element_text(size=GGPLOTSTSIZE, margin=margin(b=10)),
                    axis.text.x=element_text(size=1.6*GGPLOTTEXTSIZE),
                    axis.text.y=element_markdown(size=1.6*GGPLOTTEXTSIZE, color="black"),
                    axis.title.x=element_text(size=1.8*GGPLOTTEXTSIZE),
                    legend.title=element_blank(),
                    panel.border=element_rect(color="black", fill=NA, linewidth=1.5)
               ) +
               geom_vline(xintercept=0, linewidth=2, alpha=0.8, color="grey40") +
               scale_x_continuous(labels=scales::percent_format(accuracy=0.1)) +
               scale_y_discrete(labels=model.labels) +
               guides(
                    color=guide_legend(reverse=TRUE),
                    linetype=guide_legend(reverse=TRUE),
                    shape=guide_legend(reverse=TRUE)
               )


          row.height <- if(any(main.models[1:4] %in% df.c.draw$Model)) 4 else 2.5
          PLOTHEIGHT <- max(25, row.height*length(unique(df.c.draw$Model)))
          ggsave(filename=file.path("figures", "compare", paste0("RR2_compare_NAPS_maxL14_",region.choose,"_",response.type,"_",exposure.choose,"_",figure.type,".pdf")),
               plot=p2, width=PLOTWIDTH, height=PLOTHEIGHT, limitsize=FALSE, device = grDevices::pdf,
               encoding = "Greek.enc", useDingbats = FALSE)
     }
     cat("finished: figures for ", response.type, "\n")
}
