library(mDLNM)
library(ggplot2)
library(ggtext)
library(patchwork)

region.choose <- "center"
CDfit <- "CD3520"
fit.prefix <- "CD3520last5"
year_use <- c(2011, 2012, 2013, 2014, 2015)
period.label <- paste0(min(year_use), "-", max(year_use))


bkmr.model.name <- c("bkmrdlm_ns", "bkmrdlm_ns_df5")
bkmr.label <- c("BKMR-DLM", "BKMR-DLM df5")
exposure.choose <- "PM25_O3_NO2"
response.type.list <- c("mort_Pulm_count", "mort_cir_count", "mort_all_count")


model.name <- c("aceDLNMadditive", "drfDLNMadditive", "SIaceDLNM", "sidDLNM")
model.label <- c("Ad ACE", "Ad DRF", "SI ACE", "SI DRF")
eta.c.name <- c("eta.c.aceDLNMadditive", "eta.c.drfDLNMadditive",
               "eta.c.SIaceDLNM", "eta.c.sidDLNM")
exposure.label <- c("PM25", "O3", "NO2", "Overall")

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
PLOTHEIGHT <- 48
dir.create(file.path("figures", "compare"), recursive=TRUE, showWarnings=FALSE)

p.list <- list()
df.compare.list <- list()
estimand.sample.list <- list()
stacking.weight.list <- list()

for (response.type in response.type.list) {
     cat("Processing Toronto ", period.label, ": ", response.type, "\n")


     eta.base.list <- list()
     Pnei.list <- list()
     AIC.model <- numeric(4)
     n.draw <- integer(4)
     for (j in 1:4) {
          modelname <- file.path("results", paste0(fit.prefix, "_NAPS_", model.name[j],
               "_maxL14_",region.choose,"_",response.type,"_",exposure.choose,".RData"))
          model.data <- new.env()
          load(modelname, envir = model.data)
          fit <- model.data$results
          eta.base.list[[j]] <- list(eta = fit$eta,
               sample = fit$CI.sample$eta_sample_mat)
          Pnei.list[[j]] <- fit$NCVresults$Pnei
          AIC.model[j] <- fit$AIC$AIC_cAIC
          n.draw[j] <- nrow(eta.base.list[[j]]$sample)
          rm(model.data, fit)
     }

     logPnei_matrix <- log(do.call(cbind, Pnei.list))
     colnames(logPnei_matrix) <- model.label

     logPnei.stacking <- logPnei_matrix[
          rowSums(!is.finite(logPnei_matrix)) == 0,
          ,
          drop = FALSE
     ]
     weight.pBStacking <- stacking_weights(logPnei.stacking)
     stacking.weight.list[[response.type]] <- setNames(as.numeric(weight.pBStacking), model.label)

     R.CI <- min(n.draw)
     set.seed(12345)
     ind <- sample(1:4, size=R.CI, replace=TRUE, prob=weight.pBStacking)
     df.draw.list <- list()
     sample.by.case <- list()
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

          par.est <- numeric(4)
          par.sample <- matrix(NA_real_, R.CI, 4)
          LL <- UL <- numeric(4)
          for (j in 1:4) {
               summ_data_name <- file.path("summary", paste0(fit.prefix,"_NAPS_",model.name[j],
                    "_maxL14_",region.choose,"_",response.type,"_",exposure.choose,
                    "_",c1,"_",c2,"_",c3,".RData"))
               summary.data <- new.env()
               load(summ_data_name, envir = summary.data)
               eta.c <- summary.data[[eta.c.name[j]]]
               eta <- eta.base.list[[j]]

               par.est[j] <- 1 - sum(exp(eta.c$eta$est)) / sum(exp(eta$eta$est))
               for (ri in 1:R.CI) {
                    par.sample[ri, j] <- 1 - sum(exp(eta.c$sample[ri, ])) / sum(exp(eta$sample[ri, ]))
               }
               LL[j] <- quantile(par.sample[, j], 0.025)
               UL[j] <- quantile(par.sample[, j], 0.975)
               rm(summary.data)
          }

          par.sample.stacking <- par.sample[cbind(1:R.CI, ind)]
          df.draw.list[[case]] <- data.frame(
               Model = c(model.label, "BStacking"),
               Estimate = c(par.est, sum(weight.pBStacking * par.est)),
               LL = c(LL, unname(quantile(par.sample.stacking, 0.025))),
               UL = c(UL, unname(quantile(par.sample.stacking, 0.975))),
               Exposure = exposure.label[case]
          )
          
          summ_data_name <- file.path("summary", paste0(
               fit.prefix, "_NAPS_SL_AIC_maxL14_", region.choose, "_",
               response.type, "_", exposure.choose, "_",
               c1, "_", c2, "_", c3, ".RData"
          ))
          df.SL <- data.frame(
               Model = c("SL least.squares", "SL poisson"),
               Estimate = 0,
               LL = 0,
               UL = 0,
               Exposure = exposure.label[case]
          )

          if(file.exists(summ_data_name)) {
               summary.data <- new.env()
               load(summ_data_name, envir = summary.data)
               SL.methods <- c("least.squares", "poisson")

               for (j in 1:2) {
                    SL.result <- summary.data$SL.results$par[[SL.methods[j]]]
                    df.SL$Estimate[j] <- 1 - SL.result$estimate
                    df.SL$LL[j] <- 1 - SL.result$ci["upper"]
                    df.SL$UL[j] <- 1 - SL.result$ci["lower"]

               }

               rm(summary.data)
          }

          df.draw.list[[case]] <- rbind(df.draw.list[[case]], df.SL)

          ## Super Learner with LOO cross-validation.
          summ_data_name <- file.path("summary", paste0(
               fit.prefix, "_NAPS_SL_LOO_AIC_maxL14_", region.choose, "_",
               response.type, "_", exposure.choose, "_",
               c1, "_", c2, "_", c3, ".RData"
          ))
          summary.data <- new.env()
          load(summ_data_name, envir = summary.data)

          SL.methods <- c("least.squares", "poisson")
          df.SL.LOO <- data.frame(
               Model = c("SL LOO least.squares", "SL LOO poisson"),
               Estimate = NA_real_,
               LL = NA_real_,
               UL = NA_real_,
               Exposure = exposure.label[case]
          )

          for (j in 1:2) {
               SL.result <- summary.data$SL.results$par[[SL.methods[j]]]
               df.SL.LOO$Estimate[j] <- 1 - SL.result$estimate
               df.SL.LOO$LL[j] <- 1 - SL.result$ci["upper"]
               df.SL.LOO$UL[j] <- 1 - SL.result$ci["lower"]
          }

          df.draw.list[[case]] <- rbind(df.draw.list[[case]], df.SL.LOO)
          rm(summary.data)

          colnames(par.sample) <- model.label
          sample.by.case[[exposure.label[case]]] <- cbind(par.sample,
               BStacking = par.sample.stacking)
     }



     df.bkmr.list <- list()
     bkmr.sample.list <- list()
     for (b in 1:2) { # two models: BKMR-DLM and BKMR-DLM df5
          summ_data_name <- file.path("summary", paste0(
               "NAPS_", bkmr.model.name[b], "_",
               paste0(year_use, collapse=""), 10000, "_", CDfit,
               "_maxL14_", region.choose, "_", response.type, "_",
               exposure.choose, "_-0.1.RData"
          ))

          summary.data <- new.env()
          load(summ_data_name, envir = summary.data)

          df.bkmr.list[[b]] <- data.frame(
               Model = bkmr.label[b],
               summary.data$estimand.bkmrdlm
          )
          bkmr.sample.list[[bkmr.label[b]]] <-
               summary.data$estimand.bkmrdlm.sample

          rm(summary.data)
     }

     df.c.draw <- rbind(do.call(rbind, df.draw.list), do.call(rbind, df.bkmr.list))
     df.c.draw$DeltaC <- factor(df.c.draw$Exposure,
          levels=c("Overall", "NO2", "O3", "PM25"),
          labels=c("Overall", "NO2", "O3", "PM2.5"))
     model.levels <- c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF", "BStacking",
          "SL least.squares", "SL poisson",
          "SL LOO least.squares", "SL LOO poisson", bkmr.label)
     df.c.draw$Model <- factor(df.c.draw$Model, levels=model.levels)
     model.labels <- c(
          "SI ACE" = "<b>Single-Index<br>ACE-DLNM</b>",
          "SI DRF" = "<b>Single-Index<br>DRF-DLNM</b>",
          "Ad ACE" = "<b>Additive<br>ACE-DLNM</b>",
          "Ad DRF" = "<b>Additive<br>DRF-DLNM</b>",
          "BStacking" = "<b><span style='color:#A50F15'>Stacking</span></b>",
          "SL least.squares" = "<b>Super Learner (10-fold)</b><br>Least-squares loss",
          "SL poisson" = "<b>Super Learner (10-fold)</b><br>Poisson loss",
          "SL LOO least.squares" = "<b>Super Learner (LOO)</b><br>Least-squares loss",
          "SL LOO poisson" = "<b>Super Learner (LOO)</b><br>Poisson loss",
          "BKMR-DLM" = "<b>BKMR-DLM (df=9)</b>",
          "BKMR-DLM df5" = "<b>BKMR-DLM (df=4)</b>"
     )
     AIC.diff <- AIC.model - min(AIC.model)
     model.labels[model.label] <- paste0(model.labels[model.label],
          "<br>&#916;AIC = ", round(AIC.diff, 0),
          "<br>", sprintf("(%.2f)", as.numeric(weight.pBStacking)))

     switch(response.type,
          "mort_all_count" = {response.label <- "All-Cause Mortality"},
          "mort_cir_count" = {response.label <- "Circulatory Mortality"},
          "mort_Pulm_count" = {response.label <- "Respiratory Mortality"}
     )

     p2 <- ggplot(df.c.draw, aes(y=Model, x=Estimate, color=DeltaC, linetype=DeltaC)) +
          geom_point(aes(shape=DeltaC), size=12, position=position_dodge(width=0.3)) +
          geom_errorbar(aes(xmin=LL, xmax=UL), width=0.4, linewidth=3.5,
               position=position_dodge(width=0.3)) +
          scale_color_manual(values=c(
               "Overall"="#000000", "PM2.5"="#9E9AC8", "O3"="#6BAED6", "NO2"="#FDAE6B")) +
          scale_linetype_manual(values=c(
               "PM2.5"="solid", "O3"="solid", "NO2"="solid", "Overall"="solid")) +
          scale_shape_manual(values=c("PM2.5"=17, "O3"=18, "NO2"=15, "Overall"=16)) +
          labs(y=NULL, x="Estimate", title=response.label,
               subtitle=paste0("Toronto (CD3520), ", period.label, "; 10% Exposure Reduction")) +
          theme(
               text=element_text(size=1.5*GGPLOTTEXTSIZE),
               legend.text=element_text(size=2.3*GGPLOTLEGENDSIZE),
               plot.title=element_text(size=1.7*GGPLOTSTSIZE, margin=margin(b=10)),
               plot.subtitle=element_text(size=GGPLOTSTSIZE, margin=margin(b=10)),
               plot.caption=element_text(size=GGPLOTLEGENDSIZE, hjust=0),
               axis.text.x=element_text(size=1.6*GGPLOTTEXTSIZE),
               axis.text.y=element_markdown(size=1.6*GGPLOTTEXTSIZE, color="black"),
               axis.title.x=element_text(size=1.8*GGPLOTTEXTSIZE),
               legend.title=element_blank(),
               panel.border=element_rect(color="black", fill=NA, linewidth=1.5)
          ) +
          geom_vline(xintercept=0, linewidth=2, alpha=0.8, color="grey40") +
          scale_y_discrete(limits=rev, labels=model.labels) +
          guides(color=guide_legend(reverse=TRUE), linetype=guide_legend(reverse=TRUE),
               shape=guide_legend(reverse=TRUE))

     p.list[[response.type]] <- p2
     df.compare.list[[response.type]] <- df.c.draw
     estimand.sample.list[[response.type]] <- list(
          DLNM.and.stacking=sample.by.case, BKMR.DLM=bkmr.sample.list)
     print(df.c.draw)

     cat("prepared: Toronto last5 figures for ", response.type, "\n")
}


df.axis <- do.call(rbind, df.compare.list)
x.breaks <- pretty(range(c(0, df.axis$Estimate, df.axis$LL, df.axis$UL), na.rm = TRUE), n = 5)
x.limits <- range(x.breaks)


combined.models <- c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF", "BStacking",
     bkmr.label)
p.combined.list <- list()

for (response.type in response.type.list) {
     p.list[[response.type]] <- p.list[[response.type]] +
          scale_x_continuous(limits = x.limits, breaks = x.breaks,
               labels = scales::percent_format(accuracy = 0.1))
     
     p.combined.list[[response.type]] <- p.list[[response.type]]
     p.combined.list[[response.type]]$data <- droplevels(
          df.compare.list[[response.type]][
               df.compare.list[[response.type]]$Model %in% combined.models, ]
     )
}


p_all <- (p.combined.list[["mort_Pulm_count"]] + labs(subtitle = NULL)) / 
         (p.combined.list[["mort_cir_count"]] + labs(subtitle = NULL)) / 
         (p.combined.list[["mort_all_count"]] + labs(subtitle = NULL))

p_all <- p_all +
  plot_annotation(
    title = paste0("    Relative Mortality Reduction under a 10% Exposure Reduction\n    ", paste0("Toronto; ", period.label)),
    theme = theme(
      plot.title = element_text(
        hjust = 0,
        size  = 2 * GGPLOTSTSIZE,
        face  = "bold",
        margin = margin(b = 12)
      )
    )
  )

ggsave(filename=file.path("figures", "compare",
          paste0("RR2_compare_Toronto_last5_",period.label,"_all-outcomes.pdf")),
     plot=p_all, width=PLOTWIDTH, height=1.7*PLOTHEIGHT, limitsize=FALSE, device = grDevices::pdf,
     encoding = "Greek.enc", useDingbats = FALSE)

SL.models <- c("SI ACE", "SI DRF", "Ad ACE", "Ad DRF", "BStacking",
     "SL least.squares", "SL poisson",
     "SL LOO least.squares", "SL LOO poisson")
p.SL.list <- list()

for (response.type in response.type.list) {
     p.SL.list[[response.type]] <- p.list[[response.type]]
     p.SL.list[[response.type]]$data <- droplevels(
          df.compare.list[[response.type]][
               df.compare.list[[response.type]]$Model %in% SL.models, ]
     )
}

p_all.SL <- (p.SL.list[["mort_Pulm_count"]] + labs(subtitle = NULL)) /
            (p.SL.list[["mort_cir_count"]] + labs(subtitle = NULL)) /
            (p.SL.list[["mort_all_count"]] + labs(subtitle = NULL))

p_all.SL <- p_all.SL +
     plot_annotation(
          title = paste0("    Relative Mortality Reduction under a 10% Exposure Reduction\n    ",
               "Toronto; ", period.label),
          theme = theme(
               plot.title = element_text(
                    hjust = 0,
                    size = 2 * GGPLOTSTSIZE,
                    face = "bold",
                    margin = margin(b = 12)
               )
          )
     )

ggsave(filename = file.path("figures", "compare",
          paste0("RR2_compare_Toronto_last5_", period.label,
               "_all-outcomes-SuperLearner.pdf")),
     plot = p_all.SL, width = PLOTWIDTH, height = 2.1*PLOTHEIGHT,
     limitsize = FALSE, device = grDevices::pdf,
     encoding = "Greek.enc", useDingbats = FALSE)
