## load packages
library(dplyr)
library(knitr)
library(mDLNM)
## paths
resultpath <- "results"

## load results
load(file = file.path(resultpath, "sim-AppendixInteraction-1.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-2.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-3.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-4.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-5.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-6.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-7.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-8.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-9.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-10.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-11.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-12.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-13.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-14.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-15.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-16.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-17.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-18.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-19.RData"))
load(file = file.path(resultpath, "sim-AppendixInteraction-20.RData"))

simresults <- c(simresults1, simresults2, simresults3, simresults4, 
                simresults5, simresults6, simresults7, simresults8,
                simresults9, simresults10, simresults11, simresults12,
                simresults13, simresults14, simresults15, simresults16,
                simresults17, simresults18, simresults19, simresults20)
                
figurepath <- "figures/sim-AppendixInteraction"



if (!dir.exists(figurepath)) dir.create(figurepath, recursive = TRUE)

pBMA_weights <- function(p, rseed = 123, Bnum = 1e4, alpha_sample = NULL) {
  p <- as.matrix(p)
  n <- nrow(p)
  elpdi <- log(p)
  elpd <- colSums(elpdi)
  pBMA_weight <- exp(elpd - max(elpd))
  pBMA_weight <- pBMA_weight / sum(pBMA_weight)

  ## BB method
  if (is.null(alpha_sample)) {
    set.seed(rseed)
    alpha_sample <- gtools::rdirichlet(Bnum, rep(1, n))
  }
  zbarB <- n * (alpha_sample %*% elpdi)
  wB <- exp(zbarB - apply(zbarB, 1, max))
  pBMAplus_weight <- colMeans(wB / rowSums(wB))

  return(list(pBMA_weight = pBMA_weight,
              pBMAplus_weight = pBMAplus_weight))
}


### TABLES ######
model.names <- c("acmeDLNM", "sidDLNM", "aceDLNMadditive", "drfDLNMadditive")
all.models <- c(model.names, "bkmrDLM")
AIC.names <- c(conventional = "AIC_conventional", cAIC = "AIC_cAIC")

set.seed(123)
ii <- 1
simresults_plot <- simresults
sumresults <- lapply(simresults_plot, function(results) {
  tryCatch({
    cat(ii, " "); ii <<- ii + 1
    if (is.null(results)) return(NULL)

    para <- results$para
    Nt <- as.numeric(para[1])
    ax <- as.numeric(para[2])
    ax <- ax * 1.25
    iter <- as.numeric(para[3])
    par.true <- results$acmeDLNM$par$par.true
    par.est <- sapply(results[all.models], function(x) x$par$est)
    par.ll <- sapply(results[all.models], function(x) x$par$ll)
    par.ul <- sapply(results[all.models], function(x) x$par$ul)
    par.sample <- sapply(model.names, function(m) {
      results[[m]][[paste0("par.sample.", m)]]
    })
    Pnei <- sapply(results[model.names], function(x) x$NCVresults$Pnei)
    Dnei <- sapply(results[model.names], function(x) sum(x$NCVresults$Dnei))

    selected <- list(LOOCV = model.names[which.min(Dnei)],
                     lppd = model.names[which.max(colSums(log(Pnei)))])
    weights <- list()
    
    out <- data.frame(Nt = Nt, iter = iter, par.true = par.true, ax = ax)
    
    for (criterion in names(AIC.names)) {
      AIC <- sapply(results[model.names], function(x) x$AIC[[AIC.names[[criterion]]]])
      selected[[criterion]] <- model.names[which.min(AIC)]
      w <- exp(-(AIC - min(AIC)) / 2)
      weights[[criterion]] <- w / sum(w)
      out[[paste0("AIC.", criterion)]] <- selected[[criterion]]
    }
    out$LOOCV <- selected$LOOCV
    out$lppd <- selected$lppd

    weights.pBMA <- pBMA_weights(Pnei)
    weights$pBMA <- weights.pBMA$pBMA_weight
    weights$pBMAplus <- weights.pBMA$pBMAplus_weight
    weights$pBStacking <- mDLNM::stacking_weights(log(Pnei))

    for (method in all.models) {
      out[[paste0("par.est.", method)]] <- par.est[method]
      out[[paste0("par.ll.", method)]] <- par.ll[method]
      out[[paste0("par.ul.", method)]] <- par.ul[method]
    }
    for (method in names(selected)) {
      m <- selected[[method]]
      out[[paste0("par.est.", method)]] <- par.est[m]
      out[[paste0("par.ll.", method)]] <- par.ll[m]
      out[[paste0("par.ul.", method)]] <- par.ul[m]
    }
    for (method in names(weights)) {
      w <- weights[[method]]
      draw.model <- sample.int(length(model.names), nrow(par.sample),
                               replace = TRUE, prob = w)
      par.sample.avg <- par.sample[cbind(seq_len(nrow(par.sample)), draw.model)]
      out[[paste0("par.est.", method, ".avg")]] <- sum(w * par.est[model.names])
      out[[paste0("par.ll.", method, ".avg")]] <- quantile(par.sample.avg, 0.025)
      out[[paste0("par.ul.", method, ".avg")]] <- quantile(par.sample.avg, 0.975)
    }
    ## Saved Super Learner results: par = LOO; par.10fold = 10-fold.
    ## This analysis reads saved estimates; it does not rerun SuperLearner().
    for (cv in c("par", "par.10fold")) {
      for (loss in c("least.squares", "poisson")) {
        method <- paste0(if (cv == "par") "SL." else "SL.10fold.",
                         if (loss == "least.squares") "ls" else "poisson")
        SL <- results[["SL"]][[cv]][[loss]]
        if (is.null(SL)) {
          SL <- list(estimate = NA_real_, ci = c(NA_real_, NA_real_))
        }
        out[[paste0("par.est.", method)]] <- SL$estimate
        out[[paste0("par.ll.", method)]] <- SL$ci[1]
        out[[paste0("par.ul.", method)]] <- SL$ci[2]
      }
    }
    ## Saved AIC-average estimates and confidence intervals.
    for (criterion in names(AIC.names)) {
      AIC <- results$AIC$par[[AIC.names[[criterion]]]]
      for (ci.type in c("jk", "conv")) {
        method <- paste0("AIC.", criterion, ".", ci.type)
        ci <- if (ci.type == "jk") AIC$ci else AIC$ci.conventional
        out[[paste0("par.est.", method)]] <- AIC$estimate
        out[[paste0("par.ll.", method)]] <- ci[1]
        out[[paste0("par.ul.", method)]] <- ci[2]
      }
    }
    return(out)
  }, error = function(e) {
    return(NULL)
  })
})


AICresults <- data.table::rbindlist(sumresults)

### Check NA
AICresults %>%
  group_by(Nt) %>%
  summarise(across(starts_with("par."), ~ sum(is.na(.x)), .names = "NA.{.col}"),
            n = n()) %>%
  print(width = Inf, n = Inf)

resulstsumm <- AICresults %>%
  group_by(Nt, ax) %>%
  summarise(acmeDLNM.bias = abs(mean(par.est.acmeDLNM - par.true)),
            acmeDLNM.rmse = sqrt(mean((par.est.acmeDLNM - par.true)^2)),
            acmeDLNM.cvg = mean((par.ll.acmeDLNM <= par.true) & (par.ul.acmeDLNM >= par.true)),
            acmeDLNM.width = median(par.ul.acmeDLNM - par.ll.acmeDLNM),

            sidDLNM.bias = abs(mean(par.est.sidDLNM - par.true)),
            sidDLNM.rmse = sqrt(mean((par.est.sidDLNM - par.true)^2)),
            sidDLNM.cvg = mean((par.ll.sidDLNM <= par.true) & (par.ul.sidDLNM >= par.true)),
            sidDLNM.width = median(par.ul.sidDLNM - par.ll.sidDLNM),



            conventional.bias = abs(mean(par.est.conventional - par.true)),
            conventional.rmse = sqrt(mean((par.est.conventional - par.true)^2)),
            conventional.cvg = mean((par.ll.conventional <= par.true) & (par.ul.conventional >= par.true)),
            conventional.width = median(par.ul.conventional - par.ll.conventional),

            cAIC.bias = abs(mean(par.est.cAIC - par.true)),
            cAIC.rmse = sqrt(mean((par.est.cAIC - par.true)^2)),
            cAIC.cvg = mean((par.ll.cAIC <= par.true) & (par.ul.cAIC >= par.true)),
            cAIC.width = median(par.ul.cAIC - par.ll.cAIC),

            LOOCV.bias = abs(mean(par.est.LOOCV - par.true)),
            LOOCV.rmse = sqrt(mean((par.est.LOOCV - par.true)^2)),
            LOOCV.cvg = mean((par.ll.LOOCV <= par.true) & (par.ul.LOOCV >= par.true)),
            LOOCV.width = median(par.ul.LOOCV - par.ll.LOOCV),

            lppd.bias = abs(mean(par.est.lppd - par.true)),
            lppd.rmse = sqrt(mean((par.est.lppd - par.true)^2)),
            lppd.cvg = mean((par.ll.lppd <= par.true) & (par.ul.lppd >= par.true)),
            lppd.width = median(par.ul.lppd - par.ll.lppd),

            conventional.avg.bias = abs(mean(par.est.conventional.avg - par.true)),
            conventional.avg.rmse = sqrt(mean((par.est.conventional.avg - par.true)^2)),
            conventional.avg.cvg = mean((par.ll.conventional.avg <= par.true) & (par.ul.conventional.avg >= par.true)),
            conventional.avg.width = median(par.ul.conventional.avg - par.ll.conventional.avg),



            pBMA.avg.bias = abs(mean(par.est.pBMA.avg - par.true)),
            pBMA.avg.rmse = sqrt(mean((par.est.pBMA.avg - par.true)^2)),
            pBMA.avg.cvg = mean((par.ll.pBMA.avg <= par.true) & (par.ul.pBMA.avg >= par.true)),
            pBMA.avg.width = median(par.ul.pBMA.avg - par.ll.pBMA.avg),

            pBMAplus.avg.bias = abs(mean(par.est.pBMAplus.avg - par.true)),
            pBMAplus.avg.rmse = sqrt(mean((par.est.pBMAplus.avg - par.true)^2)),
            pBMAplus.avg.cvg = mean((par.ll.pBMAplus.avg <= par.true) & (par.ul.pBMAplus.avg >= par.true)),
            pBMAplus.avg.width = median(par.ul.pBMAplus.avg - par.ll.pBMAplus.avg),

            pBStacking.avg.bias = abs(mean(par.est.pBStacking.avg - par.true)),
            pBStacking.avg.rmse = sqrt(mean((par.est.pBStacking.avg - par.true)^2)),
            pBStacking.avg.cvg = mean((par.ll.pBStacking.avg <= par.true) & (par.ul.pBStacking.avg >= par.true)),
            pBStacking.avg.width = median(par.ul.pBStacking.avg - par.ll.pBStacking.avg),

            aceDLNMadditive.bias = abs(mean(par.est.aceDLNMadditive - par.true)),
            aceDLNMadditive.rmse = sqrt(mean((par.est.aceDLNMadditive - par.true)^2)),
            aceDLNMadditive.cvg = mean((par.ll.aceDLNMadditive <= par.true) & (par.ul.aceDLNMadditive >= par.true)),
            aceDLNMadditive.width = median(par.ul.aceDLNMadditive - par.ll.aceDLNMadditive),

            drfDLNMadditive.bias = abs(mean(par.est.drfDLNMadditive - par.true)),
            drfDLNMadditive.rmse = sqrt(mean((par.est.drfDLNMadditive - par.true)^2)),
            drfDLNMadditive.cvg = mean((par.ll.drfDLNMadditive <= par.true) & (par.ul.drfDLNMadditive >= par.true)),
            drfDLNMadditive.width = median(par.ul.drfDLNMadditive - par.ll.drfDLNMadditive),

            bkmrDLM.bias = abs(mean(par.est.bkmrDLM - par.true)),
            bkmrDLM.rmse = sqrt(mean((par.est.bkmrDLM - par.true)^2)),
            bkmrDLM.cvg = mean((par.ll.bkmrDLM <= par.true) & (par.ul.bkmrDLM >= par.true)),
            bkmrDLM.width = median(par.ul.bkmrDLM - par.ll.bkmrDLM),

            cAIC.avg.bias = abs(mean(par.est.cAIC.avg - par.true)),
            cAIC.avg.rmse = sqrt(mean((par.est.cAIC.avg - par.true)^2)),
            cAIC.avg.cvg = mean((par.ll.cAIC.avg <= par.true) & (par.ul.cAIC.avg >= par.true)),
            cAIC.avg.width = median(par.ul.cAIC.avg - par.ll.cAIC.avg),

            SL.ls.bias = abs(mean(par.est.SL.ls - par.true)),
            SL.ls.rmse = sqrt(mean((par.est.SL.ls - par.true)^2)),
            SL.ls.cvg = mean((par.ll.SL.ls <= par.true) & (par.ul.SL.ls >= par.true)),
            SL.ls.width = median(par.ul.SL.ls - par.ll.SL.ls),

            SL.poisson.bias = abs(mean(par.est.SL.poisson - par.true)),
            SL.poisson.rmse = sqrt(mean((par.est.SL.poisson - par.true)^2)),
            SL.poisson.cvg = mean((par.ll.SL.poisson <= par.true) & (par.ul.SL.poisson >= par.true)),
            SL.poisson.width = median(par.ul.SL.poisson - par.ll.SL.poisson),

            SL.10fold.ls.bias = abs(mean(par.est.SL.10fold.ls - par.true)),
            SL.10fold.ls.rmse = sqrt(mean((par.est.SL.10fold.ls - par.true)^2)),
            SL.10fold.ls.cvg = mean((par.ll.SL.10fold.ls <= par.true) & (par.ul.SL.10fold.ls >= par.true)),
            SL.10fold.ls.width = median(par.ul.SL.10fold.ls - par.ll.SL.10fold.ls),

            SL.10fold.poisson.bias = abs(mean(par.est.SL.10fold.poisson - par.true)),
            SL.10fold.poisson.rmse = sqrt(mean((par.est.SL.10fold.poisson - par.true)^2)),
            SL.10fold.poisson.cvg = mean((par.ll.SL.10fold.poisson <= par.true) & (par.ul.SL.10fold.poisson >= par.true)),
            SL.10fold.poisson.width = median(par.ul.SL.10fold.poisson - par.ll.SL.10fold.poisson),

            AIC.conventional.jk.bias = abs(mean(par.est.AIC.conventional.jk - par.true)),
            AIC.conventional.jk.rmse = sqrt(mean((par.est.AIC.conventional.jk - par.true)^2)),
            AIC.conventional.jk.cvg = mean((par.ll.AIC.conventional.jk <= par.true) & (par.ul.AIC.conventional.jk >= par.true)),
            AIC.conventional.jk.width = median(par.ul.AIC.conventional.jk - par.ll.AIC.conventional.jk),

            AIC.conventional.conv.bias = abs(mean(par.est.AIC.conventional.conv - par.true)),
            AIC.conventional.conv.rmse = sqrt(mean((par.est.AIC.conventional.conv - par.true)^2)),
            AIC.conventional.conv.cvg = mean((par.ll.AIC.conventional.conv <= par.true) & (par.ul.AIC.conventional.conv >= par.true)),
            AIC.conventional.conv.width = median(par.ul.AIC.conventional.conv - par.ll.AIC.conventional.conv),

            AIC.cAIC.jk.bias = abs(mean(par.est.AIC.cAIC.jk - par.true)),
            AIC.cAIC.jk.rmse = sqrt(mean((par.est.AIC.cAIC.jk - par.true)^2)),
            AIC.cAIC.jk.cvg = mean((par.ll.AIC.cAIC.jk <= par.true) & (par.ul.AIC.cAIC.jk >= par.true)),
            AIC.cAIC.jk.width = median(par.ul.AIC.cAIC.jk - par.ll.AIC.cAIC.jk),

            AIC.cAIC.conv.bias = abs(mean(par.est.AIC.cAIC.conv - par.true)),
            AIC.cAIC.conv.rmse = sqrt(mean((par.est.AIC.cAIC.conv - par.true)^2)),
            AIC.cAIC.conv.cvg = mean((par.ll.AIC.cAIC.conv <= par.true) & (par.ul.AIC.cAIC.conv >= par.true)),
            AIC.cAIC.conv.width = median(par.ul.AIC.cAIC.conv - par.ll.AIC.cAIC.conv),

            n = n()       
          )



method.labels <- c(acmeDLNM = "Single-Index ACE-DLNM",
                   sidDLNM = "Single-Index DRF-DLNM",
                   aceDLNMadditive = "Additive ACE-DLNM",
                   drfDLNMadditive = "Additive DRF-DLNM",
                   bkmrDLM = "BKMR-DLM",
                   conventional = "Conventional AIC",
                   cAIC = "Conditional AIC",
                   LOOCV = "LOOCV",
                   lppd = "lppd",
                   conventional.avg = "Conventional AIC averaging",
                   cAIC.avg = "Conditional AIC averaging",
                   pBMA.avg = "pBMA",
                   pBMAplus.avg = "pBMA+",
                   pBStacking.avg = "Stacking",
                   SL.ls = "LOO Super Learner: least squares\n(jackknife CI)",
                   SL.poisson = "LOO Super Learner: Poisson\n(jackknife CI)",
                   SL.10fold.ls = "10-Fold Super Learner: least squares\n(jackknife CI)",
                   SL.10fold.poisson = "10-Fold Super Learner: Poisson\n(jackknife CI)",
                   AIC.conventional.jk = "Conventional AIC average\n(jackknife CI)",
                   AIC.conventional.conv = "Conventional AIC average\n(conventional CI)",
                   AIC.cAIC.jk = "Conditional AIC average\n(jackknife CI)",
                   AIC.cAIC.conv = "Conditional AIC average\n(conventional CI)")
resulstsumm_table <- bind_rows(lapply(names(method.labels), function(method) {
  data.frame(Nt = resulstsumm$Nt,
             method = gsub("\n", " ", method.labels[[method]]),
             bias = resulstsumm[[paste0(method, ".bias")]],
             rmse = resulstsumm[[paste0(method, ".rmse")]],
             cvg = resulstsumm[[paste0(method, ".cvg")]],
             width = resulstsumm[[paste0(method, ".width")]],
             n = resulstsumm$n,
             ax = resulstsumm$ax)
}))


print(knitr::kable(resulstsumm_table %>% filter(ax == 1), 
                digits = 4, row.names = FALSE))




library(ggplot2)
library(patchwork)

for (Nt.choose in unique(AICresults$Nt)) {
for (ax.choose in unique(AICresults$ax)) {
  df.draw <- AICresults %>% filter(Nt == Nt.choose, ax == ax.choose) %>% arrange(iter)
  df.draw <- head(df.draw, 50)
  resulstsumm_draw <- filter(resulstsumm, Nt == Nt.choose, ax == ax.choose)
  # yl <- max(0, 1 - max(unlist(df.draw[, paste0("par.ul.", names(method.labels)), with = FALSE])))
  # yu <- min(1, 1 - min(unlist(df.draw[, paste0("par.ll.", names(method.labels)), with = FALSE])))
  yl <- -0.2
  yu <- 1
  plots <- lapply(names(method.labels), function(method) {
    df.plot <- df.draw %>%
      mutate(est = .data[[paste0("par.est.", method)]],
             ll = .data[[paste0("par.ll.", method)]],
             ul = .data[[paste0("par.ul.", method)]],
             contain = ll <= par.true & ul >= par.true)
    df.plot$iter <- 1:50
    df.plot %>%
      ggplot(aes(x = iter, color = contain)) + coord_flip(ylim = c(yl, yu), clip = "on") + theme_classic() +
      theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
            axis.ticks.y = element_blank()) +
      guides(color = "none") + ylab(expression(Delta(10 * "%"))) +
      # ylim(yl, yu) +
      theme(plot.title = element_text(size = 18, face = "bold")) +
      geom_hline(yintercept = 1 - unique(df.plot$par.true), color = "black",
                 linetype = "dashed", linewidth = 0.6) +
      geom_errorbar(aes(ymax = 1 - ll, ymin = 1 - ul), alpha = 1, linewidth = 0.8) +
      geom_point(aes(y = 1 - est), size = 1) +
      scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) +
      theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
      ggtitle(paste0(method.labels[[method]], "\nCvg: ",
                     round(resulstsumm_draw[[paste0(method, ".cvg")]] * 100, 0),
                     "%; Width: ", sprintf("%.2f", resulstsumm_draw[[paste0(method, ".width")]])))
  })
  names(plots) <- names(method.labels)



  ## Six methods, with Bias and RMSE in the titles
  six.methods <- c(
    "pBStacking.avg", "AIC.cAIC.conv",
    "SL.ls", "SL.poisson",
    "SL.10fold.ls", "SL.10fold.poisson"
  )

  six.titles <- c(
    "Stacking", "AIC average: conditional AIC",
    "LOO Super Learner: least squares", "LOO Super Learner: Poisson",
    "10-Fold Super Learner: least squares", "10-Fold Super Learner: Poisson"
  )

  six.plots <- plots[six.methods]

  for (i in seq_along(six.methods)) {
    method <- six.methods[i]

    six.plots[[i]] <- six.plots[[i]] +
      ggtitle(paste0(
        six.titles[i],
        "\nCvg: ",
        round(resulstsumm_draw[[paste0(method, ".cvg")]] * 100, 0),
        "%; Width: ",
        sprintf("%.2f", resulstsumm_draw[[paste0(method, ".width")]]),
        "\nBias: ",
        sprintf("%.3f", resulstsumm_draw[[paste0(method, ".bias")]]),
        "; RMSE: ",
        sprintf("%.3f", resulstsumm_draw[[paste0(method, ".rmse")]])
      ))
  }

  combined_plot_six <- wrap_plots(
    six.plots, ncol = 2, byrow = TRUE
  ) &
    theme(
      plot.title = element_text(face = "bold"),
      plot.margin = margin(5.5, 11, 5.5, 11)
    )

  ggsave(
    plot = combined_plot_six,
    filename = file.path(
      figurepath,
      paste0("supp2_selected_cvg_Nt", Nt.choose, "_ax", ax.choose, ".pdf")
    ),
    width = 12,
    height = 15
  )


  combined_plot <- wrap_plots(plots, ncol = 2)
  ggsave(plot = combined_plot,
         filename = file.path(figurepath, paste0("cvg_Nt", Nt.choose, "_ax", ax.choose, ".pdf")),
         width = 12, height = ceiling(length(plots) / 2) * 5, limitsize = FALSE)

  main.methods <- c(all.models, "pBStacking.avg",
                    "SL.ls", "SL.poisson",
                    "SL.10fold.ls", "SL.10fold.poisson",
                    "AIC.conventional.jk", "AIC.conventional.conv",
                    "AIC.cAIC.jk", "AIC.cAIC.conv")
  combined_plot <- wrap_plots(plots[main.methods], ncol = 2)
  ggsave(plot = combined_plot,
         filename = file.path(figurepath, paste0("main_cvg_Nt", Nt.choose, "_ax", ax.choose, ".pdf")),
         width = 12, height = ceiling(length(main.methods) / 2) * 5)

  ## Four DLNMs, conditional AIC, stacking, and BKMR-DLM
  selected.methods <- c(model.names, "cAIC", "pBStacking.avg", "bkmrDLM")
  combined_plot <- wrap_plots(plots[selected.methods], ncol = 2)
  ggsave(plot = combined_plot,
         filename = file.path(figurepath, paste0("selected_cvg_Nt", Nt.choose, "_ax", ax.choose, ".pdf")),
         width = 12, height = 20)
}
}



## plot the true functions f and g

library(ggplot2)

figurepath <- "figures"


g <- function(u) {
  4 + 4 * (pnorm(sqrt(pi / 2) * u / 150) - 0.5)
}

fx <- function(x) {
  ax <- 0.8
  4*x + ax*(sin(pi*((x+2)/4)) - 0.8)
}

## Plotting grids
x <- seq(-2.5, 2.5, length.out = 200)
u <- seq(-300, 200, length.out = 200)

fx.draw <- data.frame(x = x, fx = fx(x))
g.draw <- data.frame(u = u, g = g(u))


theme_set(theme_bw())
theme_replace(panel.grid.major = element_blank(), panel.grid.minor = element_blank())


GGPLOTTEXTSIZE <- 25
GGPLOTSTSIZE <- 24
GGPLOTLEGENDSIZE <- 23
PLOTWIDTH <- 12
PLOTHEIGHT <- 9

p.fx <- ggplot(data = fx.draw, aes(x = x, y = fx)) +
  geom_line(linewidth = 2) +
  xlab("x") + ylab(expression(f)) +
  theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text = element_text(size = GGPLOTLEGENDSIZE),
        plot.subtitle = element_text(size = GGPLOTSTSIZE),
        legend.spacing.y = grid::unit(0.9, "cm")) +
  ggtitle(expression(f))

ggsave(plot = p.fx,
       filename = file.path(figurepath, "supp-AppendixInteraction-f.pdf"),
       width = 0.8*PLOTWIDTH,
       height = 0.8*PLOTHEIGHT)


p.g <- ggplot(data = g.draw, aes(x = u, y = g)) +
  geom_line(linewidth = 2) +
  xlab("x") + ylab(expression(g)) +
  theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text = element_text(size = GGPLOTLEGENDSIZE),
        plot.subtitle = element_text(size = GGPLOTSTSIZE),
        legend.spacing.y = grid::unit(0.9, "cm")) +
  ggtitle(expression(g))


ggsave(plot = p.g,
       filename = file.path(figurepath, "supp-AppendixInteraction-g.pdf"),
       width = 0.8*PLOTWIDTH,
       height = 0.8*PLOTHEIGHT)
