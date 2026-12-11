library(dplyr)
library(ggplot2)
library(patchwork)
library(scales)

resultpath <- "results"

load(file = file.path(resultpath, "sim-AICstacking-SL-results-1.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-2.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-3.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-4.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-5.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-6.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-7.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-8.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-9.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-10.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-11.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-12.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-13.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-14.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-15.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-16.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-17.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-18.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-19.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-20.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-21.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-22.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-23.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-24.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-25.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-26.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-27.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-28.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-29.RData"))
load(file = file.path(resultpath, "sim-AICstacking-SL-results-30.RData"))

simresults <- c(simresults1, simresults2, simresults3, simresults4, simresults5, 
                simresults6, simresults7, simresults8, simresults9, simresults10, 
                simresults11, simresults12, simresults13, simresults14, simresults15, 
                simresults16, simresults17, simresults18, simresults19, simresults20, 
                simresults21, simresults22, simresults23, simresults24, simresults25, 
                simresults26, simresults27, simresults28, simresults29, simresults30
                )

figurepath_root <- "figures/sim-AICstacking-SL"

methods <- c("pBStacking", "AIC.cAIC.conv", "SL.ls", "SL.poisson",
             "SL.10fold.ls", "SL.10fold.poisson")
method.titles <- c("Stacking", "AIC average: Conditional AIC",
                   "LOO Super Learner: least squares", "LOO Super Learner: Poisson",
                   "10-Fold Super Learner: least squares", "10-Fold Super Learner: Poisson")
names(method.titles) <- methods

for (choosec in c("c")) {

figurepath <- file.path(figurepath_root, choosec)
if (!dir.exists(figurepath)) dir.create(figurepath, recursive = TRUE)

## Stacking comes from the saved analysis.
stacking.Jan13 <- readRDS(
  file.path(resultpath, paste0("sim4-AICstacking.rds"))
)

ii <- 1
sumresults <- lapply(simresults, function(results) {
  tryCatch({
    cat(ii, " "); ii <<- ii + 1
    if (is.list(results) && !is.null(results$para)) {
      para <- results$para
      Nt <- para[1]
      wltype <- para[2]
      ax <- as.numeric(para[3])
      aE <- as.numeric(para[4])
      if (ax == 1 | aE == 1) return(NULL)
      ax <- ax * 1.25
      aE <- aE * 1.25

      data.frame(
        Nt = Nt, wltype = wltype, ax = ax, aE = aE,
        method = methods[-1],
        xi1 = vapply(list(results$AIC$par$AIC_cAIC,
                          results$SL$par$least.squares,
                          results$SL$par$poisson,
                          results$SL$par.10fold$least.squares,
                          results$SL$par.10fold$poisson),
                     function(x) as.numeric(x$weights["acmeDLNM"])[1], numeric(1)),
        par.true = results$acmeDLNM$par$par.true,
        par.est = c(results$AIC$par$AIC_cAIC$estimate,
                    results$SL$par$least.squares$estimate,
                    results$SL$par$poisson$estimate,
                    results$SL$par.10fold$least.squares$estimate,
                    results$SL$par.10fold$poisson$estimate),
        par.ll = c(results$AIC$par$AIC_cAIC$ci.conventional[1],
                   results$SL$par$least.squares$ci[1],
                   results$SL$par$poisson$ci[1],
                   results$SL$par.10fold$least.squares$ci[1],
                   results$SL$par.10fold$poisson$ci[1]),
        par.ul = c(results$AIC$par$AIC_cAIC$ci.conventional[2],
                   results$SL$par$least.squares$ci[2],
                   results$SL$par$poisson$ci[2],
                   results$SL$par.10fold$least.squares$ci[2],
                   results$SL$par.10fold$poisson$ci[2])
      )
    }
  }, error = function(e) {
    cat("Error in processing one simulation result: ", conditionMessage(e), "\n")
    NULL
  })
})
nov4.results <- bind_rows(sumresults)
if (nrow(nov4.results) == 0) stop("No usable Nov4 results.")

jan13.results <- stacking.Jan13$results %>%
  transmute(Nt, wltype, ax, aE, method = "pBStacking", par.true,
            par.est = par.est.pBStacking.avg,
            par.ll = par.ll.pBStacking.avg,
            par.ul = par.ul.pBStacking.avg)
plot.results <- bind_rows(jan13.results, select(nov4.results, -xi1))

resulstsumm <- plot.results %>%
  group_by(Nt, wltype, ax, aE, method) %>%
  filter(row_number() <= 1000) %>%
  summarise(bias = abs(mean(par.est - par.true)),
            rmse = sqrt(mean((par.est - par.true)^2)),
            cvg = mean(par.ll <= par.true & par.ul >= par.true),
            width = median(par.ul - par.ll),
            n = n(), .groups = "drop")

weight.draw <- bind_rows(
  stacking.Jan13$weights %>% mutate(method = "pBStacking"),
  nov4.results %>% select(Nt, wltype, ax, aE, method, xi1)
) %>%
  filter(is.finite(xi1)) %>%
  mutate(ax = factor(ax, levels = c(0, 0.25, 0.5, 0.75, 1)),
         aE = factor(aE, levels = c(1, 0.75, 0.5, 0.25, 0)),
         method = factor(method, levels = methods))

weight.files <- c("stacking", "AIC_cAIC", "SL_LOO_ls", "SL_LOO_poisson",
                  "SL_10fold_ls", "SL_10fold_poisson")
names(weight.files) <- methods

## RMSE, bias and coverage heatmaps
for (metric in c("rmse", "bias", "cvg")) {

  if (metric == "rmse") {
    fill.scale <- do.call(scale_fill_viridis_c,
                          c(stacking.Jan13$fill.scales$rmse,
                            list(labels = function(x) sprintf("%.1f", x * 100))))
    fill.title <- expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")")
    figure.title <- "RMSE"
    text.colour <- "#A87C00"
  }
  if (metric == "bias") {
    fill.scale <- do.call(scale_fill_viridis_c,
                          c(stacking.Jan13$fill.scales$bias,
                            list(labels = function(x) sprintf("%.1f", x * 1000))))
    fill.title <- expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")")
    figure.title <- "Bias"
    text.colour <- "#996f04ff"
  }
  if (metric == "cvg") {
    fill.scale <- do.call(scale_fill_gradientn,
                          c(stacking.Jan13$fill.scales$cvg,
                            list(labels = function(x) round(x * 100, 0))))
    fill.title <- expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")")
    figure.title <- "Coverage"
    text.colour <- "#996f04ff"
  }

  selected.plots <- list()
  for (method.choose in methods) {
    plot.data <- resulstsumm %>% filter(method == method.choose)
    plot.data$value <- plot.data[[metric]]
    plot.data$label <- if (metric == "rmse") sprintf("%.1f", plot.data$value * 100) else
      if (metric == "bias") sprintf("%.1f", plot.data$value * 1000) else
        as.character(round(plot.data$value * 100, 0))

    selected.plots[[method.choose]] <- ggplot(plot.data, aes(x = ax, y = aE, fill = value)) +
      geom_tile(color = "white") +
      fill.scale +
      geom_text(aes(label = label), color = text.colour, size = 7.5, fontface = "bold") +
      labs(x = expression(nonlinearity~(f[DRF])),
           y = expression(nonlinearity~(f[ACE])),
           fill = fill.title,
           title = sub("Super Learner: ", "Super Learner:\n",
                       method.titles[[method.choose]], fixed = TRUE)) +
      theme_minimal(base_size = 19) +
      theme(panel.grid = element_blank(),
            axis.text = element_text(color = "black"),
            legend.text = element_text(size = 12)) +
      scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1)) +
      scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1))
  }

  combined_plot_selected <- wrap_plots(selected.plots, ncol = 2, byrow = TRUE) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right", plot.title = element_text(face = "bold"))
  combined_plot_selected <- combined_plot_selected +
    plot_annotation(title = figure.title,
                    theme = theme(plot.title = element_text(size = 35, face = "bold", hjust = 0.45)))
  ggsave(filename = file.path(figurepath, paste0("mainsim_selected_", metric, "_heatmap.pdf")),
         plot = combined_plot_selected, width = 2*6 + 2, height = 3*6)
}


for (plot.aE in c(0, 0.25, 0.5, 0.75, 1)) {
for (plot.ax in c(0, 0.25, 0.5, 0.75, 1)) {

  df.draw <- plot.results %>%
    filter(aE == plot.aE, ax == plot.ax) %>%
    group_by(method) %>%
    slice_head(n = 50) %>%
    mutate(iter = row_number(), contain = par.ll <= par.true & par.ul >= par.true) %>%
    ungroup()
  resulstsumm_draw <- resulstsumm %>% filter(aE == plot.aE, ax == plot.ax)
  selected.limits <- range(c(1 - df.draw$par.true, 1 - df.draw$par.ll, 1 - df.draw$par.ul),
                           na.rm = TRUE)

  selected.plots <- list()
  for (method.choose in methods) {
    plot.data <- df.draw %>% filter(method == method.choose)
    summary.data <- resulstsumm_draw %>% filter(method == method.choose)
    selected.plots[[method.choose]] <- ggplot(plot.data, aes(x = iter, color = contain)) +
      coord_flip(ylim = selected.limits, clip = "on") +
      theme_classic() +
      theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
      guides(color = "none") + ylab(expression(Delta(10 * "%"))) +
      theme(plot.title = element_text(size = 18, face = "bold")) +
      geom_hline(aes(yintercept = 1 - par.true), color = "black", linetype = "dashed", linewidth = 0.6) +
      geom_errorbar(aes(ymax = 1 - par.ll, ymin = 1 - par.ul), alpha = 1, linewidth = 0.8) +
      geom_point(aes(y = 1 - par.est), size = 1) +
      scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) +
      theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
      ggtitle(paste0(method.titles[[method.choose]], "\nCvg: ",
                     round(summary.data$cvg * 100, 0),
                     "%; Width:", sprintf("%.2f", summary.data$width)))
  }

  combined_plot_selected <- wrap_plots(selected.plots, ncol = 2, byrow = TRUE) &
    theme(plot.title = element_text(face = "bold"),
          plot.margin = margin(5.5, 11, 5.5, 11))
  ggsave(plot = combined_plot_selected,
         filename = file.path(figurepath, paste0("mainsim_selected_cvg_aE", plot.aE, "ax", plot.ax, ".pdf")),
         width = 12, height = 3*5)
}
}

}
