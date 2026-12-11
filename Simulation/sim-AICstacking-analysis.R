## load packages
library(dplyr)
library(knitr)

## paths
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
                simresults6, simresults7,  simresults8, simresults9, simresults10,
                simresults11, simresults12, simresults13, simresults14, simresults15, 
                simresults16, simresults17, simresults18, simresults19, simresults20,
                simresults21, simresults22, simresults23, simresults24, simresults25, 
                simresults26, simresults27, simresults28, simresults29, simresults30)


pBStacking_weights <- function(p1, p2) {
  n <- length(p1)
  if(length(p2) != n) stop("p1 and p2 must be of the same length. ")
  
  loss <- function(w) {
    -1.0*mean(log(w*p1 + (1-w)*p2))
  }
  deriv_loss <- function(w) {
    -1.0*mean((p1 - p2)/(w*p1 + (1-w)*p2))
  }
  
  opt <- optim(par = 0.5,
               fn = loss,
               gr = deriv_loss,
               method = "L-BFGS-B",
               lower = 0,
               upper = 1)
  
  return(c(opt$par, 1-opt$par))
}



figurepath_root <- "figures/sim-AICstacking"


for (choosec in c("c")) {

figurepath <- file.path(figurepath_root, choosec)

cat(figurepath, "\n")
if (!dir.exists(figurepath)) dir.create(figurepath, recursive = TRUE)





set.seed(123)
ii <- 1
simresults_plot <- simresults
sumresults <- lapply(simresults_plot, function(results){
  tryCatch({
  cat(ii, " "); ii <<- ii + 1
  
  if(length(results) == 9){
    if(choosec == "c1") {
      results$eta.true.c <- results$eta.true.c1
      results$acmeDLNM$par.sample.acmeDLNM <- results$acmeDLNM$par.c1.sample.acmeDLNM
      results$acmeDLNM$par <- results$acmeDLNM$par.c1
      results$sidDLNM$par.sample.sidDLNM <- results$sidDLNM$par.c1.sample.sidDLNM
      results$sidDLNM$par <- results$sidDLNM$par.c1
    }
    if (choosec == "c2") {
      results$eta.true.c <- results$eta.true.c2
      results$acmeDLNM$par.sample.acmeDLNM <- results$acmeDLNM$par.c2.sample.acmeDLNM
      results$acmeDLNM$par <- results$acmeDLNM$par.c2
      results$sidDLNM$par.sample.sidDLNM <- results$sidDLNM$par.c2.sample.sidDLNM
      results$sidDLNM$par <- results$sidDLNM$par.c2
    }
    if (choosec == "c3") {
      results$eta.true.c <- results$eta.true.c3

      results$acmeDLNM$par.sample.acmeDLNM <- results$acmeDLNM$par.c3.sample.acmeDLNM
      results$acmeDLNM$par <- results$acmeDLNM$par.c3
      results$sidDLNM$par.sample.sidDLNM <- results$sidDLNM$par.c3.sample.sidDLNM
      results$sidDLNM$par <- results$sidDLNM$par.c3
    }


    para <- results$para
    Nt <- para[1]
    wltype <- para[2]
    ax <- as.numeric(para[3])
    aE <- as.numeric(para[4])
    
    if(ax == 1 | aE == 1) {
      return(NULL)
    }

    ax <- ax * 1.25
    aE <- aE * 1.25
    AIC.acmeDLNM <- results$acmeDLNM$AIC
    AIC.sidDLNM <- results$sidDLNM$AIC

    

    par.true <- results$acmeDLNM$par$par.true
    par.est.acmeDLNM <- results$acmeDLNM$par$est
    par.ll.acmeDLNM <- results$acmeDLNM$par$ll
    par.ul.acmeDLNM <- results$acmeDLNM$par$ul

    par.est.sidDLNM <- results$sidDLNM$par$est 
    par.ll.sidDLNM <- results$sidDLNM$par$ll
    par.ul.sidDLNM <- results$sidDLNM$par$ul
    



    weight.pBStacking <- pBStacking_weights(results$acmeDLNM$NCVresults$Pnei, results$sidDLNM$NCVresults$Pnei)[2]
    

    ## TRUE: select sidDLNM. FALSE: select acmeDLNM
    


    AIC.proposed <- (AIC.sidDLNM$AIC_proposed - AIC.acmeDLNM$AIC_proposed) < 0
    par.est.proposed <- ifelse(AIC.proposed, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.proposed <- ifelse(AIC.proposed, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.proposed <- ifelse(AIC.proposed, par.ul.sidDLNM, par.ul.acmeDLNM)  

    AIC.cAIC <- (AIC.sidDLNM$AIC_cAIC - AIC.acmeDLNM$AIC_cAIC) < 0
    par.est.cAIC <- ifelse(AIC.cAIC, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.cAIC <- ifelse(AIC.cAIC, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.cAIC <- ifelse(AIC.cAIC, par.ul.sidDLNM, par.ul.acmeDLNM)




    par.est.pBStacking.avg <- weight.pBStacking * par.est.sidDLNM + (1 - weight.pBStacking) * par.est.acmeDLNM

  
    par.sample.sidDLNM <- results$sidDLNM$par.sample.sidDLNM
    par.sample.acmeDLNM <- results$acmeDLNM$par.sample.acmeDLNM


    p.pBStacking <- rbinom(n=length(par.sample.sidDLNM), size=1, prob=weight.pBStacking)

    par.sample.pBStacking <- p.pBStacking * par.sample.sidDLNM + (1 - p.pBStacking) * par.sample.acmeDLNM

    par.ul.pBStacking.avg <- quantile(par.sample.pBStacking, 0.975)
    par.ll.pBStacking.avg <- quantile(par.sample.pBStacking, 0.025)


    return(data.frame(Nt = Nt,
                      wltype = wltype,
                      ax = ax,
                      aE = aE,
                      xi1 = 1 - weight.pBStacking,
                      AIC.proposed = AIC.proposed,
                      AIC.cAIC = AIC.cAIC,

                      par.true = par.true,
                      par.est.acmeDLNM = par.est.acmeDLNM,
                      par.ll.acmeDLNM = par.ll.acmeDLNM,
                      par.ul.acmeDLNM = par.ul.acmeDLNM,
                      
                      par.est.sidDLNM = par.est.sidDLNM,
                      par.ll.sidDLNM = par.ll.sidDLNM,
                      par.ul.sidDLNM = par.ul.sidDLNM,

                      

                      par.est.proposed = par.est.proposed,
                      par.ll.proposed = par.ll.proposed,
                      par.ul.proposed = par.ul.proposed,
                      par.est.cAIC = par.est.cAIC,
                      par.ll.cAIC = par.ll.cAIC,
                      par.ul.cAIC = par.ul.cAIC,





                      par.est.pBStacking.avg = par.est.pBStacking.avg,
                      par.ll.pBStacking.avg = par.ll.pBStacking.avg,
                      par.ul.pBStacking.avg = par.ul.pBStacking.avg
                      ))
  }
  }, error = function(e) {
    return(NULL)
  }
  )

}
)

AICresults <- data.table::rbindlist(sumresults)

resulstsumm <- AICresults %>%
  group_by(Nt, wltype, ax, aE) %>%
  filter(row_number() <= 1000) %>%
  summarise(acmeDLNM.bias = abs(mean(par.est.acmeDLNM - par.true)),
            # acmeDLNM.sd = sd(par.est.acmeDLNM),
            acmeDLNM.rmse = sqrt(mean((par.est.acmeDLNM - par.true)^2)),
            acmeDLNM.cvg = mean((par.ll.acmeDLNM <= par.true) & (par.ul.acmeDLNM >= par.true)),
            acmeDLNM.width = median(par.ul.acmeDLNM - par.ll.acmeDLNM),

            sidDLNM.bias = abs(mean(par.est.sidDLNM - par.true)),
            # sidDLNM.sd = sd(par.est.sidDLNM),
            sidDLNM.rmse = sqrt(mean((par.est.sidDLNM - par.true)^2)),
            sidDLNM.cvg = mean((par.ll.sidDLNM <= par.true) & (par.ul.sidDLNM >= par.true)),
            sidDLNM.width = median(par.ul.sidDLNM - par.ll.sidDLNM),




            cAIC.bias = abs(mean(par.est.cAIC - par.true)),
            cAIC.rmse = sqrt(mean((par.est.cAIC - par.true)^2)),
            cAIC.cvg = mean((par.ll.cAIC <= par.true) & (par.ul.cAIC >= par.true)),
            cAIC.width = median(par.ul.cAIC - par.ll.cAIC),




            proposed.bias = abs(mean(par.est.proposed - par.true)),
            # proposed.sd = sd(as.numeric(AIC.proposed) * par.est.sidDLNM + (1 - as.numeric(AIC.proposed)) * par.est.acmeDLNM),
            proposed.rmse = sqrt(mean((par.est.proposed - par.true)^2)),
            proposed.cvg = mean((par.ll.proposed <= par.true) & (par.ul.proposed >= par.true)),
            proposed.width = median(par.ul.proposed - par.ll.proposed),




            pBStacking.bias = abs(mean(par.est.pBStacking.avg - par.true)),
            pBStacking.rmse = sqrt(mean((par.est.pBStacking.avg - par.true)^2)),
            pBStacking.cvg = mean((par.ll.pBStacking.avg <= par.true) & (par.ul.pBStacking.avg >= par.true)),
            pBStacking.width = median(par.ul.pBStacking.avg - par.ll.pBStacking.avg),

            n = n()       
            )

## Collect stacking results; save them with the heatmap scales below.
stacking.Jan13 <- list(
  results = AICresults %>%
    select(Nt, wltype, ax, aE, par.true,
           par.est.pBStacking.avg, par.ll.pBStacking.avg, par.ul.pBStacking.avg),
  summary = resulstsumm %>%
    ungroup() %>%
    select(Nt, wltype, ax, aE, starts_with("pBStacking."), n),
  weights = AICresults %>%
    select(Nt, wltype, ax, aE, xi1),
  fill.scales = list()
)

if(TRUE) {

library(ggplot2)
library(patchwork)
library(scales)


## Distribution of stacking weight xi_1 across simulation replications
weight.draw <- AICresults %>%
  mutate(ax = factor(ax, levels = c(0, 0.25, 0.5, 0.75, 1)),
         aE = factor(aE, levels = c(1, 0.75, 0.5, 0.25, 0)))
p.weights <- ggplot(weight.draw, aes(x = xi1)) +
  geom_histogram(
    # aes(y = after_stat(density)),
    breaks = seq(0, 1, by = 0.05),
    fill = "grey55",
    color = "white"
  ) +
  facet_grid(
    aE ~ ax,
    drop = FALSE,
    switch = "both",
    labeller = label_value,
    axes = "all",
    axis.labels = "margins"
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    labels = c("0", "0.5", "1"),
    expand = expansion(mult = 0.08)
  ) +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])),
    title = expression(
      "Histogram of stacking weight " * xi *
        " for Single-Index ACE-DLNM"
    )
  ) +
  theme_bw(base_size = 18) +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(0.8, "lines"),
    axis.text.x = element_text(size = 14, color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.ticks.x = element_line(color = "black"),
    axis.ticks.y = element_line(color = "black"),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.x = element_text(size = 20),
    strip.text.y.left = element_text(size = 20, angle = 0),
    axis.title.x = element_text(size = 26),
    axis.title.y = element_text(size = 26),
    plot.title = element_text(face = "bold", size = 30)
  )


ggsave(plot = p.weights,
       filename = file.path(figurepath, "stacking_xi1_distribution_grid.pdf"),
       width = 14, height = 12)





### RMSE
yl <- min(c(resulstsumm$acmeDLNM.rmse, resulstsumm$sidDLNM.rmse, resulstsumm$proposed.rmse, resulstsumm$cAIC.rmse, resulstsumm$pBStacking.rmse))
yu <- max(c(resulstsumm$acmeDLNM.rmse, resulstsumm$sidDLNM.rmse, resulstsumm$proposed.rmse, resulstsumm$cAIC.rmse, resulstsumm$pBStacking.rmse))
p1 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = acmeDLNM.rmse)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)
                       ) +
  geom_text(aes(label = sprintf("%.1f", acmeDLNM.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])), 
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    # title = "ACME-DLNM RMSE (*10^-2)"
    title = "Single-Index ACE-DLNM"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "acmeDLNM_rmse_heatmap.pdf"), plot = p1, width = 6+2, height = 5)


p2 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = sidDLNM.rmse)) +
  geom_tile(color = "white") +
  # scale_fill_viridis_c(option = "magma", 
  #                      direction = -1,
  #                      limits = c(yl, yu),
  #                      labels = function(x) sprintf("%.1f", x*100)) +
  # scale_fill_gradientn(
  #   colours = c(
  #     colorRampPalette(c("#fdf0d7", "#C2654A", "#851d20ff"))(128)
  #   ),
  #   limits = c(yl, yu),
  #   values = rescale(c(yl, 0.03, yu)),
  #   labels = function(x) sprintf("%.1f", x*100)
  # ) +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", sidDLNM.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    # title = "SID-DLNM RMSE (*10^-2)"
    title = "Single-Index DRF-DLNM"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "sidDLNM_rmse_heatmap.pdf"), plot = p2, width = 6+2, height = 5)



p3 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = proposed.rmse)) +
  geom_tile(color = "white") +
  # scale_fill_viridis_c(option = "magma", 
  #                      direction = -1,
  #                      limits = c(yl, yu),
  #                      labels = function(x) sprintf("%.1f", x*100)) +
  # scale_fill_gradientn(
  #   colours = c(
  #     colorRampPalette(c("#fdf0d7", "#C2654A", "#851d20ff"))(128)
  #   ),
  #   limits = c(yl, yu),
  #   values = rescale(c(yl, 0.03, yu)),
  #   labels = function(x) sprintf("%.1f", x*100)
  # ) +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", proposed.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Adjusted AIC"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "proposed_rmse_heatmap.pdf"), plot = p3, width = 6+2, height = 5)




p5 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = cAIC.rmse)) +
  geom_tile(color = "white") +
  # scale_fill_viridis_c(option = "magma", 
  #                      direction = -1,
  #                      limits = c(yl, yu),
  #                      labels = function(x) sprintf("%.1f", x*100)) +
  # scale_fill_gradientn(
  #   colours = c(
  #     colorRampPalette(c("#fdf0d7", "#C2654A", "#851d20ff"))(128)
  #   ),
  #   limits = c(yl, yu),
  #   values = rescale(c(yl, 0.03, yu)),
  #   labels = function(x) sprintf("%.1f", x*100)
  # ) +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", cAIC.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    # title = "Conditional AIC RMSE (*10^-2)"
    title = "Conditional AIC"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "cAIC_rmse_heatmap.pdf"), plot = p5, width = 6+2, height = 5)

















p11 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBStacking.rmse)) +
  geom_tile(color = "white") +
  # scale_fill_viridis_c(option = "magma", 
  #                      direction = -1,
  #                      limits = c(yl, yu),
  #                      labels = function(x) sprintf("%.1f", x*100)) +
  # scale_fill_gradientn(
  #   colours = c(
  #     colorRampPalette(c("#fdf0d7", "#C2654A", "#851d20ff"))(128)
  #   ),
  #   limits = c(yl, yu),
  #   values = rescale(c(yl, 0.03, yu)),
  #   labels = function(x) sprintf("%.1f", x*100)
  # ) +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", pBStacking.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    # title = "pseudo Bayesian Stacking RMSE (*10^-2)"
    title = "Stacking"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "pBStacking_rmse_heatmap.pdf"), plot = p11, width = 6+2, height = 5)

## Save the same palette, limits and colour positions used above.
stacking.Jan13$fill.scales$rmse <- list(
  option = "magma", direction = -1, limits = c(yl, yu),
  values = rescale(c(yl, 0.03, yu))
)





plots <- list(p1,p2, p3,p5, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 3)) &
  theme(legend.position = "right")
  
ggsave(filename = file.path(figurepath, "rmse_heatmap.pdf"), plot = combined_plot, width = 2*6, height = 7*5 / 2)




plots <- list(p1,p2, p3,p5, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 3)) &
  theme(legend.position = "right")

ggsave(filename = file.path(figurepath, "appendix_rmse_heatmap.pdf"), plot = combined_plot, width = 2*6+2, height = 7*5 / 2)


combined_plot_show <- (p1 + p2) / (p5 + p11) + 
  plot_layout(guides = "collect") &
  theme(legend.position = "right", plot.title = element_text(face = "bold")) 
# plots <- list(p1,p2, p5, p11)
# combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
#   plot_layout(guides = "collect", heights = rep(1, 2)) &
#   theme(legend.position = "right")
combined_plot_show <- combined_plot_show + plot_annotation(title = expression(RMSE), #expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")")
    theme = theme(
        plot.title = element_text(size = 35, face = "bold", hjust = 0.45)
    ))
ggsave(filename = file.path(figurepath, "main_rmse_heatmap.pdf"), plot = combined_plot_show, width = 2*6 + 2, height = 2*6)

## Additional version with the legend centered at the bottom.
combined_plot_show2 <- combined_plot_show &
  theme(legend.position = "bottom",
        legend.justification = "center",
        legend.box.just = "center") &
  guides(fill = guide_colourbar(direction = "horizontal",
                                barwidth = grid::unit(12, "cm")))

ggsave(filename = file.path(figurepath, "main_rmse_heatmap2.pdf"),
       plot = combined_plot_show2, width = 2*6, height = 2*6 + 1)




### Bias
yl <- 0
yu <- max(c(resulstsumm$acmeDLNM.bias, resulstsumm$sidDLNM.bias, resulstsumm$proposed.bias, resulstsumm$pBStacking.bias))
p1 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = acmeDLNM.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", acmeDLNM.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    # title = "ACME-DLNM Bias (*10^-3)"
    title = "Single-Index ACE-DLNM"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "acmeDLNM_bias_heatmap.pdf"), plot = p1, width = 6+2, height = 5)



p2 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = sidDLNM.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", sidDLNM.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "Single-Index DRF-DLNM"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "sidDLNM_bias_heatmap.pdf"), plot = p2, width = 6+2, height = 5)



p3 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = proposed.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", proposed.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "Adjusted AIC"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "proposed_bias_heatmap.pdf"), plot = p3, width = 6+2, height = 5)





p5 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = cAIC.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", cAIC.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "Conditional AIC"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )

ggsave(filename = file.path(figurepath, "cAIC_bias_heatmap.pdf"), plot = p5, width = 6+2, height = 5)














p11 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBStacking.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", pBStacking.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "Stacking"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "pBStacking_bias_heatmap.pdf"), plot = p11, width = 6+2, height = 5)

stacking.Jan13$fill.scales$bias <- list(
  option = "magma", direction = -1, limits = c(yl, yu)
)





plots <- list(p1,p2, p3,p5, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 3)) &
  theme(legend.position = "right")

ggsave(filename = file.path(figurepath, "bias_heatmap.pdf"), plot = combined_plot, width = 2*6, height = 7*5 / 2)



plots <- list(p1,p2, p3,p5, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 3)) &
  theme(legend.position = "right")


ggsave(filename = file.path(figurepath, "appendix_bias_heatmap.pdf"), plot = combined_plot, width = 2*6+2, height = 7*5 / 2)



combined_plot_show <- (p1 + p2) / (p5 + p11) + 
  plot_layout(guides = "collect") &
  theme(legend.position = "right", plot.title = element_text(face = "bold")) 
  
combined_plot_show <- combined_plot_show + plot_annotation(title = expression(Bias), #expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")")
    theme = theme(
        plot.title = element_text(size = 35, face = "bold", hjust = 0.45) 
    ))
ggsave(filename = file.path(figurepath, "main_bias_heatmap.pdf"), plot = combined_plot_show, width = 2*6 + 2, height = 2*6)

## Additional version with the legend centered at the bottom.
combined_plot_show2 <- combined_plot_show &
  theme(legend.position = "bottom",
        legend.justification = "center",
        legend.box.just = "center") &
  guides(fill = guide_colourbar(direction = "horizontal",
                                barwidth = grid::unit(12, "cm")))

ggsave(filename = file.path(figurepath, "main_bias_heatmap2.pdf"),
       plot = combined_plot_show2, width = 2*6, height = 2*6 + 1)



### Cvg
library(ggplot2)
library(viridisLite); library(scales)
yl <- min(c(resulstsumm$acmeDLNM.cvg, resulstsumm$sidDLNM.cvg, resulstsumm$cAIC.cvg, resulstsumm$pBStacking.cvg))
yu <- max(c(resulstsumm$acmeDLNM.cvg, resulstsumm$sidDLNM.cvg, resulstsumm$cAIC.cvg, resulstsumm$pBStacking.cvg))

# https://es.pinterest.com/pin/2674081023331264/
p1 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = acmeDLNM.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,  # 0.68–0.95 segment
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(acmeDLNM.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Single-Index ACE-DLNM"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "acmeDLNM_cvg_heatmap.pdf"), plot = p1, width = 6+2, height = 5)

p2 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = sidDLNM.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,  # 0.68–0.95 segment
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(sidDLNM.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Single-Index DRF-DLNM"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "sidDLNM_cvg_heatmap.pdf"), plot = p2, width = 6+2, height = 5)


p3 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = proposed.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,  # 0.68–0.95 segment
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(proposed.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Adjusted AIC"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "proposed_cvg_heatmap.pdf"), plot = p3, width = 6+2, height = 5)



p5 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = cAIC.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,  # 0.68–0.95 segment
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(cAIC.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Conditional AIC"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "cAIC_cvg_heatmap.pdf"), plot = p5, width = 6+2, height = 5)














p11 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBStacking.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128),
      "#fedea3",                                        
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)   
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(pBStacking.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Stacking"
  ) +
  theme_minimal(base_size = 19) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 12)
  ) + 
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) + 
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  )
ggsave(filename = file.path(figurepath, "pBStacking_cvg_heatmap.pdf"), plot = p11, width = 6+2, height = 5)

stacking.Jan13$fill.scales$cvg <- list(
  colours = c(colorRampPalette(c("#851d20ff", "#C2654A", "#fedea3"))(128),
              "#fedea3", colorRampPalette(c("#fedea3", "#005c60ff"))(128)),
  limits = c(yl, 1),
  values = rescale(c(yl, 0.8, 0.95, 0.97, 1))
)
saveRDS(stacking.Jan13,
        file = file.path(resultpath, paste0("sim4-AIC-Jan13-stacking-", choosec, ".rds")))





library(patchwork)

plots <- list(p1,p2, p3,p5, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 3)) &
  theme(legend.position = "right")

ggsave(filename = file.path(figurepath, "cvg_heatmap.pdf"), plot = combined_plot, width = 2*6, height = 3*5)



plots <- list(p1,p2, p3,p5, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 3)) &
  theme(legend.position = "right")


ggsave(filename = file.path(figurepath, "appendix_cvg_heatmap.pdf"), plot = combined_plot, width = 2*6+2, height = 7*5 / 2)



combined_plot_show <- (p1 + p2) / (p5 + p11) + 
  plot_layout(guides = "collect") &
  theme(legend.position = "right", plot.title = element_text(face = "bold")) 

combined_plot_show <- combined_plot_show + plot_annotation(title = expression(Coverage), #expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")")
    theme = theme(
        plot.title = element_text(size = 35, face = "bold", hjust = 0.45) 
    ))
ggsave(filename = file.path(figurepath, "main_cvg_heatmap.pdf"), plot = combined_plot_show, width = 2*6 + 2, height = 2*6)


combined_plot_show2 <- combined_plot_show &
  theme(legend.position = "bottom",
        legend.justification = "center",
        legend.box.just = "center") &
  guides(fill = guide_colourbar(direction = "horizontal",
                                barwidth = grid::unit(12, "cm")))

ggsave(filename = file.path(figurepath, "main_cvg_heatmap2.pdf"),
       plot = combined_plot_show2, width = 2*6, height = 2*6 + 1)


}


## draw figures
if(TRUE) {

for (plot.aE in c(0.0, 0.25, 0.5, 0.75, 1.0)) {
for (plot.ax in c(0.0, 0.25, 0.5, 0.75, 1.0)) {


aE.choose <- plot.aE
ax.choose <- plot.ax
df.draw <- filter(AICresults, aE == aE.choose, ax == ax.choose)[1:50,]
resulstsumm_draw <- filter(resulstsumm, aE == aE.choose, ax == ax.choose)
df.draw$iter <- 1:nrow(df.draw)
yu <- 1-min(c(df.draw$par.ll.sidDLNM, df.draw$par.ll.acmeDLNM, df.draw$par.ll.pBStacking.avg))
yl <- 1-max(c(df.draw$par.ul.sidDLNM, df.draw$par.ul.acmeDLNM, df.draw$par.ul.pBStacking.avg))
library(ggplot2)
p.sidDLNM <- df.draw %>% mutate(contain = ifelse((par.ll.sidDLNM <= par.true) & (par.ul.sidDLNM >= par.true), TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.sidDLNM, ymin = 1-par.ul.sidDLNM), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.sidDLNM), size = 1) + 
  # scale_color_manual(values = c("TRUE" = "lightblue", "FALSE" = "blue")) +  
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) +  
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  ggtitle(paste0("Single-Index DRF-DLNM \nCvg: ", round(resulstsumm_draw$sidDLNM.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$sidDLNM.width)))
  
p.acmeDLNM <- df.draw %>% mutate(contain = ifelse(par.ll.acmeDLNM <= par.true & par.ul.acmeDLNM >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.acmeDLNM, ymin = 1-par.ul.acmeDLNM), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.acmeDLNM), size = 1) + 
  # scale_color_manual(values = c("TRUE" = "#FFB3B3", "FALSE" = "firebrick")) + 
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) +  
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  ggtitle(paste0("Single-Index ACE-DLNM \nCvg: ", round(resulstsumm_draw$acmeDLNM.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$acmeDLNM.width)))


p.proposed <- df.draw %>% mutate(contain = ifelse(par.ll.proposed <= par.true & par.ul.proposed >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.proposed, ymin = 1-par.ul.proposed), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.proposed), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("Adjusted AIC \nCvg: ", round(resulstsumm_draw$proposed.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$proposed.width)))



p.cAIC <- df.draw %>% mutate(contain = ifelse(par.ll.cAIC <= par.true & par.ul.cAIC >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.cAIC, ymin = 1-par.ul.cAIC), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.cAIC), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("Conditional AIC \nCvg: ", round(resulstsumm_draw$cAIC.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$cAIC.width)))  

p.pBStacking <- df.draw %>% mutate(contain = ifelse(par.ll.pBStacking.avg <= par.true & par.ul.pBStacking.avg >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.pBStacking.avg, ymin = 1-par.ul.pBStacking.avg), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.pBStacking.avg), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("Stacking \nCvg: ", round(resulstsumm_draw$pBStacking.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$pBStacking.width)))
p.null <- ggplot() + theme_void() + ggtitle("")

library(patchwork)
combined_plot <- (p.acmeDLNM + p.sidDLNM) / (p.proposed + p.cAIC) / (p.pBStacking + p.null)
ggsave(combined_plot, filename = file.path(figurepath, paste0("cvg_aE", aE.choose, "ax", ax.choose, ".pdf")), width = 12, height = 3*5)


combined_plot <- (p.acmeDLNM + p.sidDLNM) / (p.cAIC + p.pBStacking) &
  theme(plot.title = element_text(face = "bold")) 
ggsave(combined_plot, filename = file.path(figurepath, paste0("main_cvg_aE", aE.choose, "ax", ax.choose, ".pdf")), width = 12, height = 10)


combined_plot <- p.acmeDLNM +
  plot_spacer() +
  p.sidDLNM +
  plot_spacer() +
  p.pBStacking +
  plot_layout(widths = c(1, 0.02, 1, 0.02, 1)) &
  theme(plot.title = element_text(face = "bold"))
ggsave(combined_plot, filename = file.path(figurepath, paste0("main2_cvg_aE", aE.choose, "ax", ax.choose, ".pdf")), width = 17, height = 5)



}
}


}



}

