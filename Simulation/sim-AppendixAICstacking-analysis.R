
## load packages
library(dplyr)
library(knitr)

## paths
resultpath <- "results"




load(file = file.path(resultpath, "sim-AppendixAICstacking-results-1.RData"))
load(file = file.path(resultpath, "sim-AppendixAICstacking-results-2.RData"))
load(file = file.path(resultpath, "sim-AppendixAICstacking-results-3.RData"))
load(file = file.path(resultpath, "sim-AppendixAICstacking-results-4.RData"))
load(file = file.path(resultpath, "sim-AppendixAICstacking-results-5.RData"))
load(file = file.path(resultpath, "sim-AppendixAICstacking-results-6.RData"))




simresults <- c(simresults1, simresults2, simresults3, simresults4, simresults5, simresults6)


source("pBStacking_weights.R")

figurepath_root <- "figures/sim-AppendixAICstacking"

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

  if(is.list(results) && all(c("para", "acmeDLNM", "sidDLNM") %in% names(results))){
    


    para <- results$para
    Nt <- para[1]
    wltype <- para[2]
    ax <- as.numeric(para[3])
    aE <- as.numeric(para[4])
    
    
    AIC.acmeDLNM <- results$acmeDLNM$AIC
    AIC.sidDLNM <- results$sidDLNM$AIC

    if(is.null(AIC.acmeDLNM$AIC_proposed)) {
      AIC.acmeDLNM$AIC_proposed <- AIC.acmeDLNM$AIC_cAIC

      AIC.sidDLNM$AIC_proposed <- AIC.sidDLNM$AIC_cAIC
    }
    

    par.true <- results$acmeDLNM$par$par.true
    par.est.acmeDLNM <- results$acmeDLNM$par$est
    par.ll.acmeDLNM <- results$acmeDLNM$par$ll
    par.ul.acmeDLNM <- results$acmeDLNM$par$ul

    par.est.sidDLNM <- results$sidDLNM$par$est 
    par.ll.sidDLNM <- results$sidDLNM$par$ll
    par.ul.sidDLNM <- results$sidDLNM$par$ul
    



    weight.pBStacking <- pBStacking_weights(results$acmeDLNM$NCVresults$Pnei, results$sidDLNM$NCVresults$Pnei)[2]
    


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


    ## Saved Super Learner results
    ## For choosec = "c": par and par.10fold.
    par.name <- if (choosec == "c") "par" else paste0("par.", choosec)
    SL.results <- results[["SL"]][[par.name]]
    SL.results.10fold <- results[["SL"]][[paste0(par.name, ".10fold")]]

    par.est.SL.ls <- as.numeric(SL.results$least.squares[["estimate"]])[1]
    par.ll.SL.ls <- as.numeric(SL.results$least.squares[["ci"]])[1]
    par.ul.SL.ls <- as.numeric(SL.results$least.squares[["ci"]])[2]

    par.est.SL.poisson <- as.numeric(SL.results$poisson[["estimate"]])[1]
    par.ll.SL.poisson <- as.numeric(SL.results$poisson[["ci"]])[1]
    par.ul.SL.poisson <- as.numeric(SL.results$poisson[["ci"]])[2]

    par.est.SL.10fold.ls <- as.numeric(SL.results.10fold$least.squares[["estimate"]])[1]
    par.ll.SL.10fold.ls <- as.numeric(SL.results.10fold$least.squares[["ci"]])[1]
    par.ul.SL.10fold.ls <- as.numeric(SL.results.10fold$least.squares[["ci"]])[2]

    par.est.SL.10fold.poisson <- as.numeric(SL.results.10fold$poisson[["estimate"]])[1]
    par.ll.SL.10fold.poisson <- as.numeric(SL.results.10fold$poisson[["ci"]])[1]
    par.ul.SL.10fold.poisson <- as.numeric(SL.results.10fold$poisson[["ci"]])[2]






    return(data.frame(Nt = Nt,
                      wltype = wltype,
                      ax = ax,
                      aE = aE,
                      AIC.proposed = AIC.proposed,
                      AIC.cAIC = AIC.cAIC,

                      par.est.SL.ls = par.est.SL.ls,
                      par.ll.SL.ls = par.ll.SL.ls,
                      par.ul.SL.ls = par.ul.SL.ls,
                      par.est.SL.poisson = par.est.SL.poisson,
                      par.ll.SL.poisson = par.ll.SL.poisson,
                      par.ul.SL.poisson = par.ul.SL.poisson,
                      par.est.SL.10fold.ls = par.est.SL.10fold.ls,
                      par.ll.SL.10fold.ls = par.ll.SL.10fold.ls,
                      par.ul.SL.10fold.ls = par.ul.SL.10fold.ls,
                      par.est.SL.10fold.poisson = par.est.SL.10fold.poisson,
                      par.ll.SL.10fold.poisson = par.ll.SL.10fold.poisson,
                      par.ul.SL.10fold.poisson = par.ul.SL.10fold.poisson,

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
  filter(ax == 1, aE == 1) %>%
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
            n = n()       
            )
resulstsumm$n

## Display the added Super Learner results.
print(resulstsumm %>%
        select(Nt, wltype, ax, aE, starts_with("SL."), n) %>%
        knitr::kable(digits = 4, row.names = FALSE))


resulstsumm$acmeDLNM.bias
resulstsumm$acmeDLNM.rmse

resulstsumm$sidDLNM.bias
resulstsumm$sidDLNM.rmse

resulstsumm$cAIC.bias
resulstsumm$cAIC.rmse

resulstsumm$pBStacking.bias
resulstsumm$pBStacking.rmse





library(ggplot2)
library(patchwork)


## draw figures
if(TRUE) {

for (plot.aE in c(1.0)) {
for (plot.ax in c(1.0)) {
# for (iii in c(1,2)) {

aE.choose <- plot.aE
ax.choose <- plot.ax
df.draw <- head(filter(AICresults, aE == aE.choose, ax == ax.choose), 50)
resulstsumm_draw <- filter(resulstsumm, aE == aE.choose, ax == ax.choose)
df.draw$iter <- 1:nrow(df.draw)
yu <- 1-min(c(df.draw$par.ll.sidDLNM, df.draw$par.ll.acmeDLNM, df.draw$par.ll.pBStacking.avg,
                df.draw$par.ll.SL.ls,
                df.draw$par.ll.SL.poisson,
                df.draw$par.ll.SL.10fold.ls,
                df.draw$par.ll.SL.10fold.poisson), na.rm = TRUE)
yl <- 1-max(c(df.draw$par.ul.sidDLNM, df.draw$par.ul.acmeDLNM, df.draw$par.ul.pBStacking.avg,
                df.draw$par.ul.SL.ls,
                df.draw$par.ul.SL.poisson,
                df.draw$par.ul.SL.10fold.ls,
                df.draw$par.ul.SL.10fold.poisson), na.rm = TRUE)
library(ggplot2)
# mean((par.ll.sidDLNM <= par.true) & (par.ul.sidDLNM >= par.true))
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
p.SL.ls <- df.draw %>% mutate(contain = ifelse(par.ll.SL.ls <= par.true & par.ul.SL.ls >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) +
  ylim(yl, yu) +
  theme(plot.title = element_text(size = 18, face = "bold")) +
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) +
  geom_errorbar(aes(ymax = 1-par.ll.SL.ls, ymin = 1-par.ul.SL.ls), alpha = 1, linewidth = 0.8) +
  geom_point(aes(y = 1-par.est.SL.ls), size = 1) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) +
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  ggtitle(paste0("LOO Super Learner: least squares \nCvg: ", round(resulstsumm_draw$SL.ls.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$SL.ls.width)))

p.SL.poisson <- df.draw %>% mutate(contain = ifelse(par.ll.SL.poisson <= par.true & par.ul.SL.poisson >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) +
  ylim(yl, yu) +
  theme(plot.title = element_text(size = 18, face = "bold")) +
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) +
  geom_errorbar(aes(ymax = 1-par.ll.SL.poisson, ymin = 1-par.ul.SL.poisson), alpha = 1, linewidth = 0.8) +
  geom_point(aes(y = 1-par.est.SL.poisson), size = 1) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) +
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  ggtitle(paste0("LOO Super Learner: Poisson \nCvg: ", round(resulstsumm_draw$SL.poisson.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$SL.poisson.width)))

p.SL.10fold.ls <- df.draw %>% mutate(contain = ifelse(par.ll.SL.10fold.ls <= par.true & par.ul.SL.10fold.ls >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) +
  ylim(yl, yu) +
  theme(plot.title = element_text(size = 18, face = "bold")) +
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) +
  geom_errorbar(aes(ymax = 1-par.ll.SL.10fold.ls, ymin = 1-par.ul.SL.10fold.ls), alpha = 1, linewidth = 0.8) +
  geom_point(aes(y = 1-par.est.SL.10fold.ls), size = 1) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) +
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  ggtitle(paste0("10-Fold Super Learner: least squares \nCvg: ", round(resulstsumm_draw$SL.10fold.ls.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$SL.10fold.ls.width)))

p.SL.10fold.poisson <- df.draw %>% mutate(contain = ifelse(par.ll.SL.10fold.poisson <= par.true & par.ul.SL.10fold.poisson >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) +
  ylim(yl, yu) +
  theme(plot.title = element_text(size = 18, face = "bold")) +
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) +
  geom_errorbar(aes(ymax = 1-par.ll.SL.10fold.poisson, ymin = 1-par.ul.SL.10fold.poisson), alpha = 1, linewidth = 0.8) +
  geom_point(aes(y = 1-par.est.SL.10fold.poisson), size = 1) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) +
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  ggtitle(paste0("10-Fold Super Learner: Poisson \nCvg: ", round(resulstsumm_draw$SL.10fold.poisson.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$SL.10fold.poisson.width)))

p.null <- ggplot() + theme_void() + ggtitle("")

library(patchwork)
combined_plot <- (p.acmeDLNM + p.sidDLNM) / (p.proposed + p.cAIC) / (p.pBStacking + p.null) /
  (p.SL.ls + p.SL.poisson) /
  (p.SL.10fold.ls + p.SL.10fold.poisson)
ggsave(combined_plot, filename = file.path(figurepath, paste0("cvg_aE", aE.choose, "ax", ax.choose, ".pdf")), width = 12, height = 5*5, limitsize = FALSE)


combined_plot <- (p.acmeDLNM + p.sidDLNM) / (p.cAIC + p.pBStacking) &
  theme(plot.title = element_text(face = "bold")) 
ggsave(combined_plot, filename = file.path(figurepath, paste0("supp1_main_cvg_aE", aE.choose, "ax", ax.choose, ".pdf")), width = 12, height = 2*5, limitsize = FALSE)


combined_plot <- p.acmeDLNM +
  plot_spacer() +
  p.sidDLNM +
  plot_spacer() +
  p.pBStacking +
  plot_layout(widths = c(1, 0.02, 1, 0.02, 1)) &
  theme(plot.title = element_text(face = "bold"))
ggsave(combined_plot, filename = file.path(figurepath, paste0("main2_cvg_aE", aE.choose, "ax", ax.choose, ".pdf")), width = 17, height = 5)


selected.methods <- c(
  "pBStacking",
  "SL.ls", "SL.poisson",
  "SL.10fold.ls", "SL.10fold.poisson"
)

selected.titles <- c(
  "Stacking",
  "LOO Super Learner: least squares", "LOO Super Learner: Poisson",
  "10-Fold Super Learner: least squares", "10-Fold Super Learner: Poisson"
)

selected.plots <- list(
  p.pBStacking,
  p.SL.ls, p.SL.poisson,
  p.SL.10fold.ls, p.SL.10fold.poisson
)

for (i in seq_along(selected.methods)) {
  method <- selected.methods[i]

  selected.plots[[i]] <- selected.plots[[i]] +
    ggtitle(paste0(
      selected.titles[i],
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

combined_plot_selected <- wrap_plots(
  append(selected.plots, list(plot_spacer()), after = 1), ncol = 2, byrow = TRUE
) &
  theme(
    plot.title = element_text(face = "bold"),
    plot.margin = margin(5.5, 11, 5.5, 11)
  )

ggsave(
  plot = combined_plot_selected,
  filename = file.path(
    figurepath,
    paste0("supp1_selected_cvg_aE", aE.choose, "ax", ax.choose, ".pdf")
  ),
  width = 12,
  height = 15
)


}
}


}




}



## draw figures

library(mDLNM)

scalex <- 1
scaleE <- 1
      
set.seed(1)

maxL <- 14
theta <- 8
Nt <- 1000
wltype <- "type1"

ax <- 1
aE <- 1



gt <- function(x) sin(x/150)
index.weight.ture.uncon <- c(1,0.5,0.3)
index.weight.ture <- index.weight.ture.uncon / sqrt(sum(index.weight.ture.uncon^2))


ttmp <- 1:(maxL+Nt)
ttmp <- ttmp[-(1:maxL)]
meangt <- mean(gt(ttmp))
otherterm <- data.frame(trend = gt(ttmp) - meangt,
                        intercept = 0)


maxLreal <- maxL + 1
wlc <- function(l) dnorm(l, mean = 3, sd = 3.5)^2
wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
wl <- function(l) dnorm(l, mean = 3, sd = 3.5)/wl_de




wl.discrete <- sapply((0:maxL)+0.5, wl)

t <- 1:(Nt + maxL)
x1 <- AirPollution.Waterloo$PM25[t]
x1.std <- (x1-mean(x1))/sd(x1)
x2 <- AirPollution.Waterloo$O3[t]
x2.std <- (x2-mean(x2))/sd(x2)
x3 <- AirPollution.Waterloo$NO2[t]
x3.std <- (x3-mean(x3))/sd(x3)

x.index <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3.std

x1c <- x1 * (1 + c)
x1c.std <- (x1c-mean(x1))/sd(x1)
x2c <- x2 * (1 + c)
x2c.std <- (x2c-mean(x2))/sd(x2)
x3c <- x3 * (1 + c)
x3c.std <- (x3c-mean(x3))/sd(x3)

## overall
x.index.c <- index.weight.ture[1] * x1c.std + index.weight.ture[2]* x2c.std + index.weight.ture[3] * x3c.std

## single
x.index.c1 <- index.weight.ture[1] * x1c.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3.std
x.index.c2 <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2c.std + index.weight.ture[3] * x3.std
x.index.c3 <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3c.std


## fE(\sum w fx(x.index)), where E = \sum w fx(x.index)
xmax <- max(max(x.index, na.rm = TRUE), max(x.index.c, na.rm = TRUE))
xmin <- min(min(x.index, na.rm = TRUE), min(x.index.c, na.rm = TRUE))
## association function. parameter "ax" controls the roughness of the function
xmed <- (xmin + xmax)/2

fx <- function(x) 0.6 * x + ax*0.024*(x-xmin)*(x-xmed)*(x-xmax)




E.true <- sapply((1:Nt)+maxL, function(s)
  sum(fx(x.index[s-c(0:maxL)]) * wl.discrete)
)

E.true.c <- sapply((1:Nt)+maxL, function(s)
  sum(fx(x.index.c[s-c(0:maxL)]) * wl.discrete)
)
E.true.c1 <- sapply((1:Nt)+maxL, function(s)
  sum(fx(x.index.c1[s-c(0:maxL)]) * wl.discrete)
)
E.true.c2 <- sapply((1:Nt)+maxL, function(s)
  sum(fx(x.index.c2[s-c(0:maxL)]) * wl.discrete)
)
E.true.c3 <- sapply((1:Nt)+maxL, function(s)
  sum(fx(x.index.c3[s-c(0:maxL)]) * wl.discrete)
)

Emax <- max(max(E.true, na.rm = TRUE), max(E.true.c, na.rm = TRUE))
Emin <- min(min(E.true, na.rm = TRUE), min(E.true.c, na.rm = TRUE))
Emed <- (Emin + Emax)/2


fE <- function(x) 0.8 * x + aE*0.06*(x-Emin)*(x-Emed)*(x-Emax)



fx.draw <- data.frame(
  x = seq(xmin, xmax, length.out = 200),
  fx = fx(seq(xmin, xmax, length.out = 200))
)

fE.draw <- data.frame(
  E = seq(Emin, Emax, length.out = 200),
  fE = fE(seq(Emin, Emax, length.out = 200))
)

figurepath <- "figures"


library(ggplot2)

theme_set(theme_bw())
theme_replace(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
GGPLOTTEXTSIZE <- 25
GGPLOTSTSIZE <- 24
GGPLOTLEGENDSIZE <- 23
PLOTWIDTH <- 12
PLOTHEIGHT <- 9

yu <- max(max(fx.draw$fx), max(fE.draw$fE))
yl <- min(min(fx.draw$fx), min(fE.draw$fE))
p <- ggplot(data = fx.draw, aes(x = x, y = fx)) +
  geom_line(linewidth = 2) + 
  xlab("x") + ylab(expression(f[DRF])) + 
  theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text=element_text(size=GGPLOTLEGENDSIZE),
        plot.subtitle=element_text(size=GGPLOTSTSIZE),
        legend.spacing.y = unit(0.9, 'cm') ) + 
  ggtitle(expression(f[DRF])) + 
  ylim(yl, yu)

ggsave(p, file = file.path(figurepath, "supp-stacking-fdrf.pdf"), width = 0.8*PLOTWIDTH, height = 0.8*PLOTHEIGHT)


p <- ggplot(data = fE.draw, aes(x = E, y = fE)) +
  geom_line(linewidth = 2) + 
  xlab("x") + ylab(expression(f[ACE])) + 
  theme(text = element_text(size = GGPLOTTEXTSIZE),
        legend.text=element_text(size=GGPLOTLEGENDSIZE),
        plot.subtitle=element_text(size=GGPLOTSTSIZE),
        legend.spacing.y = unit(0.9, 'cm') ) + 
  ggtitle(expression(f[ACE])) +
  ylim(yl, yu)

ggsave(p, file = file.path(figurepath, "supp-stacking-face.pdf"), width = 0.8*PLOTWIDTH, height = 0.8*PLOTHEIGHT)
