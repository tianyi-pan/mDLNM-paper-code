
## load packages
library(dplyr)
library(knitr)

## paths
resultpath <- "results"

# load data
load(file = file.path(resultpath, "sim-AppendixAICstacking-results-1.RData"))
load(file = file.path(resultpath, "sim-AppendixAICstacking-results-2.RData"))


simresults <- c(simresults1, simresults2)



figurepath_root <- "figures/sim-AppendixAICstacking"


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




### TABLES ######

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
    
    
    AIC.acmeDLNM <- results$acmeDLNM$AIC
    AIC.sidDLNM <- results$sidDLNM$AIC

    # if(is.null(AIC.acmeDLNM$AIC_proposed)) {
    #   AIC.acmeDLNM$AIC_proposed <- AIC.acmeDLNM$AIC_cAIC
    #   AIC.acmeDLNM$AIC_woodetal <- AIC.acmeDLNM$AIC_cAIC

    #   AIC.sidDLNM$AIC_proposed <- AIC.sidDLNM$AIC_cAIC
    #   AIC.sidDLNM$AIC_woodetal <- AIC.sidDLNM$AIC_cAIC
    # }
    

    par.true <- results$acmeDLNM$par$par.true
    par.est.acmeDLNM <- results$acmeDLNM$par$est
    par.ll.acmeDLNM <- results$acmeDLNM$par$ll
    par.ul.acmeDLNM <- results$acmeDLNM$par$ul

    par.est.sidDLNM <- results$sidDLNM$par$est 
    par.ll.sidDLNM <- results$sidDLNM$par$ll
    par.ul.sidDLNM <- results$sidDLNM$par$ul
    
    LOOCV <- (sum(results$sidDLNM$NCVresults$Dnei) - sum(results$acmeDLNM$NCVresults$Dnei)) < 0
    par.est.LOOCV <- ifelse(LOOCV, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.LOOCV <- ifelse(LOOCV, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.LOOCV <- ifelse(LOOCV, par.ul.sidDLNM, par.ul.acmeDLNM)

    lppd <- (sum(log(results$sidDLNM$NCVresults$Pnei)) - sum(log(results$acmeDLNM$NCVresults$Pnei))) > 0
    par.est.lppd <- ifelse(lppd, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.lppd <- ifelse(lppd, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.lppd <- ifelse(lppd, par.ul.sidDLNM, par.ul.acmeDLNM)

    weight.pBMA <- results$weights$pBMA_weight[2]
    weight.pBMAplus <- results$weights$pBMAplus_weight[2]

    weight.pBStacking <- pBStacking_weights(results$acmeDLNM$NCVresults$Pnei, results$sidDLNM$NCVresults$Pnei)[2]
    

    ## TRUE: select sidDLNM. FALSE: select acmeDLNM
    AIC.wood <- (AIC.sidDLNM$AIC_woodetal - AIC.acmeDLNM$AIC_woodetal) < 0
    par.est.wood <- ifelse(AIC.wood, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.wood <- ifelse(AIC.wood, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.wood <- ifelse(AIC.wood, par.ul.sidDLNM, par.ul.acmeDLNM)
    weight.wood <- 1/(1+exp(1*(AIC.sidDLNM$AIC_woodetal - AIC.acmeDLNM$AIC_woodetal)/2))
    par.est.wood.avg <- weight.wood * par.est.sidDLNM + (1 - weight.wood) * par.est.acmeDLNM
    

    AIC.conventional <- (AIC.sidDLNM$AIC_conventional - AIC.acmeDLNM$AIC_conventional) < 0
    par.est.conventional <- ifelse(AIC.conventional, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.conventional <- ifelse(AIC.conventional, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.conventional <- ifelse(AIC.conventional, par.ul.sidDLNM, par.ul.acmeDLNM)
    weight.conventional <- 1/(1+exp(1*(AIC.sidDLNM$AIC_conventional - AIC.acmeDLNM$AIC_conventional)/2))
    par.est.conventional.avg <- weight.conventional * par.est.sidDLNM + (1 - weight.conventional) * par.est.acmeDLNM

    AIC.proposed <- (AIC.sidDLNM$AIC_proposed - AIC.acmeDLNM$AIC_proposed) < 0
    par.est.proposed <- ifelse(AIC.proposed, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.proposed <- ifelse(AIC.proposed, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.proposed <- ifelse(AIC.proposed, par.ul.sidDLNM, par.ul.acmeDLNM)  
    weight.proposed <- 1/(1+exp(1*(AIC.sidDLNM$AIC_proposed - AIC.acmeDLNM$AIC_proposed)/2))
    par.est.proposed.avg <- weight.proposed * par.est.sidDLNM + (1 - weight.proposed) * par.est.acmeDLNM

    AIC.cAIC <- (AIC.sidDLNM$AIC_cAIC - AIC.acmeDLNM$AIC_cAIC) < 0
    par.est.cAIC <- ifelse(AIC.cAIC, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.cAIC <- ifelse(AIC.cAIC, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.cAIC <- ifelse(AIC.cAIC, par.ul.sidDLNM, par.ul.acmeDLNM)



    par.est.pBMA.avg <- weight.pBMA * par.est.sidDLNM + (1 - weight.pBMA) * par.est.acmeDLNM
    par.est.pBMAplus.avg <- weight.pBMAplus * par.est.sidDLNM + (1 - weight.pBMAplus) * par.est.acmeDLNM

    par.est.pBStacking.avg <- weight.pBStacking * par.est.sidDLNM + (1 - weight.pBStacking) * par.est.acmeDLNM

  
    par.sample.sidDLNM <- results$sidDLNM$par.sample.sidDLNM
    par.sample.acmeDLNM <- results$acmeDLNM$par.sample.acmeDLNM


    p.proposed <- rbinom(n=length(par.sample.sidDLNM), size=1, prob=weight.proposed)
    p.wood <- rbinom(n=length(par.sample.sidDLNM), size=1, prob=weight.wood)
    p.conventional <- rbinom(n=length(par.sample.sidDLNM), size=1, prob=weight.conventional)
    p.pBMA <- rbinom(n=length(par.sample.sidDLNM), size=1, prob=weight.pBMA)
    p.pBMAplus <- rbinom(n=length(par.sample.sidDLNM), size=1, prob=weight.pBMAplus)
    p.pBStacking <- rbinom(n=length(par.sample.sidDLNM), size=1, prob=weight.pBStacking)

    par.sample.proposed <- p.proposed * par.sample.sidDLNM + (1 - p.proposed) * par.sample.acmeDLNM
    par.sample.wood <- p.wood * par.sample.sidDLNM + (1 - p.wood) * par.sample.acmeDLNM
    par.sample.conventional <- p.conventional * par.sample.sidDLNM + (1 - p.conventional) * par.sample.acmeDLNM
    par.sample.pBMA <- p.pBMA * par.sample.sidDLNM + (1 - p.pBMA) * par.sample.acmeDLNM
    par.sample.pBMAplus <- p.pBMAplus * par.sample.sidDLNM + (1 - p.pBMAplus) * par.sample.acmeDLNM
    par.sample.pBStacking <- p.pBStacking * par.sample.sidDLNM + (1 - p.pBStacking) * par.sample.acmeDLNM

    par.ll.conventional.avg <- quantile(par.sample.conventional, 0.025)
    par.ul.conventional.avg <- quantile(par.sample.conventional, 0.975)
    par.ll.proposed.avg <- quantile(par.sample.proposed, 0.025)
    par.ul.proposed.avg <- quantile(par.sample.proposed, 0.975)
    par.ll.wood.avg <- quantile(par.sample.wood, 0.025)
    par.ul.wood.avg <- quantile(par.sample.wood, 0.975)
    par.ll.pBMA.avg <- quantile(par.sample.pBMA, 0.025)
    par.ul.pBMA.avg <- quantile(par.sample.pBMA, 0.975)
    par.ll.pBMAplus.avg <- quantile(par.sample.pBMAplus, 0.025)
    par.ul.pBMAplus.avg <- quantile(par.sample.pBMAplus, 0.975)
    par.ul.pBStacking.avg <- quantile(par.sample.pBStacking, 0.975)
    par.ll.pBStacking.avg <- quantile(par.sample.pBStacking, 0.025)


    return(data.frame(Nt = Nt,
                      wltype = wltype,
                      ax = ax,
                      aE = aE,
                      AIC.wood = AIC.wood,
                      AIC.conventional = AIC.conventional,
                      AIC.proposed = AIC.proposed,
                      AIC.cAIC = AIC.cAIC,

                      par.true = par.true,
                      par.est.acmeDLNM = par.est.acmeDLNM,
                      par.ll.acmeDLNM = par.ll.acmeDLNM,
                      par.ul.acmeDLNM = par.ul.acmeDLNM,
                      
                      par.est.sidDLNM = par.est.sidDLNM,
                      par.ll.sidDLNM = par.ll.sidDLNM,
                      par.ul.sidDLNM = par.ul.sidDLNM,

                      par.est.wood = par.est.wood,
                      par.ll.wood = par.ll.wood,
                      par.ul.wood = par.ul.wood,
                      par.est.wood.avg = par.est.wood.avg,
                      par.ll.wood.avg = par.ll.wood.avg,
                      par.ul.wood.avg = par.ul.wood.avg,
                      
                      par.est.conventional = par.est.conventional,
                      par.ll.conventional = par.ll.conventional,
                      par.ul.conventional = par.ul.conventional,
                      par.est.conventional.avg = par.est.conventional.avg,  
                      par.ll.conventional.avg = par.ll.conventional.avg,
                      par.ul.conventional.avg = par.ul.conventional.avg,
                      par.est.wood.avg = par.est.wood.avg,

                      par.est.proposed = par.est.proposed,
                      par.ll.proposed = par.ll.proposed,
                      par.ul.proposed = par.ul.proposed,
                      par.est.proposed.avg = par.est.proposed.avg,
                      par.ll.proposed.avg = par.ll.proposed.avg,
                      par.ul.proposed.avg = par.ul.proposed.avg,
                      par.est.cAIC = par.est.cAIC,
                      par.ll.cAIC = par.ll.cAIC,
                      par.ul.cAIC = par.ul.cAIC,

                      par.est.LOOCV = par.est.LOOCV,
                      par.ll.LOOCV = par.ll.LOOCV,
                      par.ul.LOOCV = par.ul.LOOCV,

                      par.est.lppd = par.est.lppd,
                      par.ll.lppd = par.ll.lppd,
                      par.ul.lppd = par.ul.lppd,

                      par.est.pBMA.avg = par.est.pBMA.avg,
                      par.ll.pBMA.avg = par.ll.pBMA.avg,
                      par.ul.pBMA.avg = par.ul.pBMA.avg,

                      par.est.pBMAplus.avg = par.est.pBMAplus.avg,
                      par.ll.pBMAplus.avg = par.ll.pBMAplus.avg,
                      par.ul.pBMAplus.avg = par.ul.pBMAplus.avg,

                      par.est.pBStacking.avg = par.est.pBStacking.avg,
                      par.ll.pBStacking.avg = par.ll.pBStacking.avg,
                      par.ul.pBStacking.avg = par.ul.pBStacking.avg
                      ))
  }
  }, error = function(e) {
    cat("Error in processing one simulation result: ", conditionMessage(e), "\n")
    return(NULL)
  }
  )

}
)


AICresults <- data.table::rbindlist(sumresults)

### Check NA 
AICresults %>%
  group_by(Nt, wltype, ax, aE) %>%
  summarise(NA.wood.avg = sum(is.na(par.ll.wood.avg)),
            NA.proposed.avg = sum(is.na(par.ll.proposed.avg)),
            NA.pBMA.avg = sum(is.na(par.ll.pBMA.avg)),
            NA.pBMAplus.avg = sum(is.na(par.ll.pBMAplus.avg)),
            NA.pBStacking.avg = sum(is.na(par.ll.pBStacking.avg)),
            n = n()
            ) %>%
  print(width = Inf, n = Inf)
## no NA
### END CHECK NA ######

resulstsumm <- AICresults %>%
  filter(ax == 1, aE == 1) %>%
  group_by(Nt, wltype, ax, aE) %>%
  filter(row_number() <= 1000) %>%
  summarise(acmeDLNM.bias = abs(mean(par.est.acmeDLNM - par.true)),
            acmeDLNM.rmse = sqrt(mean((par.est.acmeDLNM - par.true)^2)),
            acmeDLNM.cvg = mean((par.ll.acmeDLNM <= par.true) & (par.ul.acmeDLNM >= par.true)),
            acmeDLNM.width = mean(par.ul.acmeDLNM - par.ll.acmeDLNM),

            sidDLNM.bias = abs(mean(par.est.sidDLNM - par.true)),
            sidDLNM.rmse = sqrt(mean((par.est.sidDLNM - par.true)^2)),
            sidDLNM.cvg = mean((par.ll.sidDLNM <= par.true) & (par.ul.sidDLNM >= par.true)),
            sidDLNM.width = mean(par.ul.sidDLNM - par.ll.sidDLNM),

            wood.bias = abs(mean(par.est.wood - par.true)),
            wood.rmse = sqrt(mean((par.est.wood - par.true)^2)),
            wood.cvg = mean((par.ll.wood <= par.true) & (par.ul.wood >= par.true)),
            wood.width = mean(par.ul.wood - par.ll.wood),

            wood.avg.bias = abs(mean(par.est.wood.avg - par.true)),
            wood.avg.rmse = sqrt(mean((par.est.wood.avg - par.true)^2)),
            wood.avg.cvg = mean((par.ll.wood.avg <= par.true) & (par.ul.wood.avg >= par.true)),
            wood.avg.width = mean(par.ul.wood.avg - par.ll.wood.avg),

            conventional.bias = abs(mean(par.est.conventional - par.true)),
            conventional.rmse = sqrt(mean((par.est.conventional - par.true)^2)),
            conventional.cvg = mean((par.ll.conventional <= par.true) & (par.ul.conventional >= par.true)),
            conventional.width = mean(par.ul.conventional - par.ll.conventional),

            cAIC.bias = abs(mean(par.est.cAIC - par.true)),
            cAIC.rmse = sqrt(mean((par.est.cAIC - par.true)^2)),
            cAIC.cvg = mean((par.ll.cAIC <= par.true) & (par.ul.cAIC >= par.true)),
            cAIC.width = mean(par.ul.cAIC - par.ll.cAIC),

            LOOCV.bias = abs(mean(par.est.LOOCV - par.true)),
            LOOCV.rmse = sqrt(mean((par.est.LOOCV - par.true)^2)),
            LOOCV.cvg = mean((par.ll.LOOCV <= par.true) & (par.ul.LOOCV >= par.true)),
            LOOCV.width = mean(par.ul.LOOCV - par.ll.LOOCV),

            lppd.bias = abs(mean(par.est.lppd - par.true)),
            lppd.rmse = sqrt(mean((par.est.lppd - par.true)^2)),
            lppd.cvg = mean((par.ll.lppd <= par.true) & (par.ul.lppd >= par.true)),
            lppd.width = mean(par.ul.lppd - par.ll.lppd),

            conventional.avg.bias = abs(mean(par.est.conventional.avg - par.true)),
            conventional.avg.rmse = sqrt(mean((par.est.conventional.avg - par.true)^2)),
            conventional.avg.cvg = mean((par.ll.conventional.avg <= par.true) & (par.ul.conventional.avg >= par.true)),
            conventional.avg.width = mean(par.ul.conventional.avg - par.ll.conventional.avg),

            proposed.bias = abs(mean(par.est.proposed - par.true)),
            # proposed.sd = sd(as.numeric(AIC.proposed) * par.est.sidDLNM + (1 - as.numeric(AIC.proposed)) * par.est.acmeDLNM),
            proposed.rmse = sqrt(mean((par.est.proposed - par.true)^2)),
            proposed.cvg = mean((par.ll.proposed <= par.true) & (par.ul.proposed >= par.true)),
            proposed.width = mean(par.ul.proposed - par.ll.proposed),

            proposed.avg.bias = abs(mean(par.est.proposed.avg - par.true)),
            proposed.avg.rmse = sqrt(mean((par.est.proposed.avg - par.true)^2)),
            proposed.avg.cvg = mean((par.ll.proposed.avg <= par.true) & (par.ul.proposed.avg >= par.true)),
            proposed.avg.width = mean(par.ul.proposed.avg - par.ll.proposed.avg),

            pBMA.avg.bias = abs(mean(par.est.pBMA.avg - par.true)),
            pBMA.avg.rmse = sqrt(mean((par.est.pBMA.avg - par.true)^2)),
            pBMA.avg.cvg = mean((par.ll.pBMA.avg <= par.true) & (par.ul.pBMA.avg >= par.true)),
            pBMA.avg.width = mean(par.ul.pBMA.avg - par.ll.pBMA.avg),

            pBMAplus.avg.bias = abs(mean(par.est.pBMAplus.avg - par.true)),
            pBMAplus.avg.rmse = sqrt(mean((par.est.pBMAplus.avg - par.true)^2)),
            pBMAplus.avg.cvg = mean((par.ll.pBMAplus.avg <= par.true) & (par.ul.pBMAplus.avg >= par.true)),
            pBMAplus.avg.width = mean(par.ul.pBMAplus.avg - par.ll.pBMAplus.avg),

            pBStacking.bias = abs(mean(par.est.pBStacking.avg - par.true)),
            pBStacking.rmse = sqrt(mean((par.est.pBStacking.avg - par.true)^2)),
            pBStacking.cvg = mean((par.ll.pBStacking.avg <= par.true) & (par.ul.pBStacking.avg >= par.true)),
            pBStacking.width = mean(par.ul.pBStacking.avg - par.ll.pBStacking.avg),

            n = n()       
            )



library(ggplot2)
library(patchwork)


## draw confidence intervals
if(TRUE) {

for (plot.aE in c(1.0)) {
for (plot.ax in c(1.0)) {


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



p.wood <- df.draw %>% mutate(contain = ifelse(par.ll.wood <= par.true & par.ul.wood >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.wood, ymin = 1-par.ul.wood), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.wood), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("Wood AIC \nCvg: ", round(resulstsumm_draw$wood.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$wood.width)))

p.LOOCV <- df.draw %>% mutate(contain = ifelse(par.ll.LOOCV <= par.true & par.ul.LOOCV >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.LOOCV, ymin = 1-par.ul.LOOCV), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.LOOCV), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("LOOCV \nCvg: ", round(resulstsumm_draw$LOOCV.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$LOOCV.width)))

p.lppd <- df.draw %>% mutate(contain = ifelse(par.ll.lppd <= par.true & par.ul.lppd >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.lppd, ymin = 1-par.ul.lppd), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.lppd), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("lppd \nCvg: ", round(resulstsumm_draw$lppd.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$lppd.width)))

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

p.conventional <- df.draw %>% mutate(contain = ifelse(par.ll.conventional <= par.true & par.ul.conventional >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.conventional, ymin = 1-par.ul.conventional), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.conventional), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("Conventional AIC \nCvg: ", round(resulstsumm_draw$conventional.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$conventional.width)))

p.pBMA <- df.draw %>% mutate(contain = ifelse(par.ll.pBMA.avg <= par.true & par.ul.pBMA.avg >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.pBMA.avg, ymin = 1-par.ul.pBMA.avg), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.pBMA.avg), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("pBMA \nCvg: ", round(resulstsumm_draw$pBMA.avg.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$pBMA.avg.width)))

p.pBMAplus <- df.draw %>% mutate(contain = ifelse(par.ll.pBMAplus.avg <= par.true & par.ul.pBMAplus.avg >= par.true, TRUE, FALSE)) %>%
  ggplot(aes(x = iter, color = contain)) + coord_flip() + theme_classic() + theme(axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank()) +
  guides(color = "none") + ylab(expression(Delta(10 * "%"))) + 
  ylim(yl, yu) + 
  theme(plot.title = element_text(size = 18, face = "bold")) + 
  geom_hline(aes(yintercept = 1-par.true), color = "black", linetype = "dashed", linewidth = 0.6) + 
  geom_errorbar(aes(ymax = 1-par.ll.pBMAplus.avg, ymin = 1-par.ul.pBMAplus.avg), alpha = 1, linewidth = 0.8) + 
  geom_point(aes(y = 1-par.est.pBMAplus.avg), size = 1) + 
  theme(axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16)) +
  scale_color_manual(values = c("TRUE" = "grey80", "FALSE" = "black")) + 
  ggtitle(paste0("pBMA+ \nCvg: ", round(resulstsumm_draw$pBMAplus.avg.cvg*100, 0), "%; Width:", sprintf("%.2f", resulstsumm_draw$pBMAplus.avg.width)))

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
combined_plot <- (p.acmeDLNM + p.sidDLNM) / (p.proposed + p.wood) / (p.cAIC + p.conventional) /  (p.LOOCV + p.lppd) / (p.pBMA + p.pBMAplus) / (p.pBStacking + p.null) 
ggsave(combined_plot, filename = file.path(figurepath, paste0("cvg_aE", aE.choose, "ax", ax.choose, ".pdf")), width = 12, height = 6*5)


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



## draw true curves
library(mDLNM)
      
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

## association function. parameter "aE" controls the roughness of the function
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
