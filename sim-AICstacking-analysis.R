## load packages
library(dplyr)
library(knitr)

## paths
resultpath <- "results"



# load data
load(file = file.path(resultpath, "sim-AICstacking-results-1.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-2.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-3.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-4.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-5.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-6.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-7.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-8.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-9.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-10.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-11.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-12.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-13.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-14.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-15.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-16.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-17.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-18.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-19.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-20.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-21.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-22.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-23.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-24.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-25.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-26.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-27.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-28.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-29.RData"))
load(file = file.path(resultpath, "sim-AICstacking-results-30.RData"))



simresults <- c(simresults1, simresults2, simresults3, simresults4, simresults5, 
                simresults6, simresults7,  simresults8, simresults9, simresults10,
                simresults11, simresults12, simresults13, simresults14, simresults15, 
                simresults16, simresults17, simresults18, simresults19, simresults20,
                simresults21, simresults22, simresults23, simresults24, simresults25, 
                simresults26, simresults27, simresults28, simresults29, simresults30
               )

figurepath_root <- "figures/sim-AICstacking"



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
# library(parallel)
# options(mc.cores = 20)
## read data
# choosec <- "c"  ## "c1", "c2", "c3", "c"

for (choosec in c("c")) { #, "c1", "c2", "c3"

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
  summarise(# NA.conventional = sum(is.na(AIC.conventional)),
            # NA.wood = sum(is.na(AIC.wood)),
            # NA.proposed = sum(is.na(AIC.proposed)), 
            # NA.conventional.avg = sum(is.na(par.ll.conventional.avg)),
            NA.wood.avg = sum(is.na(par.ll.wood.avg)),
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

if(TRUE) {

library(ggplot2)
library(patchwork)
library(scales)
### RMSE
yl <- min(c(resulstsumm$acmeDLNM.rmse, resulstsumm$sidDLNM.rmse, resulstsumm$conventional.rmse, resulstsumm$wood.rmse, resulstsumm$proposed.rmse, resulstsumm$cAIC.rmse, resulstsumm$LOOCV.rmse, resulstsumm$lppd.rmse, resulstsumm$pBMA.avg.rmse, resulstsumm$pBMAplus.avg.rmse, resulstsumm$pBStacking.rmse))
yu <- max(c(resulstsumm$acmeDLNM.rmse, resulstsumm$sidDLNM.rmse, resulstsumm$conventional.rmse, resulstsumm$wood.rmse, resulstsumm$proposed.rmse, resulstsumm$cAIC.rmse, resulstsumm$LOOCV.rmse, resulstsumm$lppd.rmse, resulstsumm$pBMA.avg.rmse, resulstsumm$pBMAplus.avg.rmse, resulstsumm$pBStacking.rmse))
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


p4 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = wood.rmse)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", wood.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Wood AIC"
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
ggsave(filename = file.path(figurepath, "wood_rmse_heatmap.pdf"), plot = p4, width = 6+2, height = 5)


p5 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = cAIC.rmse)) +
  geom_tile(color = "white") +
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


p6 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = conventional.rmse)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", conventional.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Conventional AIC"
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
ggsave(filename = file.path(figurepath, "conventional_rmse_heatmap.pdf"), plot = p6, width = 6+2, height = 5)




p7 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBMA.avg.rmse)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", pBMA.avg.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "pBMA"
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
ggsave(filename = file.path(figurepath, "pBMA_avg_rmse_heatmap.pdf"), plot = p7, width = 6+2, height = 5)


p8 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBMAplus.avg.rmse)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", pBMAplus.avg.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "pBMA+"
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
ggsave(filename = file.path(figurepath, "pBMAplus_avg_rmse_heatmap.pdf"), plot = p8, width = 6+2, height = 5)



p9 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = LOOCV.rmse)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", LOOCV.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "LOOCV"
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
ggsave(filename = file.path(figurepath, "LOOCV_rmse_heatmap.pdf"), plot = p9, width = 6+2, height = 5)



p10 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = lppd.rmse)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       values = rescale(c(yl, 0.03, yu)),
                       labels = function(x) sprintf("%.1f", x*100)) +
  geom_text(aes(label = sprintf("%.1f", lppd.rmse*100)), color = "#A87C00", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "lppd"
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
ggsave(filename = file.path(figurepath, "lppd_rmse_heatmap.pdf"), plot = p10, width = 6+2, height = 5)



p11 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBStacking.rmse)) +
  geom_tile(color = "white") +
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

pnull <- ggplot() + geom_blank() + theme_void()




plots <- list(p1,p2, p3,p4, p5,p6, p9,p10, p7,p8, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 6)) &
  theme(legend.position = "right")
  
ggsave(filename = file.path(figurepath, "rmse_heatmap.pdf"), plot = combined_plot, width = 2*6, height = 7*5)




plots <- list(p1,p2, p3,p5, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 3)) &
  theme(legend.position = "right")

ggsave(filename = file.path(figurepath, "appendix_rmse_heatmap.pdf"), plot = combined_plot, width = 2*6+2, height = 7*5 / 2)


combined_plot_show <- (p1 + p2) / (p5 + p11) + 
  plot_layout(guides = "collect") &
  theme(legend.position = "right", plot.title = element_text(face = "bold")) 
combined_plot_show <- combined_plot_show + plot_annotation(title = expression(RMSE), #expression(RMSE ~ "(" * "\u00d7" ~ 10^{-2} * ")")
    theme = theme(
        plot.title = element_text(size = 35, face = "bold", hjust = 0.45)
    ))
ggsave(filename = file.path(figurepath, "main_rmse_heatmap.pdf"), plot = combined_plot_show, width = 2*6 + 2, height = 2*6)




### Bias
yl <- 0
yu <- max(c(resulstsumm$acmeDLNM.bias, resulstsumm$sidDLNM.bias, resulstsumm$conventional.bias, resulstsumm$wood.bias, resulstsumm$proposed.bias, resulstsumm$pBMA.avg.bias, resulstsumm$pBMAplus.avg.bias, resulstsumm$pBStacking.bias))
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




p4 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = wood.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", wood.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "Wood AIC"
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
ggsave(filename = file.path(figurepath, "wood_bias_heatmap.pdf"), plot = p4, width = 6+2, height = 5)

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

p6 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = conventional.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", conventional.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "Conventional AIC"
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
ggsave(filename = file.path(figurepath, "conventional_bias_heatmap.pdf"), plot = p6, width = 6+2, height = 5)


p7 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBMA.avg.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", pBMA.avg.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "pBMA"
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
ggsave(filename = file.path(figurepath, "pBMA_avg_bias_heatmap.pdf"), plot = p7, width = 6+2, height = 5)



p8 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBMAplus.avg.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", pBMAplus.avg.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "pBMAplus"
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
ggsave(filename = file.path(figurepath, "pBMAplus_avg_bias_heatmap.pdf"), plot = p8, width = 6+2, height = 5)



p9 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = LOOCV.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", LOOCV.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "LOOCV"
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
ggsave(filename = file.path(figurepath, "LOOCV_bias_heatmap.pdf"), plot = p9, width = 6+2, height = 5)



p10 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = lppd.bias)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma", 
                       direction = -1,
                       limits = c(yl, yu),
                       labels = function(x) sprintf("%.1f", x*1000)) +
  geom_text(aes(label = sprintf("%.1f", lppd.bias*1000)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Bias ~ "(" * "\u00d7" ~ 10^{-3} * ")"),
    title = "lppd"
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
ggsave(filename = file.path(figurepath, "lppd_bias_heatmap.pdf"), plot = p10, width = 6+2, height = 5)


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


pnull <- ggplot() + geom_blank() + theme_void()



plots <- list(p1,p2, p3,p4, p5,p6, p9,p10, p7,p8, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 6)) &
  theme(legend.position = "right")

ggsave(filename = file.path(figurepath, "bias_heatmap.pdf"), plot = combined_plot, width = 2*6, height = 7*5)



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



### Cvg
library(ggplot2)
library(viridisLite); library(scales)
yl <- min(c(resulstsumm$acmeDLNM.cvg, resulstsumm$sidDLNM.cvg, resulstsumm$pBMA.avg.cvg, resulstsumm$pBMAplus.avg.cvg, resulstsumm$conventional.cvg, resulstsumm$cAIC.cvg, resulstsumm$LOOCV.cvg, resulstsumm$lppd.cvg, resulstsumm$pBStacking.cvg))
yu <- max(c(resulstsumm$acmeDLNM.cvg, resulstsumm$sidDLNM.cvg, resulstsumm$pBMA.avg.cvg, resulstsumm$pBMAplus.avg.cvg, resulstsumm$conventional.cvg, resulstsumm$cAIC.cvg, resulstsumm$LOOCV.cvg, resulstsumm$lppd.cvg, resulstsumm$pBStacking.cvg))

# https://es.pinterest.com/pin/2674081023331264/
p1 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = acmeDLNM.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,  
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
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,  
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
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) , 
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

p4 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = wood.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(wood.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") +
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Wood AIC"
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
ggsave(filename = file.path(figurepath, "wood_cvg_heatmap.pdf"), plot = p4, width = 6+2, height = 5)


p5 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = cAIC.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,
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



p6 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = conventional.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) , 
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(conventional.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "Conventional AIC"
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
ggsave(filename = file.path(figurepath, "conventional_cvg_heatmap.pdf"), plot = p6, width = 6+2, height = 5)



p7 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBMA.avg.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,  
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(pBMA.avg.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "pBMA"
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
ggsave(filename = file.path(figurepath, "pBMA_avg_cvg_heatmap.pdf"), plot = p7, width = 6+2, height = 5)


p8 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = pBMAplus.avg.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) , 
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(pBMAplus.avg.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "pBMA+"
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
ggsave(filename = file.path(figurepath, "pBMAplus_avg_cvg_heatmap.pdf"), plot = p8, width = 6+2, height = 5)



p9 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = LOOCV.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) ,
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(LOOCV.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "LOOCV"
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
ggsave(filename = file.path(figurepath, "LOOCV_cvg_heatmap.pdf"), plot = p9, width = 6+2, height = 5)


p10 <- ggplot(resulstsumm, aes(x = ax, y = aE, fill = lppd.cvg)) +
  geom_tile(color = "white") +
  scale_fill_gradientn(
    colours = c(
      colorRampPalette(c("#851d20ff", "#C2654A","#fedea3"))(128) , 
      "#fedea3",                                         # exact stop at 0.95
      colorRampPalette(c("#fedea3", "#005c60ff"))(128)       # 0.95–1 segment
    ),
    limits = c(yl, 1),
    values = rescale(c(yl, 0.8, 0.95, 0.97, 1)),
    labels = function(x) round(x*100, 0)
  ) +
  geom_text(aes(label = round(lppd.cvg * 100, 0)), color = "#996f04ff", size = 7.5, fontface = "bold") + 
  labs(
    x = expression(nonlinearity~(f[DRF])),
    y = expression(nonlinearity~(f[ACE])), 
    fill = expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")"),
    title = "lppd"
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
ggsave(filename = file.path(figurepath, "lppd_cvg_heatmap.pdf"), plot = p10, width = 6+2, height = 5)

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




pnull <- ggplot() + geom_blank() + theme_minimal(base_size = 19)

library(patchwork)

plots <- list(p1,p2, p3,p4, p5,p6, p9,p10, p7,p8, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 6)) &
  theme(legend.position = "right")

ggsave(filename = file.path(figurepath, "cvg_heatmap.pdf"), plot = combined_plot, width = 2*6, height = 6*5)



plots <- list(p1,p2, p3,p5, p11, plot_spacer())

combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", heights = rep(1, 3)) &
  theme(legend.position = "right")


ggsave(filename = file.path(figurepath, "appendix_cvg_heatmap.pdf"), plot = combined_plot, width = 2*6+2, height = 7*5 / 2)



combined_plot_show <- (p1 + p2) / (p5 + p11) + 
  plot_layout(guides = "collect") &
  theme(legend.position = "right", plot.title = element_text(face = "bold")) 
# plots <- list(p1,p2, p5, p11)

# combined_plot <- wrap_plots(plots, ncol = 2, byrow = TRUE) +
#   plot_layout(guides = "collect", heights = rep(1, 2)) &
#   theme(legend.position = "right")
combined_plot_show <- combined_plot_show + plot_annotation(title = expression(Coverage), #expression(Coverage ~ "(" * "\u00d7" ~ 10^{-2} * ")")
    theme = theme(
        plot.title = element_text(size = 35, face = "bold", hjust = 0.45) 
    ))
ggsave(filename = file.path(figurepath, "main_cvg_heatmap.pdf"), plot = combined_plot_show, width = 2*6 + 2, height = 2*6)



# combined_plot <- (p1 + p2) / (p3 + p5) +
#   plot_layout(guides = "collect") & 
#   theme(legend.position = "right")

# ggsave(filename = file.path(figurepath, "cvg_show_heatmap.pdf"), plot = combined_plot, width = 2*6, height = 2.5*5)


}


## draw confidence intervals
if(TRUE) {

for (plot.aE in c(0.0, 0.25, 0.5, 0.75, 1.0)) {
for (plot.ax in c(0.0, 0.25, 0.5, 0.75, 1.0)) {
# for (iii in c(1,2)) {

aE.choose <- plot.aE
ax.choose <- plot.ax
# if (iii == 1) aE.choose <- 0; ax.choose <- 0.8
# if (iii == 2) aE.choose <- 0.8; ax.choose <- 0
df.draw <- filter(AICresults, aE == aE.choose, ax == ax.choose)[1:50,]
# df.draw <- filter(AICresults, aE == aE.choose, ax == ax.choose)[1:100,]
resulstsumm_draw <- filter(resulstsumm, aE == aE.choose, ax == ax.choose)
# df.draw <- AICresults
df.draw$iter <- 1:nrow(df.draw)
yu <- 1-min(c(df.draw$par.ll.sidDLNM, df.draw$par.ll.acmeDLNM, df.draw$par.ll.pBStacking.avg))
yl <- 1-max(c(df.draw$par.ul.sidDLNM, df.draw$par.ul.acmeDLNM, df.draw$par.ul.pBStacking.avg))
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

