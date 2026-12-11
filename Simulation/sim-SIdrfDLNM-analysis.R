## load packages
library(dplyr)
library(mDLNM)
library(ggplot2)
library(ggpubr)
library(knitr)

## paths
resultpath <- "results"
figurepath <- "figures"
if (!dir.exists(figurepath)) dir.create(figurepath, recursive = TRUE)


### load data #####
load(file = file.path(resultpath, "sim-SIdrfDLNM-results-1.RData"))
load(file = file.path(resultpath, "sim-SIdrfDLNM-results-2.RData"))
load(file = file.path(resultpath, "sim-SIdrfDLNM-results-3.RData"))
load(file = file.path(resultpath, "sim-SIdrfDLNM-results-4.RData"))
load(file = file.path(resultpath, "sim-SIdrfDLNM-results-5.RData"))
load(file = file.path(resultpath, "sim-SIdrfDLNM-results-6.RData"))
load(file = file.path(resultpath, "sim-SIdrfDLNM-results-7.RData"))
load(file = file.path(resultpath, "sim-SIdrfDLNM-results-8.RData"))

simresults <- c(simresults1, simresults2, simresults3, simresults4, 
                simresults5, simresults6, simresults7, simresults8)


### TABLES ######

## read data
sumresults <- lapply(simresults, function(results){
  indexresults <- data.frame()
  surfaceresults <- data.frame()
  gtresults <- data.frame()
  thetaresults <- data.frame()
  DRFDLNMresults <- data.frame()
  
  if(length(results) > 1){
    para <- results$para
    result <- results$sidDLNM
    convergence <- result$convergence == 0
    if(!is.null(result$surface)){
      result$index$Nt = as.numeric(para[1])
      result$index$surfacetype = para[2]
      result$index$iter = as.numeric(para[3])
      result$index$time = result$opttime
      result$index$convergence = convergence
      result$index$name = c("PM25", "O3", "NO2")
      indexresults <- rbind(indexresults, result$index)

      result$surface$Nt = as.numeric(para[1])
      result$surface$surfacetype = para[2]
      result$surface$iter = as.numeric(para[3])
      result$surface$time = result$opttime
      result$surface$convergence = convergence
      result$surface$parf = results$sidDLNM$opt$par[2]
      result$surface$parw = results$sidDLNM$opt$par[3]
      surfaceresults <- rbind(surfaceresults, result$surface)

      DRFDLNMresult <- result$surface
      DRFDLNMresult$mode <- c(results$DRFDLNM$matfit)
      DRFDLNMresult$ul <- c(results$DRFDLNM$matfit + 1.96*results$DRFDLNM$matse)
      DRFDLNMresult$ll <- c(results$DRFDLNM$matfit - 1.96*results$DRFDLNM$matse)
      DRFDLNMresults <- rbind(DRFDLNMresults, DRFDLNMresult)

      result$gt$Nt = as.numeric(para[1])
      result$gt$surfacetype = para[2]
      result$gt$iter = as.numeric(para[3])
      result$gt$time = result$opttime
      result$gt$true <- result$gt$true - mean(result$gt$true) # center
      result$gt$mode <- result$gt$mode - mean(result$gt$mode) # center
      result$gt$ll <- result$gt$ll - mean(result$gt$mode) # center
      result$gt$ul <- result$gt$ul - mean(result$gt$mode) # center
      result$gt$par = results$sidDLNM$opt$par[4]
      result$gt$convergence = convergence
      gtresults <- rbind(gtresults, result$gt)
      
      thetaresults <- rbind(thetaresults,
                            data.frame(Nt = as.numeric(para[1]),
                                       surfacetype = para[2],
                                       iter = as.numeric(para[3]),
                                       theta = exp(results$sidDLNM$opt$par[1])))
    }
  }
  return(list(indexresults, surfaceresults, DRFDLNMresults, gtresults, thetaresults))
}
)

indexresults <- lapply(sumresults, "[[", 1)
indexresults <- data.table::rbindlist(indexresults)


surfaceresults <- lapply(sumresults, "[[", 2)
surfaceresults <- data.table::rbindlist(surfaceresults)



gtresults <- lapply(sumresults, "[[", 4)
gtresults <- data.table::rbindlist(gtresults)

thetaresults <- lapply(sumresults, "[[", 5)
thetaresults <- data.table::rbindlist(thetaresults)



indexsumm <- mutate(indexresults, cvg = as.numeric((ul >= true) & (ll <= true))) %>% 
  filter(convergence) %>%
  group_by(Nt, surfacetype, name) %>%
  summarise(MSE = mean((est-true)^2),
            bias = mean(est-true),
            Cvg = mean(cvg),
            length = mean(ul-ll),
            RMSE.MCSE = sd((est-true)^2)/sqrt(n()),
            Cvg.MCSE = sd(cvg)/sqrt(n()),
            bias.MCSE = sd(est-true)/sqrt(n()),
            length.MCSE = sd(ul-ll)/sqrt(n()),
            n = n())

indexsumm %>% print(n = 100)
indexsumm %>% filter(Nt %in% c(1000, 2000)) %>% knitr::kable(digits = 3)


surfacesumm <- mutate(surfaceresults, cvg = as.numeric((ul >= true) & (ll <= true))) %>% 
  filter(convergence) %>%
  group_by(Nt, surfacetype, iter) %>%
  summarise(RMSE = sqrt(mean((mode-true)^2)),
            cvg = mean(cvg),
            length = mean(ul-ll)) %>% 
  group_by(Nt, surfacetype) %>% 
  summarise(RMSE.mean = mean(RMSE),
            RMSE.MCSE = sd(RMSE)/sqrt(n()),
            cvg.mean = mean(cvg),
            cvg.MCSE = sd(cvg)/sqrt(n()),
            length.mean = mean(length),
            length.MCSE = sd(length)/sqrt(n()),
            n = n())


surfacesumm %>% knitr::kable(digits = 3)


thetasumm <- thetaresults %>%
  group_by(Nt, surfacetype) %>%
  summarise(bias.mean = mean(theta-8),
            bias.MCSE = sd(theta)/sqrt(n()),
            RMSE.mean = sqrt(mean((theta-8)^2)),
            RMSE.MCSE = sd((theta-8)^2)/(2*sqrt(mean((theta-8)^2))*sqrt(n())),
            n = n())
thetasumm

gtsumm <- mutate(gtresults, cvg = as.numeric((ul >= true) & (ll <= true))) %>%
  group_by(Nt, surfacetype, iter) %>%
  summarise(RMSE = sqrt(mean((mode-true)^2)),
            cvg = mean(cvg),
            length = mean(ul-ll)) %>% 
  group_by(Nt, surfacetype) %>% 
  summarise(RMSE.mean = mean(RMSE),
            RMSE.MCSE = sd(RMSE)/sqrt(n()),
            cvg.mean = mean(cvg),
            cvg.MCSE = sd(cvg)/sqrt(n()),
            length.mean = mean(length),
            length.MCSE = sd(length)/sqrt(n()))
gtsumm






## visualize the true surface #####

lst <- c("1000","useftemp","1")
i <- as.numeric(lst[3])

set.seed(as.numeric(i))

maxL <- 14
theta <- 8
Nt <- as.numeric(lst[1])
fsurface.type <- lst[2]


gt <- function(x) sin(x/150)

index.weight.ture.uncon <- c(1, 0.5, 0.3)
index.weight.ture <- index.weight.ture.uncon / sqrt(sum(index.weight.ture.uncon^2))


ttmp <- 1:(maxL+Nt)
ttmp <- ttmp[-(1:maxL)]
meangt <- mean(gt(ttmp))
otherterm <- data.frame(trend = gt(ttmp) - meangt,
                        intercept = 0)


t <- 1:(Nt + maxL)
x1 <- AirPollution.Waterloo$PM25[t]
x1.std <- (x1-mean(x1))/sd(x1)
x2 <- AirPollution.Waterloo$O3[t]
x2.std <- (x2-mean(x2))/sd(x2)
x3 <- AirPollution.Waterloo$NO2[t]
x3.std <- (x3-mean(x3))/sd(x3)

x.index <- index.weight.ture[1] * x1.std + index.weight.ture[2]* x2.std + index.weight.ture[3] * x3.std

x.index.min <- min(x.index)
x.index.max <- max(x.index)

Q.index <- tsModel::Lag(x.index,0:maxL)


#### functions from "A penalized framework for distributed lag non-linear models"
#   Biometrics
#   Antonio Gasparrini, Fabian Scheipl, Ben Amstrong, and Michael G. Kenward
# #####
## NOTE: in the original paper, data is from 0 to 10. we replace 5 by x.index.mid
x.index.mid <- (x.index.min + x.index.max)/2
# BASIC FUNCTIONS TO SIMULATE UNIDIMENSIONAL SHAPES
## NOTE: below are original function for x in [0,10]. We adjust them for x.inde
# flin <- function(x) 0.1*x
# fflex <- function(x) {
#   coef <- c(0.2118881,0.1406585,-0.0982663,0.0153671,-0.0006265)
#   as.numeric(outer(x,0:4,'^')%*%coef)
# }
# fdnorm <- function(x) (dnorm(x,1.5,2)+1.5*dnorm(x,7.5,1))
flin <- function(x) {
  x <- (x-x.index.min)/(x.index.max - x.index.min)*10
  return(0.1*x)
}
fflex <- function(x) {
  x <- (x-x.index.min)/(x.index.max - x.index.min)*10
  coef <- c(0.2118881,0.1406585,-0.0982663,0.0153671,-0.0006265)
  return(as.numeric(outer(x,0:4,'^')%*%coef))
}
fdnorm <- function(x){
  x <- (x-x.index.min)/(x.index.max - x.index.min)*10
  return((dnorm(x,1.5,2)+1.5*dnorm(x,7.5,1)))
}

## NOTE: below are original function for max lag 40. We adjust them for max lag 14
# wconst <- function(lag) lag-lag+0.20
# wdecay <- function(lag) exp(-lag/2)
# wpeak1 <- function(lag) 12*dnorm(lag,8,5)
# wpeak2 <- function(lag) 15*dnorm(lag,8,10)
# wdnorm <- function(lag) 5*(dnorm(lag,4,6)+dnorm(lag,25,4))
wconst <- function(lag) lag-lag+0.20
wdecay <- function(lag) exp(-lag/2)
wpeak1 <- function(lag) 3*dnorm(lag,8/3,5/3)
wpeak2 <- function(lag) 5*dnorm(lag,8/3,10/3)
wdnorm <- function(lag) 5/3*(dnorm(lag,4/3,6/3)+dnorm(lag,25/3,4/3))

# FUNCTIONS TO SIMULATE THE BI-DIMENSIONAL EXPOSURE-LAG-RESPONSE
## we change the scale of the function since max lag is 14 and range of x is smaller. 
## but the shapes are the same
ftemp <- function(x,lag) 1/15 + 3*(fflex(x)-fflex(x.index.mid)) * 
  ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdecay(lag),wpeak1(lag)))
fplane <- function(x,lag) 2/15 + 4*(flin(x)-flin(2 /10 * (x.index.max - x.index.min) + x.index.min)) * wconst(lag)
fcomplex <- function(x,lag) 6*(fdnorm(x)-fdnorm(x.index.mid)) * 
  ifelse(is.na(x),NA,ifelse(x>=x.index.mid,wdnorm(lag),wpeak2(lag)))
### END functions


for (fsurface.type.plot in c("plane", "temp", "complex")) {
  x_vals <- seq(min(Q.index, na.rm = T), max(Q.index, na.rm = T), length.out = 100)
  lag_vals <- seq(0, 14, length.out = 50)
    switch (fsurface.type.plot,
        plane = {
          ## GOOD than other fplane
          fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
          z_mat <- outer(x_vals, lag_vals, Vectorize(fplane))
        },
        temp = {
          fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
          z_mat <- outer(x_vals, lag_vals, Vectorize(ftemp))
        },
        complex = {
          ## this is ok. But we try larger large one
          fcumeff <- function(hist,lag,fun) sum(do.call(fun,list(hist,lag)))
          z_mat <- outer(x_vals, lag_vals, Vectorize(fcomplex))
        }
  )
  
  
  colors <- heat.colors(30) 
  zfacet <- z_mat[-1, -1] + z_mat[-1, -ncol(z_mat)] + z_mat[-nrow(z_mat), -1] + z_mat[-nrow(z_mat), -ncol(z_mat)]
  facetcol <- cut(zfacet, breaks = 30)
  
  pdf(paste0("figures/", fsurface.type.plot, ".pdf"), width = 5, height = 4)
  par(oma = c(0, 0, 0, 0))
  par(mar = c(0, 0, 0, 0))

  persp(x_vals, lag_vals, z_mat,
        xlab = "x", ylab = "lag", zlab = fsurface.type.plot,
        theta = 30, phi = 30, col = colors[facetcol], border = NA)
  dev.off()

}
