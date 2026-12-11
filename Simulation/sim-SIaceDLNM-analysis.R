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
load(file = file.path(resultpath, "sim-SIaceDLNM-results-1.RData"))
load(file = file.path(resultpath, "sim-SIaceDLNM-results-2.RData"))
load(file = file.path(resultpath, "sim-SIaceDLNM-results-3.RData"))
load(file = file.path(resultpath, "sim-SIaceDLNM-results-4.RData"))
load(file = file.path(resultpath, "sim-SIaceDLNM-results-5.RData"))
load(file = file.path(resultpath, "sim-SIaceDLNM-results-6.RData"))
load(file = file.path(resultpath, "sim-SIaceDLNM-results-7.RData"))
load(file = file.path(resultpath, "sim-SIaceDLNM-results-8.RData"))

simresults <- c(simresults1, simresults2, simresults3, simresults4, 
                simresults5, simresults6, simresults7, simresults8)




### TABLES ######
## read data
sumresults <- lapply(simresults, function(results) {
  indexresults <- data.frame()
  wlresults <- data.frame()
  fEresults <- data.frame()
  gtresults <- data.frame()
  thetaresults <- data.frame()
  if(length(results) > 1){
    para <- results$para
    result <- results$acmeDLNM
    convergence <- result$convergence == 0
    if(!is.null(result$fE)){
      result$index$Nt = as.numeric(para[1])
      result$index$wltype = para[2]
      result$index$fEtype = para[3]
      result$index$iter = as.numeric(para[4])
      result$index$time = result$opttime
      result$index$convergence = convergence
      result$index$name = c("PM25", "O3", "NO2")
      indexresults <- rbind(indexresults, result$index)
      
      result$wl$Nt = as.numeric(para[1])
      result$wl$wltype = para[2]
      result$wl$fEtype = para[3]
      result$wl$iter = as.numeric(para[4])
      result$wl$time = result$opttime
      result$wl$convergence = convergence
      result$wl$par = results$acmeDLNM$opt$par[3]
      wlresults <- rbind(wlresults, result$wl)

      result$fE$Nt = as.numeric(para[1])
      result$fE$wltype = para[2]
      result$fE$fEtype = para[3]
      result$fE$iter = as.numeric(para[4])
      result$fE$time = result$opttime
      result$fE$convergence = convergence
      result$fE$par = results$acmeDLNM$opt$par[2]
      fEresults <- rbind(fEresults, result$fE)

      result$gt$Nt = as.numeric(para[1])
      result$gt$wltype = para[2]
      result$gt$fEtype = para[3]
      result$gt$iter = as.numeric(para[4])
      result$gt$time = result$opttime
      result$gt$true <- result$gt$true - mean(result$gt$true) # center
      result$gt$mode <- result$gt$mode - mean(result$gt$mode) # center
      result$gt$ll <- result$gt$ll - mean(result$gt$mode) # center
      result$gt$ul <- result$gt$ul - mean(result$gt$mode) # center
      result$gt$par = results$acmeDLNM$opt$par[4]
      result$gt$convergence = convergence
      gtresults <- rbind(gtresults, result$gt)
      
      thetaresults <- rbind(thetaresults,
                            data.frame(Nt = as.numeric(para[1]),
                                       wltype = para[2],
                                       fEtype = para[3],
                                       iter = as.numeric(para[4]),
                                       theta = exp(results$acmeDLNM$opt$par[1])))
    }
  }
  return(list(indexresults, wlresults, fEresults, gtresults, thetaresults))
}
)



indexresults <- lapply(sumresults, "[[", 1)
indexresults <- data.table::rbindlist(indexresults)


wlresults <- lapply(sumresults, "[[", 2)
wlresults <- data.table::rbindlist(wlresults)


fEresults <- lapply(sumresults, "[[", 3)
fEresults <- data.table::rbindlist(fEresults)

gtresults <- lapply(sumresults, "[[", 4)
gtresults <- data.table::rbindlist(gtresults)

thetaresults <- lapply(sumresults, "[[", 5)
thetaresults <- data.table::rbindlist(thetaresults)




indexresults <- mutate(indexresults, cvg = as.numeric((ul >= true) & (ll <= true))) %>% 
  group_by(Nt, wltype, fEtype, name) %>%
  summarise(MSE = mean((est-true)^2),
            bias = mean(est-true),
            Cvg = mean(cvg),
            length = mean(ul-ll),
            MSE.MCSE = sd((est-true)^2)/sqrt(n()),
            Cvg.MCSE = sd(cvg)/sqrt(n()),
            bias.MCSE = sd(est-true)/sqrt(n()),
            length.MCSE = sd(ul-ll)/sqrt(n()),
            n = n())

indexresults %>% print(n = 100)
indexresults %>% filter(Nt %in% c(1000, 2000)) %>% knitr::kable(digits = 3)

wlsumm <- mutate(wlresults, cvg = as.numeric((ul >= true) & (ll <= true))) %>% 
  group_by(Nt, wltype, fEtype, iter) %>%
  summarise(RMSE = sqrt(mean((mode-true)^2)),
            cvg = mean(cvg),
            length = mean(ul-ll)) %>% 
  group_by(Nt, wltype, fEtype) %>% 
  summarise(RMSE.mean = mean(RMSE),
            RMSE.MCSE = sd(RMSE)/sqrt(n()),
            cvg.mean = mean(cvg),
            cvg.MCSE = sd(cvg)/sqrt(n()),
            length.mean = mean(length),
            length.MCSE = sd(length)/sqrt(n()),
            n = n())
wlsumm %>% 
  knitr::kable(digits = 3)



fEsumm <- mutate(fEresults, cvg = as.numeric((ul >= true) & (ll <= true))) %>% 
  group_by(Nt, wltype, fEtype, iter) %>%
  summarise(RMSE = sqrt(mean((mode-true)^2)),
            cvg = mean(cvg),
            length = mean(ul-ll)) %>% 
  group_by(Nt, wltype, fEtype) %>% 
  summarise(RMSE.mean = mean(RMSE),
            RMSE.MCSE = sd(RMSE)/sqrt(n()),
            cvg.mean = mean(cvg),
            cvg.MCSE = sd(cvg)/sqrt(n()),
            length.mean = mean(length),
            length.MCSE = sd(length)/sqrt(n()))
fEsumm %>% print(n = 100)
fEsumm %>% 
  knitr::kable(digits = 3)




fEsumm %>% filter(fEtype != "linear") %>%knitr::kable(digits = 3)
fEsumm %>% filter(fEtype == "linear08") %>% knitr::kable(digits = 3)
fEsumm %>% filter(fEtype != "linear", wltype != "type3") %>%knitr::kable(digits = 3)

thetasumm <- thetaresults %>%
  group_by(Nt, wltype, fEtype) %>%
  summarise(bias.mean = mean(theta-8),
            bias.MCSE = sd(theta)/sqrt(n()),
            RMSE.mean = sqrt(mean((theta-8)^2)),
            RMSE.MCSE = sd((theta-8)^2)/(2*sqrt(mean((theta-8)^2))*sqrt(n())),
            n = n())
thetasumm

gtsumm <- mutate(gtresults, cvg = as.numeric((ul >= true) & (ll <= true))) %>%
  group_by(Nt, wltype, fEtype, iter) %>%
  summarise(RMSE = sqrt(mean((mode-true)^2)),
            cvg = mean(cvg),
            length = mean(ul-ll)) %>% 
  group_by(Nt, wltype, fEtype) %>% 
  summarise(RMSE.mean = mean(RMSE),
            RMSE.MCSE = sd(RMSE)/sqrt(n()),
            cvg.mean = mean(cvg),
            cvg.MCSE = sd(cvg)/sqrt(n()),
            length.mean = mean(length),
            length.MCSE = sd(length)/sqrt(n()))
gtsumm %>% print(n = 100)

### report TABLES ###### 

## w and f
# choose one of them
wltype. <- "type1"
wltype. <- "type2"
wltype. <- "type3"

kable(filter(wlsumm,
       wltype == wltype., fEtype == "cubic") %>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE, n),
      digits = 3)
kable(filter(fEsumm, 
             wltype == wltype., fEtype == "cubic")%>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE),
      digits = 3)

kable(filter(wlsumm, 
             wltype == wltype., fEtype == "quadratic")%>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE),
      digits = 3)
kable(filter(fEsumm, 
             wltype == wltype., fEtype == "quadratic")%>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE),
      digits = 3)

kable(filter(wlsumm, 
             wltype == wltype., fEtype == "linear")%>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE),
      digits = 3)
kable(filter(fEsumm, 
             wltype == wltype., fEtype == "linear")%>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE),
      digits = 3)


## gt
# choose one of them
wltype. <- "type1"
wltype. <- "type2"
wltype. <- "type3"

kable(filter(gtsumm, 
             wltype == wltype., fEtype == "cubic")%>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE),
      digits = 3)
kable(filter(gtsumm, 
             wltype == wltype., fEtype == "quadratic")%>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE),
      digits = 3)
kable(filter(gtsumm, 
             wltype == wltype., fEtype == "linear")%>% 
        select(Nt, RMSE.mean, cvg.mean, length.mean, RMSE.MCSE, cvg.MCSE, length.MCSE),
      digits = 3)

## theta
# choose one of them
wltype. <- "type1"
wltype. <- "type2"
wltype. <- "type3"

kable(filter(thetasumm,
             wltype == wltype., fEtype == "cubic") %>% 
        select(Nt, bias.mean, RMSE.mean, bias.MCSE, RMSE.MCSE),
      digits = 3)
kable(filter(thetasumm,
             wltype == wltype., fEtype == "quadratic") %>% 
        select(Nt, bias.mean, RMSE.mean, bias.MCSE, RMSE.MCSE),
      digits = 3)
kable(filter(thetasumm,
             wltype == wltype., fEtype == "linear") %>% 
        select(Nt, bias.mean, RMSE.mean, bias.MCSE, RMSE.MCSE),
      digits = 3)








## 1. Weight functions

library(ggplot2)
library(ggpubr)

theme_set(theme_bw())
theme_replace(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
GGPLOTTEXTSIZE <- 25
GGPLOTSTSIZE <- 24
GGPLOTLEGENDSIZE <- 23

PLOTWIDTH <- 12
PLOTHEIGHT <- 9

set.seed(as.numeric(1))

maxL <- 14
theta <- 8
Nt <- 1000


cat("start: ", lst, "\n")

gt <- function(x) sin(x/150)
index.weight.ture.uncon <- c(1,0.5,0.3)
index.weight.ture <- index.weight.ture.uncon / sqrt(sum(index.weight.ture.uncon^2))
# sum(index.weight.ture^2) # 1

ttmp <- 1:(maxL+Nt)
ttmp <- ttmp[-(1:maxL)]
meangt <- mean(gt(ttmp))
otherterm <- data.frame(trend = gt(ttmp) - meangt,
                        intercept = 0)


maxLreal <- maxL + 1

wll <- function(l, type){
 switch (type,
         type1 = {
                  wlc <- function(l) dnorm(l, mean = 3, sd = 3.5)^2
                  wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
                  wl <- function(l) dnorm(l, mean = 3, sd = 3.5)/wl_de
                },
                type2 = {
                  wlc <- function(l) (1/(1+exp(l-8)))^2
                  wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
                  wl <- function(l) 1/(1+exp(l-8))/wl_de
                },
                type3 = {
                  wlc <- function(l) (1/(1+exp(0.3*l)))^2
                  wl_de <- sqrt(integrate(wlc, lower = 0, upper = maxLreal)$value)
                  wl <- function(l) 1/(1+exp(0.3*l))/wl_de
                }
      )
  return(wl(l))
}

l <- seq(0, 15, length.out = 1000)
wltrue1 <- wll(l, type = "type1")
wltrue2 <- wll(l, type = "type2")
wltrue3 <- wll(l, type = "type3")

wl_df <- data.frame(l = rep(l, 3),
                    wl = c(wltrue1,wltrue2,wltrue3),
                    Type = rep(c("Type1", "Type2", "Type3"), each = 1000))

p <- ggplot(data = wl_df, aes(x = l, y = wl)) +
  geom_line(aes(color = Type), linewidth = 3) + 
  xlab("Lag") + ylab("Weight w")
p <- p + theme(text = element_text(size = GGPLOTTEXTSIZE),
             legend.text=element_text(size=GGPLOTLEGENDSIZE),
             plot.subtitle=element_text(size=GGPLOTSTSIZE),
             legend.spacing.y = unit(0.9, 'cm') ) +
  guides(color = guide_legend(title = NULL)) + 
  scale_x_continuous(breaks=seq(0,14,1))

p <- p + scale_color_manual(values = c("Type1" = "#d7191c", "Type2" = "#fdae61", "Type3" = "#2c7bb6"))
ggsave(p, file = file.path(figurepath, "aceDLNM-true-wl.pdf"), width = PLOTWIDTH, height = PLOTHEIGHT)



## 2. Effect of E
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
E.true <- sapply((1:Nt)+maxL, function(s) sum(x.index[s - c(0:maxL)] * wl.discrete))



Emax <- ceiling(max(E.true, na.rm = TRUE))
Emin <- floor(min(E.true, na.rm = TRUE))


fEE <- function(E, type){
  switch (type,
    cubic = {fEtmp <- function(E) (E-(Emin + (Emax-Emin)*0.3))*(E-(Emin + (Emax-Emin)*0.2))*(E-(Emin + (Emax-Emin)*0.9))
            fE <- function(E) fEtmp(E) / (fEtmp(Emax)/2.5) + 2.5
          },
    linear = {
      fEtmp <- function(E) 0
      fE <- function(E) 0.8*(E-(Emax+Emin)/2) / ((Emax - Emin)/3.5) + 3
    },
    quadratic = {
      fEtmp <- function(x){25*(dnorm(((2*((x-Emin)/(Emax-Emin)+0.18) - 1.1))))}
      fE <- function(x) -fEtmp(x)+11
    }
  )
  return(fE(E))
}

E <- seq(Emin, Emax, length.out = 1000)
fEtrue1 <- fEE(E, type = "cubic")
fEtrue2 <- fEE(E, type = "quadratic")
fEtrue3 <- fEE(E, type = "linear")


fE_df <- data.frame(E = rep(E, 3),
                    fE = c(fEtrue1,fEtrue2,fEtrue3),
                    Type = rep(c("Type1", "Type2", "Type3"), each = 1000))
fE_df$Type <- factor(fE_df$Type, levels = c("Type1", "Type2", "Type3"))
p <- ggplot(data = fE_df, aes(x = E, y = fE)) +
  geom_line(aes(color = Type), linewidth = 3) + 
  xlab("Adaptive Cumulative Exposure") + ylab("ACERF f")
p <- p + theme(text = element_text(size = GGPLOTTEXTSIZE),
               legend.text=element_text(size=GGPLOTLEGENDSIZE),
               plot.subtitle=element_text(size=GGPLOTSTSIZE),
               legend.spacing.y = unit(0.9, 'cm') ) +
  guides(color = guide_legend(title = NULL))

p <- p + scale_color_manual(values = c("Type1" = "#d7191c", "Type2" = "#fdae61", "Type3" = "#2c7bb6"))


ggsave(p, file = file.path(figurepath, "aceDLNM-true-fE.pdf"), width = PLOTWIDTH, height = PLOTHEIGHT)
