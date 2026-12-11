## load packages
library(dplyr)
library(knitr)
library(ggplot2)
library(patchwork)

## paths
resultpath <- "results"

figurepath <- file.path("figures/sim-AppendixM9", "c")
if (!dir.exists(figurepath)) dir.create(figurepath, recursive = TRUE)


load(file = file.path(resultpath, "sim-AppendixM9-1.RData"))
load(file = file.path(resultpath, "sim-AppendixM9-2.RData"))
load(file = file.path(resultpath, "sim-AppendixM9-3.RData"))
load(file = file.path(resultpath, "sim-AppendixM9-4.RData"))
load(file = file.path(resultpath, "sim-AppendixM9-5.RData"))
load(file = file.path(resultpath, "sim-AppendixM9-6.RData"))
simresults <- c(simresults1,  simresults2, simresults3, simresults4, simresults5, simresults6)
source("pBStacking_weights.R")



set.seed(123)
ii <- 1
sumresults <- lapply(simresults, function(results) {
  tryCatch({
    cat(ii, " "); ii <<- ii + 1

    if (!is.list(results) ||
        !all(c("para", "acmeDLNM", "sidDLNM") %in% names(results))) {
      return(NULL)
    }

    para <- results$para
    Nt <- as.numeric(para[1])
    wltype <- para[2]
    ax <- as.numeric(para[3])
    aE <- as.numeric(para[4])

    par.true <- results$acmeDLNM$par$par.true
    par.est.acmeDLNM <- results$acmeDLNM$par$est
    par.ll.acmeDLNM <- results$acmeDLNM$par$ll
    par.ul.acmeDLNM <- results$acmeDLNM$par$ul

    par.est.sidDLNM <- results$sidDLNM$par$est
    par.ll.sidDLNM <- results$sidDLNM$par$ll
    par.ul.sidDLNM <- results$sidDLNM$par$ul

    ## Conditional AIC selection: TRUE selects Single-Index DRF-DLNM.
    AIC.cAIC <- (results$sidDLNM$AIC$AIC_cAIC -
                results$acmeDLNM$AIC$AIC_cAIC) < 0
    par.est.cAIC <- ifelse(AIC.cAIC, par.est.sidDLNM, par.est.acmeDLNM)
    par.ll.cAIC <- ifelse(AIC.cAIC, par.ll.sidDLNM, par.ll.acmeDLNM)
    par.ul.cAIC <- ifelse(AIC.cAIC, par.ul.sidDLNM, par.ul.acmeDLNM)

    weight.pBStacking <- pBStacking_weights(
      results$acmeDLNM$NCVresults$Pnei,
      results$sidDLNM$NCVresults$Pnei
    )[2]
    par.est.pBStacking.avg <- weight.pBStacking * par.est.sidDLNM +
      (1 - weight.pBStacking) * par.est.acmeDLNM

    par.sample.sidDLNM <- results$sidDLNM$par.sample.sidDLNM
    par.sample.acmeDLNM <- results$acmeDLNM$par.sample.acmeDLNM
    stopifnot(length(par.sample.sidDLNM) == length(par.sample.acmeDLNM))

    p.pBStacking <- rbinom(n = length(par.sample.sidDLNM), size = 1,
                           prob = weight.pBStacking)
    par.sample.pBStacking <- p.pBStacking * par.sample.sidDLNM +
      (1 - p.pBStacking) * par.sample.acmeDLNM
    par.ll.pBStacking.avg <- quantile(par.sample.pBStacking, 0.025)
    par.ul.pBStacking.avg <- quantile(par.sample.pBStacking, 0.975)

    data.frame(Nt = Nt,
               wltype = wltype,
               ax = ax,
               aE = aE,
               par.true = par.true,
               AIC.cAIC = AIC.cAIC,
               par.est.acmeDLNM = par.est.acmeDLNM,
               par.ll.acmeDLNM = par.ll.acmeDLNM,
               par.ul.acmeDLNM = par.ul.acmeDLNM,
               par.est.sidDLNM = par.est.sidDLNM,
               par.ll.sidDLNM = par.ll.sidDLNM,
               par.ul.sidDLNM = par.ul.sidDLNM,
               par.est.cAIC = par.est.cAIC,
               par.ll.cAIC = par.ll.cAIC,
               par.ul.cAIC = par.ul.cAIC,
               par.est.pBStacking.avg = par.est.pBStacking.avg,
               par.ll.pBStacking.avg = par.ll.pBStacking.avg,
               par.ul.pBStacking.avg = par.ul.pBStacking.avg)
  }, error = function(e) {
    cat("Error in processing one simulation result: ", conditionMessage(e), "\n")
    return(NULL)
  })
})

AICresults <- bind_rows(sumresults)



AICresults <- AICresults %>%
  group_by(Nt, wltype, ax, aE) %>%
  slice_head(n = 1000) %>%
  ungroup()

### Numerical summaries ######
resulstsumm <- AICresults %>%
  group_by(Nt, wltype, ax, aE) %>%
  summarise(acmeDLNM.bias = abs(mean(par.est.acmeDLNM - par.true)),
            acmeDLNM.rmse = sqrt(mean((par.est.acmeDLNM - par.true)^2)),
            acmeDLNM.cvg = mean((par.ll.acmeDLNM <= par.true) & (par.ul.acmeDLNM >= par.true)),
            acmeDLNM.width = median(par.ul.acmeDLNM - par.ll.acmeDLNM),

            sidDLNM.bias = abs(mean(par.est.sidDLNM - par.true)),
            sidDLNM.rmse = sqrt(mean((par.est.sidDLNM - par.true)^2)),
            sidDLNM.cvg = mean((par.ll.sidDLNM <= par.true) & (par.ul.sidDLNM >= par.true)),
            sidDLNM.width = median(par.ul.sidDLNM - par.ll.sidDLNM),

            cAIC.bias = abs(mean(par.est.cAIC - par.true)),
            cAIC.rmse = sqrt(mean((par.est.cAIC - par.true)^2)),
            cAIC.cvg = mean((par.ll.cAIC <= par.true) & (par.ul.cAIC >= par.true)),
            cAIC.width = median(par.ul.cAIC - par.ll.cAIC),

            pBStacking.bias = abs(mean(par.est.pBStacking.avg - par.true)),
            pBStacking.rmse = sqrt(mean((par.est.pBStacking.avg - par.true)^2)),
            pBStacking.cvg = mean((par.ll.pBStacking.avg <= par.true) & (par.ul.pBStacking.avg >= par.true)),
            pBStacking.width = median(par.ul.pBStacking.avg - par.ll.pBStacking.avg),
            n = n(),
            .groups = "drop")

method.code <- c("acmeDLNM", "sidDLNM", "cAIC", "pBStacking")
method.name <- c("Single-Index ACE-DLNM", "Single-Index DRF-DLNM",
                 "Conditional AIC", "Stacking")

summary.table <- bind_rows(lapply(seq_along(method.code), function(j) {
  resulstsumm %>%
    transmute(Nt, wltype, ax, aE,
              Method = method.name[j],
              Bias = .data[[paste0(method.code[j], ".bias")]],
              RMSE = .data[[paste0(method.code[j], ".rmse")]],
              Cvg = .data[[paste0(method.code[j], ".cvg")]],
              Width = .data[[paste0(method.code[j], ".width")]],
              n)
})) %>%
  mutate(Method = factor(Method, levels = method.name)) %>%
  arrange(Nt, wltype, ax, aE, Method)

print(knitr::kable(summary.table, digits = 4, row.names = FALSE))