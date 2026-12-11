## load packages
library(dplyr)
library(knitr)

resultpath <- "results"

models <- c("Single-Index ACE-DLNM" = "acmeDLNM",
            "Single-Index DRF-DLNM" = "sidDLNM",
            "Additive ACE-DLNM" = "aceDLNMadditive",
            "Additive DRF-DLNM" = "drfDLNMadditive")
summary.delta <- list()

### TABLES ######
for (simulation in c("SIaceDLNM", "SIdrfDLNM")) {

  
  result.files <- list.files(
    resultpath,
    pattern = paste0("^sim-", simulation, "-delta-results-[0-9]+\\.RData$"),
    full.names = TRUE
  )
  if (length(result.files) == 0) {
    cat("No saved results for", simulation, "\n")
    next
  }

  batch <- as.integer(sub(".*-([0-9]+)\\.RData$", "\\1", basename(result.files)))
  result.files <- result.files[order(batch)]
  simresults <- unlist(lapply(result.files, function(file) {
    dat <- new.env(parent = emptyenv())
    load(file = file, envir = dat)
    batch <- sub(".*-([0-9]+)\\.RData$", "\\1", basename(file))
    get(paste0("simresults", batch), envir = dat, inherits = FALSE)
  }), recursive = FALSE)


  failed <- vapply(simresults, function(results) {
    !is.list(results) || is.null(results$para) || !is.null(results$error)
  }, logical(1))
  cat("\n", simulation, ": ", sum(failed), " failed entries skipped.\n", sep = "")
  simresults <- simresults[!failed]

  sumresults <- lapply(simresults, function(results) {
    para <- results$para
    if (simulation == "SIaceDLNM") {
      scenario <- data.frame(Nt = as.numeric(para[1]),
                             wltype = para[2],
                             fEtype = para[3],
                             iter = as.numeric(para[4]))
    } else {
      scenario <- data.frame(Nt = as.numeric(para[1]),
                             fsurface.type = para[2],
                             iter = as.numeric(para[3]))
    }

    bind_rows(lapply(seq_along(models), function(j) {
      delta <- results[[models[j]]]$delta
      if (is.null(delta)) return(NULL)
      data.frame(scenario,
                 method = names(models)[j],
                 delta.true = delta$delta.true,
                 delta.est = delta$est,
                 delta.ll = delta$ll,
                 delta.ul = delta$ul)
    }))
  })

  deltaresults <- bind_rows(sumresults)
  if (nrow(deltaresults) == 0) {
    cat("No usable results for", simulation, "\n")
    next
  }
  deltaresults$method <- factor(deltaresults$method, levels = names(models))

  if (simulation == "SIaceDLNM") {
    group.vars <- c("Nt", "wltype", "fEtype", "method")
  } else {
    group.vars <- c("Nt", "fsurface.type", "method")
  }


  resulstsumm <- deltaresults %>%
    group_by(across(all_of(group.vars))) %>%
    summarise(rmse = sqrt(mean((delta.est - delta.true)^2)),
              bias = abs(mean(delta.est - delta.true)),
              cvg = mean((delta.ll <= delta.true) & (delta.ul >= delta.true)),
              width = median(delta.ul - delta.ll),
              n = n(),
              .groups = "drop")

  summary.delta[[simulation]] <- resulstsumm
  resulstsumm %>%
    knitr::kable(digits = 4,
                 col.names = c(group.vars[-length(group.vars)], "Method",
                               "RMSE", "Bias", "Cvg", "Width", "n")) %>%
    print()
}
