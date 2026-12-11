## load packages
library(mDLNM)

region.choose <- "center"
exposure.choose <- "PM25_O3_NO2"

nthreads <- 120   ## OpenMP threads for AICdata
nworkers <- 60   ## R processes for SuperLearner



for (response.type in c("mort_all_count", "mort_cir_count", "mort_Pulm_count")) { 
          
     ## load the four fitted models
     model.names <- c("aceDLNMadditive", "drfDLNMadditive",
                    "SIaceDLNM", "sidDLNM")

     mod.list <- list()

     for (model.name in model.names) {


          modelname <- file.path(
               "results", 
               paste0("CD3520last5_NAPS_", model.name, "_maxL14_",region.choose, 
                    "_", response.type, "_", exposure.choose, ".RData"))

          cat("Load model: ", modelname, "\n")

          model.env <- new.env()
          load(modelname, envir = model.env)

          mod.list[[model.name]] <- model.env$results
     }


     ## shared standardization constants
     PM25.mean <- model.env$PM25.mean
     PM25.sd <- model.env$PM25.sd
     O3.mean <- model.env$O3.mean
     O3.sd <- model.env$O3.sd
     NO2.mean <- model.env$NO2.mean
     NO2.sd <- model.env$NO2.sd

     rm(model.env)


     ## calculate the four interventions
     for (case in c(1,2,3,4)) {

          if(case==1) {
               c1 <- -0.1; c2 <- 0; c3 <- 0
          } else if(case==2) {
               c1 <- 0; c2 <- -0.1; c3 <- 0
          } else if(case==3) {
               c1 <- 0; c2 <- 0; c3 <- -0.1
          } else if(case==4) {
               c1 <- -0.1; c2 <- -0.1; c3 <- -0.1
          }

          summ_data_name <- file.path(
               "summary",
               paste0("CD3520last5_NAPS_SL_AIC_maxL14_", region.choose,
                    "_", response.type, "_", exposure.choose,
                    "_", c1, "_", c2, "_", c3, ".RData")
          )


          cat("Processing: ", summ_data_name, "\n")


          ## counterfactual data for each model
          dat.c.list <- list()

          for (model.name in model.names) {

               dat.fit <- mod.list[[model.name]]$inputdata
               dat.fit.c <- dat.fit

               if(model.name %in% c("aceDLNMadditive", "drfDLNMadditive")) {

                    dat.fit.c$x1 <- dat.fit$PM25 * (1 + c1)
                    dat.fit.c$x2 <- dat.fit$O3 * (1 + c2)
                    dat.fit.c$x3 <- dat.fit$NO2 * (1 + c3)

               } else {

                    dat.fit.c$x1 <- (dat.fit$PM25 * (1 + c1) - PM25.mean) / PM25.sd
                    dat.fit.c$x2 <- (dat.fit$O3 * (1 + c2) - O3.mean) / O3.sd
                    dat.fit.c$x3 <- (dat.fit$NO2 * (1 + c3) - NO2.mean) / NO2.sd
               }

               dat.c.list[[model.name]] <- dat.fit.c
          }


          ## AIC quantities for the current intervention
          cat("Calculate AIC data for current intervention\n")
          AIC.data <- Map(
               AICdata, mod.list, dat.c.list[names(mod.list)],
               nthreads = nthreads,
               verbose = TRUE
          )
          cat("Finished calculating AIC data for current intervention\n")

          ## prepare Super Learner data for the current intervention
          cat("Prepare Super Learner data for current intervention\n")
          SL.data <- Map(
               SLdata, mod.list, dat.c.list[names(mod.list)],
               MoreArgs = list(
                    nthreads = 1,
                    verbose = TRUE
               )
          )
          cat("Finished preparing Super Learner data for current intervention\n")


          ## Super Learner: 10-fold CV and complete delete-one jackknife
          ## Both losses return only point estimates and confidence intervals
          cat("Calculate Super Learner results\n")

          SL.results <- list()

          SL.results$par <- SuperLearner(
               SL.data,
               CI = 0.95,
               K = 10,
               seed = 123,
               nworkers = nworkers,
               verbose = TRUE
          )


          ## AIC averaging: both criteria, point estimates and both CI types
          cat("Calculate AIC averaging results\n")

          AIC.results <- list()

          AIC.results$par <- lapply(
               AICaverage(AIC.data, CI = 0.95)[c("AIC_conventional", "AIC_cAIC")],
               "[", c("estimate", "ci", "ci.conventional")
          )


          # save only point estimates and confidence intervals
          save(SL.results, AIC.results, file = summ_data_name)


          cat("Saved: ", summ_data_name, "\n")
     }
}

cat("Finish all.\n")
