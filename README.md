# A Unified Framework for Multiple Exposure Distributed Lag Non-Linear Models for Air Pollution Epidemiology
Source code to replicate the results in the paper *A Unified Framework for Multiple Exposure Distributed Lag Non-Linear Models for Air Pollution Epidemiology*

## Package 
Install the `R` package `mDLNM` from [GitHub](https://github.com/tianyi-pan/mDLNM)
```R
# install.packages("devtools")
devtools::install_github("tianyi-pan/mDLNM")
```

## Simulation
### Section 6
+ replicate the simulation: `Simulation/sim-AICstacking.R`, `Simulation/sim-AICstacking-SL.R`
+ analyze the results: `Simulation/sim-stacking-analysis.R`, `Simulation/sim-AICstacking-SL-analysis.R`

### Supplementary Appendix H.1
+ replicate the simulation: `Simulation/sim-SIaceDLNM.R`, `Simulation/sim-SIaceDLNM-delta.R`
+ analyze the results: `Simulation/sim-SIaceDLNM-analysis.R`, `Simulation/sim-SIaceDLNM-SIdrfDLNM-delta-summary.R`

### Supplementary Appendix H.2
+ replicate the simulation: `Simulation/sim-SIdrfDLNM.R`, `Simulation/sim-SIdrfDLNM-delta.R` 
+ analyze the results: `Simulation/sim-SIdrfDLNM-analysis.R`, `Simulation/sim-SIaceDLNM-SIdrfDLNM-delta-summary.R`

### Supplementary Appendix H.4
+ replicate the simulation: `Simulation/sim-AppendixAICstacking.R`
+ analyze the results: `Simulation/sim-AppendixAICstacking-analysis.R`

### Supplementary Appendix H.5
+ replicate the simulation: `Simulation/sim-AppendixInteraction.R`
+ analyze the results: `Simulation/sim-AppendixInteraction-analysis.R`


### Supplementary Appendix H.6
+ replicate the simulation: `Simulation/sim-AppendixM9.R`
+ analyze the results: `Simulation/sim-AppendixM9-analysis.R`


## Application

**The datasets are private**. 

+ models in the main analysis: `Application/SIaceDLNM.R`, `Application/SIdrfDLNM.R`, `Application/aceDLNMadditive.R`, `Application/drfDLNMadditive.R`
+ replicate the main results: `Application/estimand-main.R`, `Application/estimand-byyear.R`, `Application/estimand-byCD.R`
+ sensitivity analyses: `Application/estimand-main-sensitive.R`, `Application/estimand-byyear-sensitive.R`, `Application/estimand-byCD-sensitive.R`, `Application/estimand-IQR.R`
+ Comparison with existing models on the entire dataset: `Application/Existing-Models/`
+ Comparison with existing models on the Toronto dataset: `Application/Toronto/`