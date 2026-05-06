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
+ replicate the simulation: `sim-AICstacking.R`
+ analyze the results: `sim-AppendixAICstacking-analysis.R`

### Supplementary Appendix G.1
+ replicate the simulation: `sim-SIaceDLNM.R`
+ analyze the results: `sim-SIaceDLNM-analysis.R`

### Supplementary Appendix G.2
+ replicate the simulation: `sim-SIdrfDLNM.R`
+ analyze the results: `sim-SIdrfDLNM-analysis.R`

### Supplementary Appendix G.3
+ replicate the simulation: `sim-AppendixAICstacking.R`
+ analyze the results: `sim-AppendixAICstacking-analysis.R`

## Application

**The datasets are private**. 

+ run the model: `SIaceDLNM.R`, `SIdrfDLNM.R`, `aceDLNMadditive.R`, `drfDLNMadditive.R`
+ replicate the main results: `estimand-main.R`, `estimand-byyear.R`, `estimand-byCD.R`
+ sensitivity analyses: `estimand-main-sensitive.R`, `estimand-byyear-sensitive.R`, `estimand-byCD-sensitive.R`, `estimand-IQR.R`