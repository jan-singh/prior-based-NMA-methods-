
# Background ####

# In this script, we check the Rhat statistics for the model parameters from the application of each prior-based method to each data set, to determine whether the MCMC sampling has converged.

# Hussein 2023, Normal likelihood ####

## Read-in NMA results Stan objects ####

# The directory for this project, will need to be changed if run on another machine, all subsequent file paths are relative to this directory.
workDir <- "Z:/My Documents/JSINGH/nihrDseFellowship2023/methodsReviewManuscript/priorMethodsReview2024/"

fileNames <- c(
  paste0("nmaReNormal", "_", "hussein2023NormalData24weeksRct.rds"),
  paste0("nmaReNormal", "_", "hussein2023NormalData24weeksNonRct.rds"),
  paste0("nmaReNormal", "Np", "_", "hussein2023NormalData24weeks.rds"),
  paste0("nmaReNormalPp", "0_5", "_", "hussein2023NormalData24weeks.rds"),
  paste0("nmaReNormalCp", "_", "hussein2023NormalData24weeks.rds"),
  paste0("nmaReNormalIp2Stage", "_", "hussein2023NormalData24weeks.rds"),
  paste0("nmaReNormalIpVi2Stage", "_", "hussein2023NormalData24weeks.rds"),
  paste0("nmaReNormalMp2Stage", "_", "hussein2023NormalData24weeks.rds")
)

filePaths <- paste0(workDir, "results/stan/", fileNames)

# The objects contain the results from fitting a standard fixed effects NMA to the RCT and RWE studies in Stan.
stanObjects        <- lapply(filePaths, readRDS)
modelNames         <- c("RCT", "RWE", "NP", "PP", "CP", "IP", "IPVI", "MP")
names(stanObjects) <- modelNames



## Check Rhat statistics ####

# This function identifies whether there are any parameters within this Stan object with Rhat greater than 1.05

checkRhat <- function(stanObject){
  stanSummary <- summary(stanObject$stanOutput)$summary
  rhatStats   <- stanSummary[, "Rhat"]
  rhatCheck   <- rhatStats > 1.05
  if (any(rhatCheck, na.rm = T)){
    message <- "Rhat > 1.05"
  } else {
    message <- "All Rhat < 1.05"
  }
  return(message)
}

rhatCheckNormal <- sapply(stanObjects, checkRhat)
rhatCheckNormal

# Binomial data set - Efthimiou et al ####
## Read-in NMA results Stan objects ####

# The directory for this project, will need to be changed if run on another machine, all subsequent file paths are relative to this directory.
workDir <- "Z:/My Documents/JSINGH/nihrDseFellowship2023/methodsReviewManuscript/priorMethodsReview2024/"

fileNames <- c(
  paste0("nmaReBinomial", "_", "efthimiou2017BinomialDataRct.rds"),
  paste0("nmaReBinomial", "_", "efthimiou2017BinomialDataNonRct.rds"),
  paste0("nmaReBinomial", "Np", "_", "efthimiou2017BinomialData.rds"),
  paste0("nmaReBinomial", "Pp", "0_5", "_", "efthimiou2017BinomialData.rds"),
  paste0("nmaReBinomial", "Cp", "_", "efthimiou2017BinomialData.rds"),
  paste0("nmaReBinomial", "Ip2Stage", "_", "efthimiou2017BinomialData.rds"),
  paste0("nmaReBinomial", "IpVi2Stage", "_", "efthimiou2017BinomialData.rds"),
  paste0("nmaReBinomial", "Mp2Stage", "_", "efthimiou2017BinomialData.rds")
)

filePaths <- paste0(workDir, "results/stan/", fileNames)

# The objects contain the results from fitting a standard fixed effects NMA to the RCT and RWE studies in Stan.
stanObjects        <- lapply(filePaths, readRDS)
modelNames         <- c("RCT", "RWE", "NP", "PP", "CP", "IP", "IPVI", "MP")
names(stanObjects) <- modelNames


## Check Rhat statistics ####

# This function identifies whether there are any parameters within this Stan object with Rhat greater than 1.05

checkRhat <- function(stanObject){
  stanSummary <- summary(stanObject$stanOutput)$summary
  rhatStats   <- stanSummary[, "Rhat"]
  rhatCheck   <- rhatStats > 1.05
  if (any(rhatCheck, na.rm = T)){
    message <- "Rhat > 1.05"
  } else {
    message <- "All Rhat < 1.05"
  }
  return(message)
}

rhatCheckBinomial <- sapply(stanObjects, checkRhat)
rhatCheckBinomial

# Poisson data set - Jenkins et al ####
## Read-in NMA results Stan objects ####

# The directory for this project, will need to be changed if run on another machine, all subsequent file paths are relative to this directory.
workDir <- "Z:/My Documents/JSINGH/nihrDseFellowship2023/methodsReviewManuscript/priorMethodsReview2024/"

fileNames <- c(
  paste0("nmaRePoisson", "_", "jenkins2021PoissonDataRct.rds"),
  paste0("nmaRePoisson", "_", "jenkins2021PoissonDataNonRct.rds"),
  paste0("nmaRePoisson", "Np", "_", "jenkins2021PoissonData.rds"),
  paste0("nmaRePoisson", "Pp", "0_5", "_", "jenkins2021PoissonData.rds"),
  paste0("nmaRePoisson", "Cp", "_", "jenkins2021PoissonData.rds"),
  paste0("nmaRePoisson", "Ip2Stage", "_", "jenkins2021PoissonData.rds"),
  paste0("nmaRePoisson", "IpVi2Stage", "_", "jenkins2021PoissonData.rds"),
  paste0("nmaRePoisson", "Mp2Stage", "_", "jenkins2021PoissonData.rds")
)

filePaths <- paste0(workDir, "results/stan/", fileNames)

# The objects contain the results from fitting a standard fixed effects NMA to the RCT and RWE studies in Stan.
stanObjects        <- lapply(filePaths, readRDS)
modelNames         <- c("RCT", "RWE", "NP", "PP", "IP", "IPVI", "CP", "MP")
names(stanObjects) <- modelNames


## Check Rhat statistics ####

# This function identifies whether there are any parameters within this Stan object with Rhat greater than 1.05

checkRhat <- function(stanObject){
  stanSummary <- summary(stanObject$stanOutput)$summary
  rhatStats   <- stanSummary[, "Rhat"]
  rhatCheck   <- rhatStats > 1.05
  if (any(rhatCheck, na.rm = T)){
    message <- "Rhat > 1.05"
  } else {
    message <- "All Rhat < 1.05"
  }
  return(message)
}

rhatCheckPoisson <- sapply(stanObjects, checkRhat)
rhatCheckPoisson

# Save Rhat statistics ####

rhatCheckList <- list(rhatHussein2023   = rhatCheckNormal, 
                      rhatEfthimiou2017 = rhatCheckBinomial,
                      rhatJenkins2021   = rhatCheckPoisson)

saveRDS(object = rhatCheckList,
        file   = paste0(workDir, "results/", "rhatCheck.rds"))
