
# Background ####

# In this script, we define the R functions which are called to implement the Stan models for the different prior-based NMA methods.


# Define R function to re-format data set ####

# This function transforms a data frame from the study-level (one row per study) format required to fit NMA models in BUGS based on NICE TSD 2 to the arm-level (one row per arm) format required to fit NMA models in Stan based on David Phillippo's PhD thesis.
studyToArmLevel <- function(studyLevelDataset, likelihood = "normal"){
  
  varyingNames        <- grep("^(t|y|se|N|r|n|E)\\d$", names(studyLevelDataset), value = T)
  orderIndex          <- order(sub("\\d$", "", varyingNames))
  orderedVaryingNames <- varyingNames[orderIndex]
  orderIndex          <- order(sub("^(t|y|se|N|r|n|E)", "", orderedVaryingNames))
  orderedVaryingNames <- orderedVaryingNames[orderIndex]
  
  vNames <- c("y", "t", "se", "N")
  if (likelihood == "binomial") vNames <- c("n", "r", "t")
  if (likelihood == "poisson") vNames <- c("E", "n", "r", "t")
  
  armLevelDataset <- reshape(data      = studyLevelDataset,
                             direction = "long",
                             v.names   = vNames,
                             varying   = orderedVaryingNames
  )
  
  armLevelDataset <- subset(armLevelDataset, !is.na(t))
  
  armLevelDataset$nArms <- armLevelDataset$time <- armLevelDataset$id <- NULL
  
  # To pass a numeric study ID to stan
  studyNames              <- unique(armLevelDataset$studyName)
  armLevelDataset$studyId <- match(armLevelDataset$studyName, studyNames)
  
  # To ensure non-RCT study rows follow RCT study rows in the data set passed to Stan
  orderIndex      <- order(!armLevelDataset$rct, armLevelDataset$studyId)
  armLevelDataset <- armLevelDataset[orderIndex, ]
  
  return(armLevelDataset)
}


# Define R functions to apply prior-based NMA methods ####

# This working directory will need to be changed when the models are implemented on a different machine.
workDir <- "Z:/My Documents/JSINGH/nihrDseFellowship2023/methodsReviewManuscript/priorMethodsReview2024/"

dir.create(paste0(workDir, "results/stan/"))

# We assume the data sets are in the format specified in NICE TSD 2, and the data sets contains observations (rows) corresponding to RCTs followed by non-randomised studies, with a logical variable 'rct' identifying rows with evidence source.

# Stan implementation ####

# To set the number of MCMC iterations in the Stan model implementation.
nIterations_ <- 2000
nBurnin_     <- 1000


## Standard random effects NMA ####

# Network meta-analysis, random effects, Normal likelihood,
applyNmaReNormal <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset)
  
  treatments                 <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i            = nrow(armLevelDataset),
    y              = armLevelDataset$y,
    se             = armLevelDataset$se,
    trt            = armLevelDataset$newT,
    study          = armLevelDataset$newStudyId,
    prior_sd_mu    = 100,
    prior_sd_d     = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormal/")
  modelFile <- paste0(modelDir, "nmaReNormal.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Binomial likelihood,
applyNmaReBinomial <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "binomial")
  
  treatments                 <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDataset),  
    r           = armLevelDataset$r,
    n           = armLevelDataset$n,
    trt         = armLevelDataset$newT,
    study       = armLevelDataset$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomial/")
  modelFile <- paste0(modelDir, "nmaReBinomial.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Poisson likelihood,
applyNmaRePoisson <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "poisson")
  
  treatments <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDataset),
    r           = armLevelDataset$r,
    n           = armLevelDataset$n,
    E           = armLevelDataset$E,
    trt         = armLevelDataset$newT,
    study       = armLevelDataset$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoisson/")
  modelFile <- paste0(modelDir, "nmaRePoisson.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}



## Informative prior 2 stage ####

# To use the summary function to read posterior estimates from Stan object.
library(rstan)

# Network meta-analysis, random effects, Normal likelihood, informative prior, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaReNormalIp2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset)
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT       <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT       <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct), 
    y           = armLevelDatasetNonRct$y,
    se          = armLevelDatasetNonRct$se,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormalIpStage1/")
  modelFile <- paste0(modelDir, "nmaReNormalIpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs        <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs     <- rep(100, length(treatmentNames) - 1)
  names(prior_dNrs) <- treatmentIndexRct$treatmentNames[-1]
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  # This tells us the treatment number in the RCT network for each treatment in the RWD studies network.
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  x                                  <- stanSummary[estimateIndex, "mean"]
  names(x)                           <- treatmentIndexNonRct$treatmentNames[-1]
  prior_dNrs[treatmentIndex2 - 1]    <- x
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct),
    y           = armLevelDatasetRct$y,
    se          = armLevelDatasetRct$se,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormalIpStage2/")
  modelFile <- paste0(modelDir, "nmaReNormalIpStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Binomial likelihood, informative prior, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaReBinomialIp2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "binomial")
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT          <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId    <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT          <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId    <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct),
    r           = armLevelDatasetNonRct$r,
    n           = armLevelDatasetNonRct$n,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomialIpStage1/")
  modelFile <- paste0(modelDir, "nmaReBinomialIpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs    <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs <- rep(100, length(treatmentNames) - 1)
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  prior_dNrs[treatmentIndex2 - 1]    <- stanSummary[estimateIndex, "mean"]
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct), 
    r           = armLevelDatasetRct$r,
    n           = armLevelDatasetRct$n,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomialIpStage2/")
  modelFile <- paste0(modelDir, "nmaReBinomialIpStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Poisson likelihood, informative prior, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaRePoissonIp2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "poisson")
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT       <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT       <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct),
    r           = armLevelDatasetNonRct$r,
    n           = armLevelDatasetNonRct$n,
    E           = armLevelDatasetNonRct$E,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoissonIpStage1/")
  modelFile <- paste0(modelDir, "nmaRePoissonIpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs    <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs <- rep(100, length(treatmentNames) - 1)
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  prior_dNrs[treatmentIndex2 - 1]    <- stanSummary[estimateIndex, "mean"]
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct), 
    r           = armLevelDatasetRct$r,
    n           = armLevelDatasetRct$n,
    E           = armLevelDatasetRct$E,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoissonIpStage2/")
  modelFile <- paste0(modelDir, "nmaRePoissonIpStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}



## Informative prior with variance inflation 2 stage ####

# To use the summary function to read posterior estimates from Stan object.
library(rstan)

# Network meta-analysis, random effects, Normal likelihood, informative prior with variance inflation, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaReNormalIpVi2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset)
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT       <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT       <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct), 
    y           = armLevelDatasetNonRct$y,
    se          = armLevelDatasetNonRct$se,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormalIpStage1/")
  modelFile <- paste0(modelDir, "nmaReNormalIpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs     <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs  <- rep(100, length(treatmentNames) - 1)
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  prior_dNrs[treatmentIndex2 - 1]    <- stanSummary[estimateIndex, "mean"]
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct),
    y           = armLevelDatasetRct$y,
    se          = armLevelDatasetRct$se,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormalIpViStage2/")
  modelFile <- paste0(modelDir, "nmaReNormalIpViStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Binomial likelihood, informative prior with variance inflation, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaReBinomialIpVi2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "binomial")
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT          <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId    <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT          <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId    <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct),
    r           = armLevelDatasetNonRct$r,
    n           = armLevelDatasetNonRct$n,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomialIpStage1/")
  modelFile <- paste0(modelDir, "nmaReBinomialIpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs    <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs <- rep(100, length(treatmentNames) - 1)
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  prior_dNrs[treatmentIndex2 - 1]    <- stanSummary[estimateIndex, "mean"]
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct), 
    r           = armLevelDatasetRct$r,
    n           = armLevelDatasetRct$n,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomialIpViStage2/")
  modelFile <- paste0(modelDir, "nmaReBinomialIpViStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Poisson likelihood, informative prior with variance inflation, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaRePoissonIpVi2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "poisson")
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT          <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId    <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT          <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId    <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct),
    r           = armLevelDatasetNonRct$r,
    n           = armLevelDatasetNonRct$n,
    E           = armLevelDatasetNonRct$E,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoissonIpStage1/")
  modelFile <- paste0(modelDir, "nmaRePoissonIpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs    <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs <- rep(100, length(treatmentNames) - 1)
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  prior_dNrs[treatmentIndex2 - 1]    <- stanSummary[estimateIndex, "mean"]
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct), 
    r           = armLevelDatasetRct$r,
    n           = armLevelDatasetRct$n,
    E           = armLevelDatasetRct$E,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoissonIpViStage2/")
  modelFile <- paste0(modelDir, "nmaRePoissonIpViStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}



## Original power prior ####

# Network meta-analysis, random effects, Normal likelihood, (original) power prior
applyNmaReNormalPp <- function(workDir_ = workDir, dataset, powerParameter, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset)
  
  treatments                 <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDataset),
    n_i_Rct     = sum(armLevelDataset$rct), 
    y           = armLevelDataset$y,
    se          = armLevelDataset$se,
    trt         = armLevelDataset$newT,
    study       = armLevelDataset$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    power       = powerParameter,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormalPp/")
  modelFile <- paste0(modelDir, "nmaReNormalPp.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
                     )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Binomial likelihood, (original) power prior
applyNmaReBinomialPp <- function(workDir_ = workDir, dataset, powerParameter, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "binomial")
  
  treatments                 <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDataset),
    n_i_Rct     = sum(armLevelDataset$rct),  
    r           = armLevelDataset$r,
    n           = armLevelDataset$n,
    trt         = armLevelDataset$newT,
    study       = armLevelDataset$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    power       = powerParameter,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomialPp/")
  modelFile <- paste0(modelDir, "nmaReBinomialPp.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Poisson likelihood, (original) power prior
applyNmaRePoissonPp <- function(workDir_ = workDir, dataset, powerParameter, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "poisson")
  
  treatments                 <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDataset),
    n_i_Rct     = sum(armLevelDataset$rct),  
    r           = armLevelDataset$r,
    n           = armLevelDataset$n,
    E           = armLevelDataset$E,
    trt         = armLevelDataset$newT,
    study       = armLevelDataset$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    power       = powerParameter,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoissonPp/")
  modelFile <- paste0(modelDir, "nmaRePoissonPp.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}


## Commensurate prior ####

# Network meta-analysis, random effects, Normal likelihood, commensurate prior
applyNmaReNormalCp <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset)
  
  treatments                 <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDataset),
    n_i_Rct     = sum(armLevelDataset$rct), 
    y           = armLevelDataset$y,
    se          = armLevelDataset$se,
    trt         = armLevelDataset$newT,
    study       = armLevelDataset$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormalCp/")
  modelFile <- paste0(modelDir, "nmaReNormalCp.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Binomial likelihood, commensurate prior
applyNmaReBinomialCp <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "binomial")
  
  treatments                 <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDataset),
    n_i_Rct     = sum(armLevelDataset$rct),  
    r           = armLevelDataset$r,
    n           = armLevelDataset$n,
    trt         = armLevelDataset$newT,
    study       = armLevelDataset$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomialCp/")
  modelFile <- paste0(modelDir, "nmaReBinomialCp.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Poisson likelihood, commensurate prior
applyNmaRePoissonCp <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "poisson")
  
  treatments                 <- unique(armLevelDataset$t)
  if (is.null(refTreatment_)){
    refTreatment <- treatments[1]
  } else {
    index        <- match(treatmentNames[refTreatment_], treatmentNames[treatments])
    treatments   <- c(treatments[index], treatments[-index])
    refTreatment <- treatments[1]
  }
  refTreatmentName           <- treatmentNames[refTreatment]
  armLevelDataset$newT       <- match(armLevelDataset$t, treatments)
  armLevelDataset$newStudyId <- match(armLevelDataset$studyId, unique(armLevelDataset$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndex                <- unique(armLevelDataset[, c("t", "newT")])
  treatmentIndex                <- treatmentIndex[order(treatmentIndex$newT), ]
  treatmentIndex$treatmentNames <- treatmentNames[treatmentIndex$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDataset),
    n_i_Rct     = sum(armLevelDataset$rct),  
    r           = armLevelDataset$r,
    n           = armLevelDataset$n,
    E           = armLevelDataset$E,
    trt         = armLevelDataset$newT,
    study       = armLevelDataset$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoissonCp/")
  modelFile <- paste0(modelDir, "nmaRePoissonCp.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndex)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}


## Mixture prior 2 stage ####

# To use the summary function to read posterior estimates from Stan object.
library(rstan)

# Network meta-analysis, random effects, Normal likelihood, mixture prior, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaReNormalMp2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset)
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT          <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId    <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT          <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId    <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct), 
    y           = armLevelDatasetNonRct$y,
    se          = armLevelDatasetNonRct$se,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormalMpStage1/")
  modelFile <- paste0(modelDir, "nmaReNormalMpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs     <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs  <- rep(100, length(treatmentNames) - 1)
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  prior_dNrs[treatmentIndex2 - 1]    <- stanSummary[estimateIndex, "mean"]
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct),
    y           = armLevelDatasetRct$y,
    se          = armLevelDatasetRct$se,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReNormalMpStage2/")
  modelFile <- paste0(modelDir, "nmaReNormalMpStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Binomial likelihood, mixture prior, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaReBinomialMp2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "binomial")
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT          <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId    <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT          <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId    <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct),
    r           = armLevelDatasetNonRct$r,
    n           = armLevelDatasetNonRct$n,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomialMpStage1/")
  modelFile <- paste0(modelDir, "nmaReBinomialMpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs    <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs <- rep(100, length(treatmentNames) - 1)
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  prior_dNrs[treatmentIndex2 - 1]    <- stanSummary[estimateIndex, "mean"]
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct), 
    r           = armLevelDatasetRct$r,
    n           = armLevelDatasetRct$n,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaReBinomialMpStage2/")
  modelFile <- paste0(modelDir, "nmaReBinomialMpStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}

# Network meta-analysis, random effects, Poisson likelihood, mixture prior, Stage 1: NMA of non-RCT data; Stage 2: NMA of RCT data with informative prior
applyNmaRePoissonMp2Stage <- function(workDir_ = workDir, dataset, nIterations = nIterations_, nBurnin = nBurnin_, treatmentNames, resultsFilename, refTreatment_ = NULL){
  
  armLevelDataset <- studyToArmLevel(dataset, "poisson")
  
  # We separate the RCT and non-RCT networks because we will first perform NMA of non-RCT data in Stage 1, then NMA of RCT data in Stage 2
  armLevelDatasetNonRct <- subset(armLevelDataset, !rct)
  armLevelDatasetRct    <- subset(armLevelDataset, rct)
  
  # We identify a treatment which is in both networks to specify as the reference treatment to ensure basic parameter estimates are passed consistently from Stage 1 to Stage 2
  nonRctTreatments <- unique(armLevelDatasetNonRct$t)
  rctTreatments    <- unique(armLevelDatasetRct$t)
  
  # to allow the reference treatment to be pre-specified when calling the function
  if (is.null(refTreatment_)){
    refTreatment <- Reduce(intersect, list(rctTreatments, nonRctTreatments))[1]
  } else {
    refTreatment <- refTreatment_
  }
  
  refTreatmentName <- treatmentNames[refTreatment]
  
  # We re-order treatments to specify the the same reference treatment when treatments are re-labelled in both data sets
  treatmentIndex   <- match(refTreatment, nonRctTreatments)
  nonRctTreatments <- c(nonRctTreatments[treatmentIndex], nonRctTreatments[-treatmentIndex])
  
  treatmentIndex   <- match(refTreatment, rctTreatments)
  rctTreatments    <- c(rctTreatments[treatmentIndex], rctTreatments[-treatmentIndex])
  
  # We relabel the treatments in each data set to allow NMA to be performed for each network separately
  armLevelDatasetNonRct$newT          <- match(armLevelDatasetNonRct$t, nonRctTreatments)
  armLevelDatasetNonRct$newStudyId    <- match(armLevelDatasetNonRct$studyId, unique(armLevelDatasetNonRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to assign informative priors
  treatmentIndexNonRct                <- unique(armLevelDatasetNonRct[, c("t", "newT")])
  treatmentIndexNonRct                <- treatmentIndexNonRct[order(treatmentIndexNonRct$newT), ]
  treatmentIndexNonRct$treatmentNames <- treatmentNames[treatmentIndexNonRct$t]
  
  armLevelDatasetRct$newT          <- match(armLevelDatasetRct$t, rctTreatments)
  armLevelDatasetRct$newStudyId    <- match(armLevelDatasetRct$studyId, unique(armLevelDatasetRct$studyId))
  
  # To match the new treatment numbers with the original treatment numbers, to match estimates with treatment names
  treatmentIndexRct                <- unique(armLevelDatasetRct[, c("t", "newT")])
  treatmentIndexRct                <- treatmentIndexRct[order(treatmentIndexRct$newT), ]
  treatmentIndexRct$treatmentNames <- treatmentNames[treatmentIndexRct$t]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetNonRct),
    r           = armLevelDatasetNonRct$r,
    n           = armLevelDatasetNonRct$n,
    E           = armLevelDatasetNonRct$E,
    trt         = armLevelDatasetNonRct$newT,
    study       = armLevelDatasetNonRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoissonMpStage1/")
  modelFile <- paste0(modelDir, "nmaRePoissonMpStage1.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # Extract posterior basic parameter estimates from non-RCT NMA
  stanSummary <- summary(stanOutput)$summary
  
  # To extract basic parameter estimates which have the form, e.g., 'd[2]'.
  estimateIndex <- grep("^d_pred\\[[0-9]+\\]$", row.names(stanSummary))
  
  # For treatments included in the non-RCT network, the prior distribution hyper-parameters are based on the posterior estimates from the NMA of non-RCTs, for treatments not included in the non-RCT network, the hyper-parameters are chosen to define a vague prior distribution
  prior_dNrs    <- rep(0, length(treatmentNames) - 1)
  prior_sd_dNrs <- rep(100, length(treatmentNames) - 1)
  
  # We identify the new treatment numbers in the RCT data set which correspond to the original treatment numbers in RCT + non-RCT data set for the treatments in the non-RCT network, we don't need to consider the reference treatment, to assign informative prior distributions
  treatmentIndex  <- match(treatmentIndexNonRct$t[-1], treatmentIndexRct$t)
  treatmentIndex2 <- treatmentIndexRct$newT[treatmentIndex]
  
  # Define informative priors, we minus one because we do not assign a prior to the reference treatment
  prior_dNrs[treatmentIndex2 - 1]    <- stanSummary[estimateIndex, "mean"]
  prior_sd_dNrs[treatmentIndex2 - 1] <- stanSummary[estimateIndex, "sd"]
  
  stanData <- list(
    n_i         = nrow(armLevelDatasetRct), 
    r           = armLevelDatasetRct$r,
    n           = armLevelDatasetRct$n,
    E           = armLevelDatasetRct$E,
    trt         = armLevelDatasetRct$newT,
    study       = armLevelDatasetRct$newStudyId,
    prior_sd_mu = 100,
    prior_sd_d  = 100,
    n_t         = max(armLevelDatasetRct$newT),
    dNrs        = prior_dNrs,
    sd_dNrs     = prior_sd_dNrs,
    prior_sd_sigma = 0.5
  )
  
  modelDir  <- paste0(workDir_, "bin/stan/", "nmaRePoissonMpStage2/")
  modelFile <- paste0(modelDir, "nmaRePoissonMpStage2.stan")
  
  stanOutput <- stan(file          = modelFile,    # Stan program
                     data          = stanData,     # named list of data
                     chains        = 4,            # number of Markov chains
                     warmup        = nBurnin,      # number of warmup iterations per chain
                     iter          = nIterations,  # total number of iterations per chain
                     refresh       = 0,            # no progress shown
                     open_progress = F             # to disable RStudio viewer
  )
  
  # To match model parameter estimates with study/treatment names.
  stanList <- list(stanOutput     = stanOutput, 
                   dataset        = armLevelDataset, 
                   treatmentNames = treatmentNames,
                   refTreatment   = refTreatmentName,
                   treatmentIndex = treatmentIndexRct)
  
  saveRDS(stanList, paste0(workDir_, "results/stan/", resultsFilename))
}


