
# Background ####

# In this script, we call R functions to implement the Stan models for incorporating external data into a network meta-analysis (NMA) via different prior-based methods: (i) informative prior, (ii) informative prior with variance inflation, (iii) power prior, (iv) commensurate prior, (v) mixture prior.

# We apply each model to each of the following NMA data sets:

# Binomial data - Siontis et al - Percutaneous coronary interventional strategies for treatment of in-stent restenosis.
# Siontis GC, Stefanini GG, Mavridis D, Siontis KC, Alfonso F, Pérez-Vizcayno MJ, Byrne RA, Kastrati A, Meier B, Salanti G, Jüni P. Percutaneous coronary interventional strategies for treatment of in-stent restenosis: a network meta-analysis. The Lancet. 2015 Aug 15;386(9994):655-64.

# Poisson data - Jenkins et al - Relapsing remitting multiple sclerosis.
# Jenkins DA, Hussein H, Martina R, Dequen-O’Byrne P, Abrams KR, Bujkiewicz S. Methods for the inclusion of real-world evidence in network meta-analysis. BMC medical research methodology. 2021 Dec;21:1-9.

# Normal data - Hussein et al - Glucose-lowering treatments for type 2 diabetes.
# Hussein H, Abrams KR, Gray LJ, Anwer S, Dias S, Bujkiewicz S. Hierarchical network meta-analysis models for synthesis of evidence from randomised and non-randomised studies. BMC Medical Research Methodology. 2023 Apr 22;23(1):97.


# Read-in NMA data sets ####

# The directory for this project, will need to be changed if run on another machine, all subsequent file paths are relative to this directory.
workDir <- "Z:/My Documents/JSINGH/nihrDseFellowship2023/methodsReviewManuscript/priorMethodsReview2024/"

ebProcessed <- readRDS(paste0(workDir, "results/efthimiou2017BinomialData.rds"))
jpProcessed <- readRDS(paste0(workDir, "results/jenkins2021PoissonData.rds"))
hnProcessed <- readRDS(paste0(workDir, "results/hussein2023NormalData24weeks.rds"))

# This study contains zero events and is removed to allow the NMA model to be applied.
studyIndex          <- ebProcessed$dataset$studyName == "Schukro ## Study excluded"
ebProcessed$dataset <- ebProcessed$dataset[!studyIndex, ]


# Stan set-up ####

# To use 'stan' function to apply models via Stan
library(rstan)

# To avoid recompiling the same Stan model.
rstan_options(auto_write = TRUE)

# For efficient parallel processing.
options(mc.cores = max(parallel::detectCores() - 1, 1))

source(paste0("C:/Users/js929/Documents/priorMethodsReview2024/", "src/", "02defineStanModelsRandomEffects.R"))
source(paste0("C:/Users/js929/Documents/priorMethodsReview2024/", "src/", "03defineModelFunctionsRandomEffects.R"))

nIterations_ <- 2000
nBurnin_     <- 1000

# Apply NMA models to Normal data set - Hussein et al ####

applyNmaReNormal(
  dataset         = subset(hnProcessed$dataset, rct),
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormal", "_", "hussein2023NormalData24weeksRct.rds"),
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)

applyNmaReNormal(
  dataset         = subset(hnProcessed$dataset, !rct),
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormal", "_", "hussein2023NormalData24weeksNonRct.rds"),
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)

applyNmaReNormal(
  dataset         = hnProcessed$dataset,
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormal", "Np", "_", "hussein2023NormalData24weeks.rds"),
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)

applyNmaReNormalIp2Stage(
  dataset         = hnProcessed$dataset,
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormalIp2Stage", "_", "hussein2023NormalData24weeks.rds"),
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)

applyNmaReNormalIpVi2Stage(
  dataset         = hnProcessed$dataset,
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormalIpVi2Stage", "_", "hussein2023NormalData24weeks.rds"),
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)

applyNmaReNormalPp(
  dataset         = hnProcessed$dataset,
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormalPp", sub("\\.", "_", paste0(0.5)), "_", "hussein2023NormalData24weeks.rds"),
  powerParameter  = power,
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)

applyNmaReNormalCp(
  dataset         = hnProcessed$dataset,
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormalCp", "_", "hussein2023NormalData24weeks.rds"),
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)

applyNmaReNormalMp2Stage(
  dataset         = hnProcessed$dataset,
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormalMp2Stage", "_", "hussein2023NormalData24weeks.rds"),
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)

applyNmaReNormalCp2Stage(
  dataset         = hnProcessed$dataset,
  treatmentNames  = hnProcessed$treatmentNames,
  resultsFilename = paste0("nmaReNormalCp2Stage", "_", "hussein2023NormalData24weeks.rds"),
  refTreatment_   = match("Exenatide BID", hnProcessed$treatmentNames)
)


# Apply NMA models to Binomial data set - Efthimiou et al ####

applyNmaReBinomial(
  dataset         = subset(ebProcessed$dataset, rct),
  treatmentNames  = ebProcessed$treatmentNames,
  resultsFilename = paste0("nmaReBinomial", "_", "efthimiou2017BinomialDataRct.rds"),
  refTreatment_   = match("Balloon-angioplasty", ebProcessed$treatmentNames)
)

applyNmaReBinomial(
  dataset         = subset(ebProcessed$dataset, !rct),
  treatmentNames  = ebProcessed$treatmentNames,
  resultsFilename = paste0("nmaReBinomial", "_", "efthimiou2017BinomialDataNonRct.rds"),
  refTreatment_   = match("Balloon-angioplasty", ebProcessed$treatmentNames)
)

applyNmaReBinomial(
  dataset         = ebProcessed$dataset,
  treatmentNames  = ebProcessed$treatmentNames,
  resultsFilename = paste0("nmaReBinomial", "Np", "_", "efthimiou2017BinomialData.rds"),
  refTreatment_   = match("Balloon-angioplasty", ebProcessed$treatmentNames)
)

applyNmaReBinomialIp2Stage(
  dataset         = ebProcessed$dataset,
  treatmentNames  = ebProcessed$treatmentNames,
  resultsFilename = paste0("nmaReBinomialIp2Stage", "_", "efthimiou2017BinomialData.rds"),
  refTreatment_   = match("Balloon-angioplasty", ebProcessed$treatmentNames)
)

applyNmaReBinomialIpVi2Stage(
  dataset         = ebProcessed$dataset,
  treatmentNames  = ebProcessed$treatmentNames,
  resultsFilename = paste0("nmaReBinomialIpVi2Stage", "_", "efthimiou2017BinomialData.rds"),
  refTreatment_   = match("Balloon-angioplasty", ebProcessed$treatmentNames)
)

applyNmaReBinomialPp(
  dataset         = ebProcessed$dataset,
  treatmentNames  = ebProcessed$treatmentNames,
  resultsFilename = paste0("nmaReBinomialPp", sub("\\.", "_", paste0(0.5)), "_", "efthimiou2017BinomialData.rds"),
  powerParameter  = power,
  refTreatment_   = match("Balloon-angioplasty", ebProcessed$treatmentNames)
)

applyNmaReBinomialCp(
  dataset         = ebProcessed$dataset,
  treatmentNames  = ebProcessed$treatmentNames,
  resultsFilename = paste0("nmaReBinomialCp", "_", "efthimiou2017BinomialData.rds"),
  refTreatment_   = match("Balloon-angioplasty", ebProcessed$treatmentNames)
)

applyNmaReBinomialMp2Stage(
  dataset         = ebProcessed$dataset,
  treatmentNames  = ebProcessed$treatmentNames,
  resultsFilename = paste0("nmaReBinomialMp2Stage", "_", "efthimiou2017BinomialData.rds"),
  refTreatment_   = match("Balloon-angioplasty", ebProcessed$treatmentNames)
)


# Apply NMA models to Poisson data set - Jenkins et al ####

applyNmaRePoisson(
  dataset         = subset(jpProcessed$dataset, rct & studyName != "Freedoms (2010)"),
  treatmentNames  = jpProcessed$treatmentNames,
  resultsFilename = paste0("nmaRePoisson", "_", "jenkins2021PoissonDataRct.rds"),
  refTreatment_   = match("Placebo", jpProcessed$treatmentNames)
)

applyNmaRePoisson(
  dataset         = subset(jpProcessed$dataset, !rct),
  treatmentNames  = jpProcessed$treatmentNames,
  resultsFilename = paste0("nmaRePoisson", "_", "jenkins2021PoissonDataNonRct.rds"),
  refTreatment_   = match("Placebo", jpProcessed$treatmentNames)
)

applyNmaRePoisson(
  dataset         = jpProcessed$dataset,
  treatmentNames  = jpProcessed$treatmentNames,
  resultsFilename = paste0("nmaRePoisson", "Np", "_", "jenkins2021PoissonData.rds"),
  refTreatment_   = match("Placebo", jpProcessed$treatmentNames)
)

applyNmaRePoissonIp2Stage(
  dataset         = jpProcessed$dataset,
  treatmentNames  = jpProcessed$treatmentNames,
  resultsFilename = paste0("nmaRePoissonIp2Stage", "_", "jenkins2021PoissonData.rds"),
  refTreatment_   = match("Placebo", jpProcessed$treatmentNames)
)

applyNmaRePoissonIpVi2Stage(
  dataset         = jpProcessed$dataset,
  treatmentNames  = jpProcessed$treatmentNames,
  resultsFilename = paste0("nmaRePoissonIpVi2Stage", "_", "jenkins2021PoissonData.rds"),
  refTreatment_   = match("Placebo", jpProcessed$treatmentNames)
)

applyNmaRePoissonPp(
  dataset         = jpProcessed$dataset,
  treatmentNames  = jpProcessed$treatmentNames,
  resultsFilename = paste0("nmaRePoissonPp", sub("\\.", "_", paste0(0.5)), "_", "jenkins2021PoissonData.rds"),
  powerParameter  = power,
  refTreatment_   = match("Placebo", jpProcessed$treatmentNames)
)

applyNmaRePoissonCp(
  dataset         = jpProcessed$dataset,
  treatmentNames  = jpProcessed$treatmentNames,
  resultsFilename = paste0("nmaRePoissonCp", "_", "jenkins2021PoissonData.rds"),
  refTreatment_   = match("Placebo", jpProcessed$treatmentNames)
)

applyNmaRePoissonMp2Stage(
  dataset         = jpProcessed$dataset,
  treatmentNames  = jpProcessed$treatmentNames,
  resultsFilename = paste0("nmaRePoissonMp2Stage", "_", "jenkins2021PoissonData.rds"),
  refTreatment_   = match("Placebo", jpProcessed$treatmentNames)
)

