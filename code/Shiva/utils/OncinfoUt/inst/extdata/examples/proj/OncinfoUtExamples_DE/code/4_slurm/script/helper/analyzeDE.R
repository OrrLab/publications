## Habil wrote this script to do DE analysis.
## 2022-10-25.
##
## Mohsen adapted it for this example, 2024-08-01.

commArgs <- commandArgs(trailingOnly=TRUE)
experimentsDir <- commArgs[1]
experiment <- commArgs[2]

config <- loadExperimentConfig(experiment, experimentsDir=experimentsDir)
taskParams <- getTaskParams(config, task="analyzeDE")

outputPath <- taskParams[['taskPath']]
designExpression <- taskParams[['designExpression']]
inputFile <- taskParams[['inputFile']]

log_info("DE started.")
tic("DE took:")

## Getting data:
variableName <- load(inputFile)
se <- get(variableName)
Data <- assay(se, 1)
colDataDF <- colData(se)

## Design matrix
design1 <- model.matrix(as.formula(designExpression), data=colDataDF)

## Fitting:
fit <- lmFit(Data, design1)
fitB <- eBayes(fit)

log_info("DE results are saved at: ", outputPath)

## Save:
save(fitB, file=file.path(outputPath, "fitB.RData"))

toc()
