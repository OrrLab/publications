outputPath <- taskParams[['taskPath']]
pvalueCutoff <- taskParams[['pvalueCutoff']]
lfCutoff <- taskParams[['lfCutoff']]

inputFile <- file.path(taskParams[['taskPathS']]['analyzeDE'], "fitB.RData")

## Getting data:
variableName <- load(inputFile)
fitB <- get(variableName)

## Plot:
log_info("I was supposed to create a plot for DE genes with p-value<", pvalueCutoff, " and |lfc|>", lfCutoff)
log_info("I am not going to do it, because this is just an example.")
