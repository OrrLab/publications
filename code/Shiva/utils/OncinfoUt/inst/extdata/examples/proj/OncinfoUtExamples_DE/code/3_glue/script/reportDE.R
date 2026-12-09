inputFile <- taskParams[['inputFile']]
outputFile <- taskParams[['outputFile']]
pvalueCutoff <- taskParams[['pvalueCutoff']]
lfCutoff <- taskParams[['lfCutoff']]

## Getting data:
variableName <- load(inputFile)
fitB <- get(variableName)

## Report:
top1 <- topTable(fitB, number=Inf, p.value=pvalueCutoff, lfc=lfCutoff)
log_info("I found ", nrow(top1), " DE genes with p-value<", pvalueCutoff, " and |lfc|>", lfCutoff)

## Save:
write.csv(top1, file=outputFile)
