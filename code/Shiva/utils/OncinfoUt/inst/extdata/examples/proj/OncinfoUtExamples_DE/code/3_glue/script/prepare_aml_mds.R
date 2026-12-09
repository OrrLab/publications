outputType <- taskParams[['outputType']]
outputPath <- taskParams[['datasetPath']]
outputFileName <- taskParams[['outputFileName']]

print(outputType)

result <- list()

## Loading data from the Pigengene package
data(aml)
data(mds)

## Getting the gene names:
genes <- colnames(aml)
genesMds <- colnames(mds)
## Quality check (QC):
if(any(genes != genesMds))
    stop("AML and MDS genes are not the same!")

## Some info on data
log_info(length(genes), " genes with ", nrow(aml), " AML and ", nrow(mds), " MDS cases.")

mat1 <- rbind(aml, mds)

if(!is.null(outputType)){
    ids <- gsub(genes, pattern="_at", replacement="") ## Get rid of "_at"
    symbols1 <- gene.mapping(ids=ids, inputType="ENTREZID", outputType=outputType, verbose=10)[,"output2"]
    colnames(mat1) <- symbols1
}

colData <- data.frame(label=c(rep("AML", nrow(aml)), rep("MDS", nrow(mds))),
                      row.names=rownames(mat1))
rowData <- data.frame(gene=genes, row.names=colnames(mat1))
se <- SummarizedExperiment(assays=list(main=t(mat1)), rowData=rowData, colData=colData)

dir.create(outputPath, recursive=TRUE, showWarnings=FALSE)
save(se, file=file.path(outputPath, outputFileName))
