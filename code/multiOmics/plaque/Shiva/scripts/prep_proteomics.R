## Shiva wrote this script to clean and prepare the plaque proteomics data.
##2026-03-12

## Timing:
starTime <- Sys.time()
print("The data preparation started at:")
print(starTime)

log_info("Preparing GeoMx protein data from: ", taskParams$excelFile)


##Reading sheet names:
geomxExcelFile <- file.path(exCon$datasetPath, taskParams$excelFile)
sheetNames <- excel_sheets(geomxExcelFile)
if(!is.null(taskParams$sheetName)){
    sheetNames <- taskParams$sheetName
}


##Reading and combining into a list:
sheets <- list()
for(sheet in sheetNames){
    df <- read_excel(geomxExcelFile, sheet=sheet,
                                  col_names=TRUE)
    colnames(df) <- cleaNamesGeomx(colnames(df))
    sheets[[sheet]] <- data.frame(df)
}
metaCols <- c("Sample_Name", "Slide_Name", "ROI", "Segment",
              "Disease_Condition", "Brain_Region", "Group")
mat <- sheets[[names(sheets)]]
targets <- mat[, metaCols]
rownames(targets) <- paste0(targets[, "Slide_Name"], "_",
                            targets[, "ROI"], "_",
                            targets[, "Segment"])

targets$Condition <- NA
targets$Condition[targets$Group == "Plaque" &
                 targets$Segment == "Center"] <- "HP1"
targets$Condition[targets$Group == "Control" &
                 targets$Segment == "Center"] <- "HC1"
targets$Condition[targets$Group == "Plaque" &
                 targets$Segment == "ring1"] <- "HP2"
targets$Condition[targets$Group == "Control" &
                 targets$Segment == "ring1"] <- "HC2"
targets$Condition[targets$Group == "Plaque" &
                 targets$Segment == "ring2"] <- "HP3"
targets$Condition[targets$Group == "Control" &
                 targets$Segment == "ring2"] <- "HC3"


prExp <- mat[, -which(names(mat) %in% metaCols)]
rownames(prExp) <- rownames(targets)
targets[, "Slide_Name"] <- cleaNamesGeomx(targets[, "Slide_Name"])

hkPr <- taskParams[["hkProteins"]]
igg <- colnames(prExp)[grep("IgG", colnames(prExp))]
png(file.path(experimentPath, tasks, "IgG.png"), width=4*480, height=4*480,
    res=200)
boxplot(log10(prExp[, igg] + 1))
dev.off()

##Pairwise correlations between IgG controls across ROIs
iggDat <- log10(prExp[, igg] + 0.01)
corMat <- cor(iggDat, method="spearman")
print(round(corMat, 3))

png(file.path(experimentPath, tasks, "IgG_pairwise.png"), width=4*480,
    height=4*480,
    res=200)
pairs(iggDat, main="IgG pairwise concordance (log10)")
dev.off()
graphics.off()

browser()
##Ms_IgG2b, Rb_IgG, and Rt_IgG2a selected for background control
bgCtl <- c("Ms_IgG2b", "Rb_IgG", "Rt_IgG2a")
##calculate per-ROI geometric mean of IgG controls
igGeomean <- apply(prExp[, bgCtl], 1, function(x) exp(mean(log(x))))
##^ geometric mean fro ROIS


##Flag proteins where signal < IgG background in >20% of ROIs
proteinCols <- setdiff(colnames(prExp), c(igg, hkPr))
##signal-to-background ratio style matrix. For each ROI, protein_value / IgG_background
snrMat <- sweep(prExp[, proteinCols, drop = FALSE], 1, igGeomean, "/")
##example custom filter: keep proteins with SBR > 1 in at least 80% of ROIs
passFilter <- colMeans(snrMat > 1, na.rm = TRUE) >= 0.8

keptPr <- names(passFilter)[passFilter]
removedPr <- names(passFilter)[!passFilter]
log_info("There are ", length(removedPr),
         " proteins that did not have at least 80% of their ROI above background")

targets <- targets %>%
  rename(slidename=Slide_Name,
    ##ROI stays the same
    ##Segment stays the same
    Disease=Disease_Condition,  ## or keep as-is if you need the full string
    TissueType=Brain_Region)

##browser()
expData <- t(prExp[, proteinCols])
logExp <- log10(expData+taskParams$logOffset)
log_info("The cleaned data has dim of (protein*ROI):")
print(dim(expData))

savePath <- file.path(exCon$datasetPath, "proteomics")
dir.create(savePath, recursive=TRUE, showWarnings=FALSE)
save(expData, file=file.path(savePath, "expData.RData"))
save(logExp, file=file.path(savePath, "logExp.RData"))
save(targets, file=file.path(savePath, "targets.RData"))
log_info("The prepared data is saved at: ", savePath)


print("The preparing analysis took:")
print(Sys.time()-starTime)
beep(sound=2)
