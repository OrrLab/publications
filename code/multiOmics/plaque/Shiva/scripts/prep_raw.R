##Shiva wrote this script to prepare the raw multiomics plaque datasets.
## This script created after Victoria asked me to run all the normalization
## analysis.
##2026-06-18

## Timing:
starTime <- Sys.time()
print("The plaque preparation started at:")
print(starTime)

dataSavePath <- file.path(exCon$datasetPath, "mae")
dir.create(dataSavePath, recursive=TRUE, showWarnings=FALSE)
rawFile <- file.path(exCon$datasetPath, taskParams$rawFile)

log_info("Reading raw multiomics file: ", rawFile)
sheetNames <- excel_sheets(rawFile)
log_info("Sheets found: ", paste(sheetNames, collapse=", "))

## Read and clean all sheets
sheets <- list()
for(sheet in sheetNames){
    df <- read_excel(rawFile, sheet=sheet, col_names=TRUE)
    colnames(df) <- cleaNamesGeomx(colnames(df))
    sheets[[sheet]] <- data.frame(df, check.names=FALSE)
}

## Remove all-NA rows from SegmentProperties (rows where ScanLabel/ROILabel/SegmentLabel
## are all NA produce duplicate "NA_NA_NA" sample IDs which crash rownames assignment)
segProps <- sheets[["SegmentProperties"]]
naRows <- is.na(segProps[["ScanLabel"]]) | is.na(segProps[["ROILabel"]]) | is.na(segProps[["SegmentLabel"]])
nRemoved <- sum(naRows)
if(nRemoved > 0){
    log_info("Removing ", nRemoved, " all-NA rows from SegmentProperties")
    segProps <- segProps[!naRows, , drop=FALSE]
    sheets[["SegmentProperties"]] <- segProps
}

## Derive Group column from indicator columns (HC_1/HC_2/HC_3 = Control, HP_1/HP_2/HP_3 = Plaque)
groupCols <- c("HP_1", "HP_2", "HP_3", "HC_1", "HC_2", "HC_3")
present <- intersect(groupCols, colnames(sheets[["SegmentProperties"]]))
log_info("Group indicator columns found: ", paste(present, collapse=", "))
segDf <- sheets[["SegmentProperties"]]
segDf$Group <- apply(segDf[, present, drop=FALSE], 1, function(row) {
    hit <- present[as.logical(row) %in% TRUE]
    if(length(hit) == 1L) hit else NA_character_
})
nUnresolved <- sum(is.na(segDf$Group))
if(nUnresolved > 0)
    log_warn(nUnresolved, " rows had no TRUE group indicator — Group set to NA")
log_info("Group distribution: ",
         paste(names(table(segDf$Group)), table(segDf$Group), sep="=", collapse=", "))

## Derive RingDepth from Group: encodes spatial ring level regardless of HC/HP
ringDepthMap <- c(HC_1="Center", HP_1="Center",
                  HC_2="Ring1",  HP_2="Ring1",
                  HC_3="Ring2",  HP_3="Ring2")
segDf$RingDepth <- ringDepthMap[segDf$Group]
log_info("RingDepth distribution: ",
         paste(names(table(segDf$RingDepth)), table(segDf$RingDepth), sep="=", collapse=", "))

## Derive BrainRegion column from PMC and VC indicator columns
regionCols <- c("PMC", "VC")
presentRegion <- intersect(regionCols, colnames(segDf))
log_info("BrainRegion indicator columns found: ", paste(presentRegion, collapse=", "))
segDf$BrainRegion <- apply(segDf[, presentRegion, drop=FALSE], 1, function(row) {
    hit <- presentRegion[as.logical(row) %in% TRUE]
    if(length(hit) == 1L) hit else NA_character_
})
nUnresolvedRegion <- sum(is.na(segDf$BrainRegion))
if(nUnresolvedRegion > 0)
    log_warn(nUnresolvedRegion, " rows had no TRUE BrainRegion indicator — BrainRegion set to NA")
log_info("BrainRegion distribution: ",
         paste(names(table(segDf$BrainRegion)), table(segDf$BrainRegion), sep="=", collapse=", "))
## Derive DiseaseCondition from indicator columns (NDC/ALS/AD/DLB)
diseaseCols <- c("NDC", "ALS", "AD", "DLB")
presentDisease <- intersect(diseaseCols, colnames(segDf))
log_info("DiseaseCondition indicator columns found: ", paste(presentDisease, collapse=", "))
segDf[["DiseaseCondition"]] <- apply(segDf[, presentDisease, drop=FALSE], 1, function(row) {
    hit <- presentDisease[as.logical(row) %in% TRUE]
    if(length(hit) == 1L) hit else NA_character_
})
nUnresolvedDisease <- sum(is.na(segDf[["DiseaseCondition"]]))
if(nUnresolvedDisease > 0)
    log_warn(nUnresolvedDisease, " rows had no TRUE DiseaseCondition indicator — DiseaseCondition set to NA")
log_info("DiseaseCondition distribution: ",
         paste(names(table(segDf[["DiseaseCondition"]])),
               table(segDf[["DiseaseCondition"]]), sep="=", collapse=", "))

## Explicit override: 7704_AD_w_NP_Gx2 has no TRUE indicator among NDC/ALS/AD/DLB
## (this is the AD case's Gx2 scan; the indicator columns simply weren't
## populated for it in the cleaned file) — assign AD directly.
gxOverrideScan <- "7704_AD_w_NP_Gx2"
gxRows <- is.na(segDf[["DiseaseCondition"]]) & segDf[["ScanLabel"]] == gxOverrideScan
nGxOverride <- sum(gxRows, na.rm=TRUE)
if(nGxOverride > 0){
    segDf[["DiseaseCondition"]][gxRows] <- "AD"
    log_info("DiseaseCondition override: ", nGxOverride, " row(s) with ScanLabel '",
             gxOverrideScan, "' had no TRUE indicator — assigned AD")
}
log_info("DiseaseCondition distribution (post-override): ",
         paste(names(table(segDf[["DiseaseCondition"]])),
               table(segDf[["DiseaseCondition"]]), sep="=", collapse=", "))

## Derive AT8Status from AT8_pos/AT8_neg indicator columns
at8Map <- c(AT8_pos="AT8Pos", AT8_neg="AT8Neg")
presentAt8 <- intersect(names(at8Map), colnames(segDf))
if(length(presentAt8) > 0){
    segDf[["AT8Status"]] <- apply(segDf[, presentAt8, drop=FALSE], 1, function(row) {
        hit <- presentAt8[as.logical(row) %in% TRUE]
        if(length(hit) == 1L) at8Map[[hit]] else NA_character_
    })
    log_info("AT8Status distribution: ",
             paste(names(table(segDf[["AT8Status"]])),
                   table(segDf[["AT8Status"]]), sep="=", collapse=", "))
} else {
    log_warn("AT8+/AT8- columns not found — AT8Status not derived")
}

## Remove ROIs flagged TRUE in any of taskParams$excludeIfTrue indicator
## columns (e.g. HVSCL_1/2/3, HLEWYB_1/2/3). Drops the matching rows from
## SegmentProperties and the matching sample columns from BioProbeCountMatrix
## so the two stay aligned for buildGeoMxSE.
excludeIfTrue <- taskParams[["excludeIfTrue"]]
if(!is.null(excludeIfTrue) && length(excludeIfTrue) > 0){
    presentExclCols <- intersect(excludeIfTrue, colnames(segDf))
    missingExclCols <- setdiff(excludeIfTrue, colnames(segDf))
    if(length(missingExclCols) > 0)
        log_warn("excludeIfTrue columns not found in SegmentProperties: ",
                 paste(missingExclCols, collapse=", "))
    if(length(presentExclCols) > 0){
        exclFlag <- apply(segDf[, presentExclCols, drop=FALSE], 1,
                          function(row) any(as.logical(row) %in% TRUE))
        nExcl <- sum(exclFlag, na.rm=TRUE)
        log_info("excludeIfTrue: removing ", nExcl, " ROIs with TRUE in any of: ",
                 paste(presentExclCols, collapse=", "))
        excludedSamples <- cleaNamesGeomx(paste(segDf[["ScanLabel"]][exclFlag],
                                                 segDf[["ROILabel"]][exclFlag],
                                                 segDf[["SegmentLabel"]][exclFlag],
                                                 sep="_"))
        segDf <- segDf[!exclFlag, , drop=FALSE]
        bioMat0 <- sheets[["BioProbeCountMatrix"]]
        keepCols <- setdiff(colnames(bioMat0), excludedSamples)
        sheets[["BioProbeCountMatrix"]] <- bioMat0[, keepCols, drop=FALSE]
    }
}

## Remove specific ROIs by exact ScanLabel + ROILabel match (e.g. case
## 7703-A9, ROIs 004/005/014 — all segments; or one ROI's Center segment
## only, e.g. 7704_E27 ROI 006 Center). Each entry in taskParams$excludeRois
## is an AND-group over ScanLabel/ROILabel/SegmentLabel (all optional, %in%
## matched); multiple entries are OR'd. Drops matching rows from
## SegmentProperties and the matching sample columns from BioProbeCountMatrix.
excludeRois <- taskParams[["excludeRois"]]
if(!is.null(excludeRois) && length(excludeRois) > 0){
    roiExclFlag <- rep(FALSE, nrow(segDf))
    for(group in excludeRois){
        groupFlag <- rep(TRUE, nrow(segDf))
        if(!is.null(group[["ScanLabel"]]))
            groupFlag <- groupFlag & (segDf[["ScanLabel"]] %in% group[["ScanLabel"]])
        if(!is.null(group[["ROILabel"]]))
            groupFlag <- groupFlag & (segDf[["ROILabel"]] %in% group[["ROILabel"]])
        if(!is.null(group[["SegmentLabel"]]))
            groupFlag <- groupFlag & (segDf[["SegmentLabel"]] %in% group[["SegmentLabel"]])
        roiExclFlag <- roiExclFlag | groupFlag
    }
    nRoiExcl <- sum(roiExclFlag, na.rm=TRUE)
    log_info("excludeRois: removing ", nRoiExcl,
             " ROI-segment row(s) matching configured ScanLabel/ROILabel/SegmentLabel filters")
    excludedRoiSamples <- cleaNamesGeomx(paste(segDf[["ScanLabel"]][roiExclFlag],
                                               segDf[["ROILabel"]][roiExclFlag],
                                               segDf[["SegmentLabel"]][roiExclFlag],
                                               sep="_"))
    segDf <- segDf[!roiExclFlag, , drop=FALSE]
    bioMat0 <- sheets[["BioProbeCountMatrix"]]
    keepCols <- setdiff(colnames(bioMat0), excludedRoiSamples)
    sheets[["BioProbeCountMatrix"]] <- bioMat0[, keepCols, drop=FALSE]
}
sheets[["SegmentProperties"]] <- segDf

## Split BioProbeCountMatrix into protein (DPROT) and RNA rows
bioMat <- sheets[["BioProbeCountMatrix"]]
isDprot <- grepl("^DPROT", bioMat[["ProbeName"]])
log_info("Protein (DPROT) rows: ", sum(isDprot))
log_info("RNA rows: ", sum(!isDprot))

prSheet <- bioMat[isDprot, , drop=FALSE]
rnaSheet <- bioMat[!isDprot, , drop=FALSE]

## Feature annotation columns present in BioProbeCountMatrix (non-count cols)
featAnnotCols <- c("ProbeName", "ProbeDisplayName", "HUGOSymbol",
                   "Accessions", "GenomeBuild", "GenomicPosition",
                   "AnalyteType", "CodeClass", "ProbePool", "TargetGroup", "GeneID")

## Optionally collapse duplicate protein TargetNames down to their
## highest-total-count probe (e.g. the raw file has two "STING" DPROT
## probes with very different counts — one is a low-count duplicate we
## don't want counted as a second feature). Controlled by
## taskParams$dropLowCountDuplicateProteins.
if(isTRUE(taskParams[["dropLowCountDuplicateProteins"]])){
    dupTargets <- unique(prSheet[["TargetName"]][duplicated(prSheet[["TargetName"]])])
    if(length(dupTargets) > 0){
        countCols <- setdiff(colnames(prSheet), c(featAnnotCols, "TargetName"))
        totalCounts <- rowSums(sapply(prSheet[, countCols, drop=FALSE], as.numeric))
        dropIdx <- integer(0)
        for(tgt in dupTargets){
            idxTgt <- which(prSheet[["TargetName"]] == tgt)
            keepIdx <- idxTgt[which.max(totalCounts[idxTgt])]
            dropIdxTgt <- setdiff(idxTgt, keepIdx)
            dropIdx <- c(dropIdx, dropIdxTgt)
            log_info("dropLowCountDuplicateProteins: target '", tgt, "' has ",
                     length(idxTgt), " duplicate probes — keeping highest-count probe (total=",
                     totalCounts[keepIdx], "), dropping ", length(dropIdxTgt),
                     " lower-count probe(s) (total=",
                     paste(totalCounts[dropIdxTgt], collapse=", "), ")")
        }
        prSheet <- prSheet[-dropIdx, , drop=FALSE]
    } else {
        log_info("dropLowCountDuplicateProteins: no duplicate protein TargetNames found")
    }
}

## Build sheetLists compatible with buildGeoMxSE
prSheetList <- list(BioProbeCountMatrix = prSheet,
    SegmentProperties= sheets[["SegmentProperties"]])
rnaSheetList <- list(BioProbeCountMatrix = rnaSheet,
    SegmentProperties= sheets[["SegmentProperties"]])

extractRowData <- function(sheet){
    ## Keep only annotation cols that actually exist; index on TargetName
    presentCols <- intersect(featAnnotCols, colnames(sheet))
    rd <- sheet[, c("TargetName", presentCols), drop=FALSE]
    rd <- rd[!duplicated(rd[["TargetName"]]), ]
    rownames(rd) <- make.unique(rd[["TargetName"]])
    rd
}
prRowData  <- extractRowData(prSheet)
rnaRowData <- extractRowData(rnaSheet)

## Build SE objects
prSe <- buildGeoMxSE(sheetList=prSheetList, modality="Protein",
                     savePath=dataSavePath, saveFile="protein_se.rds")
rnaSe <- buildGeoMxSE(sheetList=rnaSheetList, modality="RNA",
                      savePath=dataSavePath, saveFile="rna_se.rds")

## Attach rowData: align annotation to the SE's (possibly filtered/reordered) rownames
attachRowData <- function(se, rd){
    common <- intersect(rownames(se), rownames(rd))
    rowData(se)[common, colnames(rd)] <- rd[common, ]
    se
}
prSe  <- attachRowData(prSe,  prRowData)
rnaSe <- attachRowData(rnaSe, rnaRowData)
log_info("rowData attached — Protein: ", ncol(rowData(prSe)), " cols | RNA: ",
         ncol(rowData(rnaSe)), " cols")

## Build MAE
mae <- buildGeoMxMAE(proteinSe=prSe, rnaSe=rnaSe,
                     savePath=dataSavePath, saveFile="mae.rds")

log_info("MAE saved to: ", file.path(dataSavePath, "mae.rds"))
print("The plaque preparation took:")
print(Sys.time()-starTime)
beep(sound=2)
