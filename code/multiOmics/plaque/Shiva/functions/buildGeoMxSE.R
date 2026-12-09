#' Shiva wrote this function to build a SummarizedExperiment object from
#' a GeoMx workbook already read into R.
#' The function extracts expression values, feature metadata, and sample
#' metadata from the workbook sheets and stores them in a standardized
#' SummarizedExperiment structure.
#' This script is written based on the GeoMx AGBT project for RNA and
#' protein data.
#' 2026-03-23
#'
#' @param sheetList a named list of dataframes corresponding to sheets
#' from a GeoMx workbook. It should contain at least TargetCountMatrix,
#' SegmentProperties, and TargetProperties.
#' @param modality character. Type of assay being built. Options are
#' "Protein" or "RNA".
#' @param removeDup optional named list of dataframes used for duplicate
#' target filtering. If provided, targets are filtered based on the
#' TargetProperties sheet in this object.
#' @param assayName character. Name to assign to the assay inside the
#' SummarizedExperiment object, for example "counts".
#' @param savePath optional character. Path where the object should be
#' saved as an RDS file.
#' @param saveFile optional character. File name used when saving the
#' SummarizedExperiment object.
#'
#' @return a SummarizedExperiment object containing the assay matrix,
#' rowData, colData, and metadata for one GeoMx modality.
#'
#' @export
#'
#' 

buildGeoMxSE <- function(sheetList, modality=c("Protein", "RNA"),
                         assayName="counts",
                         removeDup=NULL, brainRegions=NULL,
                         savePath=NULL, saveFile=NULL) {
    modality <- match.arg(modality)
##browser()
    ##Count matrix
    if ("TargetCountMatrix" %in% names(sheetList)){
        bioMat <- sheetList[["TargetCountMatrix"]]
    }
    if ("BioProbeCountMatrix" %in% names(sheetList)){
        bioMat <- sheetList[["BioProbeCountMatrix"]]
    }
    rownames(bioMat) <- make.unique(bioMat[, "TargetName"])
    bioMat$TargetName <- NULL
    bioMat <- as.matrix(bioMat)
    storage.mode(bioMat) <- "numeric"
    log_info("[{modality}] Initial assay dimensions: {nrow(bioMat)} features x {ncol(bioMat)} samples")
    ##browser()
    if(!is.null(removeDup)){
        filteredNames <- removeDup[["TargetProperties"]][, "TargetName"]
        int1 <- intersect(rownames(bioMat), filteredNames)
        IgG <- rownames(bioMat)[grep("IgG", rownames(bioMat))]
        intFilt <- c(int1, IgG)
        log_info("[{modality}] Keeping {length(intFilt)} features after duplicate filtering")
        bioMat <- bioMat[intFilt,]
        print(dim(bioMat))
    }



    ##Segment metadata (colData)
    metaDat <- sheetList[["SegmentProperties"]]
    metaDat$CognitiveStatus <- ifelse(grepl("nodem|oldctrl", metaDat$SlideName,
    ignore.case=TRUE), "NoDementia",
        ifelse(grepl("AD|demen", metaDat$SlideName, ignore.case=TRUE),
               "Dementia",
         ifelse(grepl("ALS", metaDat$SlideName, ignore.case=TRUE),
                "ALS",
         ifelse(grepl("youngctrl", metaDat$SlideName, ignore.case=TRUE),
                "YoungCtl",
         ifelse(grepl("MA19|MA23", metaDat$SlideName, ignore.case=TRUE),
                "PSP", "Unknown")))))
    metaDat <- metaDat %>%
        mutate(Samples=paste(ScanLabel, ROILabel, SegmentLabel, sep="_"))
    metaDat$Samples <- cleaNamesGeomx(metaDat$Samples)
    rownames(metaDat) <- metaDat$Samples
    if("DNU" %in% colnames(metaDat)){
        log_info("Removing ROIs in DNU column...")
        dnuFlag <- tolower(metaDat[, "DNU"]) %in% c("true", "1", "yes")
        metaDat <- metaDat[!dnuFlag, , drop=FALSE]
        keepAOIs <- rownames(metaDat)
        ## Subset bioMat columns
        bioMat <- bioMat[, keepAOIs, drop=FALSE]
        print(dim(bioMat))
        }

    if("Size" %in% colnames(metaDat)){
        emptySize <- is.na(metaDat[, "Size"]) | trimws(as.character(metaDat[, "Size"])) == ""
        nRemoved <- sum(emptySize)
        if(nRemoved > 0){
            log_info("[{modality}] Removing {nRemoved} ROI(s) with empty Size...")
            metaDat <- metaDat[!emptySize, , drop=FALSE]
            keepAOIs <- rownames(metaDat)
            bioMat <- bioMat[, keepAOIs, drop=FALSE]
            print(dim(bioMat))
        } else {
            log_info("[{modality}] Size column present; no empty values found.")
        }
    }
    ## --- Cell count derivation (bulk astrocyte dataset only)
    ## The bulk GeoMx dataset encodes the number of cells per ROI as one-hot
    ## boolean columns (Single, Two, Four, Ten, Twenty, Thirty). We collapse them
    ## into a single numeric cellCounts column 
    ## This block is a no-op for datasets that lack these columns.
    cellCountCols <- c("Single", "Two", "Four", "Ten", "Twenty", "Thirty")
    cellCountMap  <- c(Single=1L, Two=2L, Four=4L, Ten=10L, Twenty=20L, Thirty=30L)

    if (any(cellCountCols %in% colnames(metaDat))) {
        presentCols <- intersect(cellCountCols, colnames(metaDat))
        missingCols <- setdiff(cellCountCols, colnames(metaDat))
        if (length(missingCols) > 0)
            log_warn("[{modality}] Partial cell count columns present — missing: ",
                     paste(missingCols, collapse = ", "),
                     ". CellCounts set to NA for unresolved ROIs.")

        ## Resolve one-hot to numeric; NA if no column is TRUE (should not happen)
        metaDat$CellCounts <- apply(metaDat[, presentCols, drop = FALSE], 1,
                                    function(row) {
                                        hit <- names(row)[as.logical(row) %in% TRUE]
                                        if (length(hit) == 1L) cellCountMap[hit]
                                        else                   NA_integer_
                                    })
        metaDat$CellCounts <- as.integer(metaDat$CellCounts)

        nResolved <- sum(!is.na(metaDat$CellCounts))
        nAmbiguous <- sum(is.na(metaDat$CellCounts))
        log_info("[{modality}] CellCounts derived: {nResolved} ROIs resolved, ",
                 "{nAmbiguous} NA (ambiguous or all-FALSE rows)")
        log_info("[{modality}] CellCounts distribution: ",
                 paste(names(table(metaDat$CellCounts)),
                       table(metaDat$CellCounts), sep = "=", collapse = ", "))
    } else {
        log_info("[{modality}] No cell count columns found — CellCounts not added.")
    }

    ##Validate column alignment
    featureAnnotCols <- c("ProbeName", "ProbeDisplayName", "HUGOSymbol",
        "Accessions", "GenomeBuild", "GenomicPosition", "AnalyteType", "CodeClass",
    "ProbePool", "TargetGroup", "GeneID")

    bioMat <- bioMat[, !colnames(bioMat) %in% featureAnnotCols, drop = FALSE]

    disp1 <- setdiff(colnames(bioMat), rownames(metaDat))
    if (length(disp1) != 0) {
        stop(sprintf(
            "[%s] These bioMat columns are missing from metaDat rownames: %s",
            modality, paste(disp1, collapse = ", ")))
    }
    log_info("[", modality, "] All bioMat columns present in metaDat.")

    ##Align colData to matrix columns
    metaDat <- metaDat[colnames(bioMat), ]

     ##Probe-level metadata as metadata() slot
    metaList <- list()
    if ("BioProbeProperties" %in% names(sheetList)) {
        metaList$probeProperties <- sheetList[["BioProbeProperties"]]
    }
    if ("Dataset summary" %in% names(sheetList)) {
        metaList$datasetSummary <- sheetList[["Dataset summary"]]
    }
    metaList$modality <- modality

    ##Feature metadata (rowData)
    if ("TargetProperties" %in% names(sheetList)){
        targetProps <- sheetList[["TargetProperties"]]
        rownames(targetProps) <- targetProps$TargetName

        ## Align rowData to matrix rows (some targets may be filtered)
        commonTargets <- intersect(rownames(bioMat), rownames(targetProps))
        missingTargets <- setdiff(rownames(bioMat), rownames(targetProps))
        if (length(missingTargets) > 0) {
            log_info("[", modality, "] ", length(missingTargets),
                     " targets in bioMat have no TargetProperties entry.")
        }
        bioMat <- bioMat[commonTargets, ]
        targetProps <- targetProps[commonTargets, ]
        log_info("[{modality}] Final aligned assay dimensions: {nrow(bioMat)} features x {ncol(bioMat)} samples")
        se <- SummarizedExperiment(assays=setNames(list(bioMat), assayName),
        rowData=S4Vectors::DataFrame(targetProps),
        colData=S4Vectors::DataFrame(metaDat),
        metadata=metaList)
    }else{
        se <- SummarizedExperiment(assays=setNames(list(bioMat), assayName),
        colData=S4Vectors::DataFrame(metaDat),
        metadata=metaList)
        }
    

    if (!is.null(savePath)) {
        if (!dir.exists(savePath)) dir.create(savePath, recursive=TRUE)
        if (is.null(saveFile)) {
            saveFile <- paste0(tolower(modality), "_se.rds")
        }
        outFile <- file.path(savePath, saveFile)
        saveRDS(se, file=outFile)
        log_info("[{modality}] Saved SummarizedExperiment to {outFile}")
    }
    return(se)
}
        
