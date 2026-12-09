#' Shiva wrote this function to combine GeoMx RNA and protein
#' SummarizedExperiment objects into one MultiAssayExperiment object.
#' The function creates a shared primary sample metadata table, builds
#' a sampleMap, subsets to overlapping samples, and stores both assays
#' in one consistent object.
#' This script is written based on the GeoMx AGBT project so files are
#' organized in a unified structure for downstream analyses.
#' 2026-03-23
#'
#' @param proteinSe a SummarizedExperiment object containing GeoMx
#' protein data.
#' @param rnaSe a SummarizedExperiment object containing GeoMx RNA data.
#' @param savePath optional character. Path where the final
#' MultiAssayExperiment object should be saved as an RDS file.
#' @param saveFile character. File name used when saving the
#' MultiAssayExperiment object.
#'
#' @return a MultiAssayExperiment object containing matched GeoMx
#' protein and RNA assays.
#'
#' @export
#' 

buildGeoMxMAE <- function(proteinSe, rnaSe, savePath=NULL,
                          keep=c("overlap", "all"), saveFile="geomx_mae.rds") {
    keep <- match.arg(keep)
    log_info("[buildGeoMxMAE] Starting MAE construction")
    log_info("[buildGeoMxMAE] Mode: {keep}")

    ## initial dimensions
    log_info("[buildGeoMxMAE] Protein samples: {ncol(proteinSe)}")
    log_info("[buildGeoMxMAE] RNA samples: {ncol(rnaSe)}")
    log_info("[buildGeoMxMAE] Protein features: {nrow(proteinSe)}")
    log_info("[buildGeoMxMAE] RNA features: {nrow(rnaSe)}")
    
    if (keep == "overlap") {
        primaryColData <- buildPrimaryColData(proteinSe, rnaSe)
        commonSamples <- rownames(primaryColData)
        log_info("[buildGeoMxMAE] Overlapping samples: {length(commonSamples)}")
        proteinSe <- proteinSe[, commonSamples]
        rnaSe <- rnaSe[, commonSamples]
        
    } else {
        ##primaryColData <- buildPrimaryColData_union(proteinSe, rnaSe)
        stop("Keeping all samples has not implemented yet. Only shared samples between RNA and protein are kept")
    }

    log_info("[buildGeoMxMAE] Building ExperimentList...")
    expList <- ExperimentList(list(Protein=proteinSe,
                                   RNA=rnaSe))
    ## sample map
    log_info("[buildGeoMxMAE] Building sampleMap...")
    sampleMap <- buildSampleMap(proteinSe, rnaSe, primaryColData)

    ## build MAE
    log_info("[buildGeoMxMAE] Constructing MultiAssayExperiment...")
    mae <- MultiAssayExperiment(experiments=expList,
                                colData=primaryColData,
                                sampleMap=sampleMap)

    if (!is.null(savePath)) {
        if (!dir.exists(savePath)) dir.create(savePath, recursive=TRUE)
        outFile <- file.path(savePath, saveFile)
        saveRDS(mae, file=outFile)
        log_info("[buildGeoMxMAE] Saved MAE to {outFile}")
    }
    log_info("[buildGeoMxMAE] Finished successfully")
    return(mae)
}
