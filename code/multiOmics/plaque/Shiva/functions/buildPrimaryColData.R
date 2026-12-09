#' Shiva wrote this function to create a shared primary colData table
#' for protein and RNA GeoMx assays.
#' The function identifies overlapping sample IDs between the two
#' SummarizedExperiment objects and creates one common metadata table
#' to be used as the top-level colData in a MultiAssayExperiment object.
#' This script is written based on the GeoMx AGBT project.
#' 2026-03-23
#'
#' @param proteinSe a SummarizedExperiment object containing GeoMx
#' protein data.
#' @param rnaSe a SummarizedExperiment object containing GeoMx RNA data.
#'
#' @return a DataFrame containing shared sample-level metadata for the
#' overlapping samples between protein and RNA assays.
#'
#' @export
#'

buildPrimaryColData <- function(proteinSe, rnaSe) {
    log_info("[buildPrimaryColData] Starting primary colData construction")

    proteinCd <- as.data.frame(colData(proteinSe))
    rnaCd <- as.data.frame(colData(rnaSe))

    log_info("[buildPrimaryColData] Protein samples: {nrow(proteinCd)}")
    log_info("[buildPrimaryColData] RNA samples: {nrow(rnaCd)}")
    
    proteinCd$sampleID <- rownames(proteinCd)
    rnaCd$sampleID <- rownames(rnaCd)

    commonSamples <- intersect(proteinCd$sampleID, rnaCd$sampleID)
    if (length(commonSamples) == 0) {
        stop("No overlapping sampleIDs between protein and RNA assays.")
    }

    ## warn if samples are dropped
    if (length(commonSamples) < nrow(proteinCd)) {
        log_info("[buildPrimaryColData] WARNING: {nrow(proteinCd) - length(commonSamples)} protein samples dropped")
    }

    if (length(commonSamples) < nrow(rnaCd)) {
        log_info("[buildPrimaryColData] WARNING: {nrow(rnaCd) - length(commonSamples)} RNA samples dropped")
    }

    ##align
    proteinCd <- proteinCd[match(commonSamples, proteinCd$sampleID), ,
                           drop=FALSE]
    rnaCd <- rnaCd[match(commonSamples, rnaCd$sampleID), , drop=FALSE]

    ## Prefer protein metadata first, then fill missing columns from RNA
    mergedCd <- proteinCd
    extraCols <- setdiff(colnames(rnaCd), colnames(mergedCd))
    if (length(extraCols) > 0) {
        mergedCd[, extraCols] <- rnaCd[, extraCols, drop = FALSE]
    }

    rownames(mergedCd) <- mergedCd$sampleID
   log_info("[buildPrimaryColData] Final samples in primary colData: {nrow(mergedCd)}")
    log_info("[buildPrimaryColData] Finished successfully")

    S4Vectors::DataFrame(mergedCd)
}
