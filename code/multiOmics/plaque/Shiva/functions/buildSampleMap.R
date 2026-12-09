#' Shiva wrote this function to build the sampleMap needed for a
#' MultiAssayExperiment object from GeoMx data.
#' The function maps assay-specific column names from the RNA and protein
#' SummarizedExperiment objects to a shared set of primary sample IDs.
#' This script is written based on the GeoMx AGBT project.
#' 2026-03-23
#'
#' @param proteinSe a SummarizedExperiment object containing GeoMx
#' protein data.
#' @param rnaSe a SummarizedExperiment object containing GeoMx RNA data.
#' @param primaryColData a DataFrame containing shared sample-level
#' metadata that will be used as the top-level colData in the
#' MultiAssayExperiment object.
#'
#' @return a dataframe with columns assay, primary, and colname,
#' suitable for use as sampleMap in MultiAssayExperiment.
#'
#' @export
#'

buildSampleMap <- function(proteinSe, rnaSe, primaryColData) {
    log_info("[buildSampleMap] Starting sampleMap construction...")

    primaryIds <- rownames(primaryColData)
    log_info("[buildSampleMap] Primary samples: {length(primaryIds)}")

    proteinCols <- colnames(proteinSe)
    rnaCols <- colnames(rnaSe)

    log_info("[buildSampleMap] Protein samples: {length(proteinCols)}")
    log_info("[buildSampleMap] RNA samples: {length(rnaCols)}")
    
    proteinMap <- data.frame(assay="Protein",
                             primary=intersect(colnames(proteinSe),
                                               primaryIds),
                             colname=intersect(colnames(proteinSe),
                                               primaryIds),
                             stringsAsFactors=FALSE)

    rnaMap <- data.frame(assay="RNA",
                         primary=intersect(colnames(rnaSe), primaryIds),
                         colname=intersect(colnames(rnaSe), primaryIds),
                         stringsAsFactors=FALSE)

    out <- rbind(proteinMap, rnaMap)
    log_info("[buildSampleMap] Final sampleMap rows: {nrow(out)}")
    log_info("[buildSampleMap] Finished successfully")

    return(out)
    
}
