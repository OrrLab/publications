## Shiva, 2026-12-21.
#' Choose the input file, and keep only the cohorts it contains.
#'
#' The complete workbook (params common rawFile) is used if it is in the data
#' folder. Otherwise the file deposited in GEO (params common geoFile) is
#' used, whether it is already there or still has to be downloaded. The GEO
#' file may lack some cohorts (`cohorts` of the file in application.yaml);
#' these are removed from the configuration here, so that every task skips them
#' instead of failing on a cohort without AOIs.
#'
#' @param exCon list. The experiment configuration, with datasetPath set.
#' @return exCon with params$common$rawFile set to the file to use. If cohorts
#'   were removed, their names are in exCon$cohortsNotInInput.
selectInputFile <- function(exCon) {
    common <- exCon$params$common
    if (is.null(common$geoFile))
        return(exCon)
    if (!is.null(common$rawFile) &&
        file.exists(file.path(exCon$datasetPath, common$rawFile))) {
        log_info("Input file: ", common$rawFile, " (complete workbook, ",
                 "found in the data folder; the GEO file is not needed)")
        return(exCon)
    }
    exCon$params$common$rawFile <- common$geoFile
    log_info("Input file: ", common$geoFile, " (from GEO)")

    available <- unlist(exCon$dataset$rawFiles[[common$geoFile]]$cohorts)
    if (is.null(available))
        return(exCon)
    missing1 <- setdiff(names(common$cohorts), available)
    if (length(missing1) == 0)
        return(exCon)
    exCon$params$common$cohorts[missing1] <- NULL
    ## The cohort's block in each task's params.
    for (task1 in setdiff(names(exCon$params), "common"))
        if (is.list(exCon$params[[task1]]))
            exCon$params[[task1]][missing1] <- NULL
    exCon$cohortsNotInInput <- missing1
    log_warn("The GEO file does not contain the cohort(s): ",
             paste(missing1, collapse=", "), ". Every task skips them.")
    exCon
}
