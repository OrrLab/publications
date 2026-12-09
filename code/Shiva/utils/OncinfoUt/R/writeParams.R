## Mohsen 2023-05-18.

#' Saves a task parameters in its outputPath
#' Automatically called from getTaskParams().
#'
#' @param params Parameters retrieved from getTaskParams.
#'
writeParams <- function(params, outPath=params[['taskPath']], task=params[['task']]){
    ## QC:
    if(is.null(outPath))
        stop("outPath is NULL!")
    timeSuffix <- time2char()
    paramsFileName <- paste0("params_", task, "_", timeSuffix, ".yaml")
    paramsFile <- file.path(outPath, paramsFileName)
    dir.create(outPath, recursive=TRUE, showWarnings=FALSE)
    yaml::write_yaml(params, file=paramsFile)
    return(list("paramsFile"=paramsFile, "timeSuffix"=timeSuffix))
}
