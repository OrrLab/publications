## This function was originally located at genetwork/code/Habil/utils/save.info.R
## Mohsen, 2024-08-28, renamed this function from save.info().

#' Saves the output of sessionInfo() for future reference and reproducibility.
#'
#' @param outPath Usually the result (experiment) folder. The info will be saved at outPath/info.
#' @param seed The seed in your experiment.
#' 
#' @export
#'
saveInfo <- function(outPath, fileNamePrefix="", seed=NULL) {
    result <- list()
    saveTime <-  Sys.time()
    result[["saveTime"]] <- saveTime
    infoPath <- file.path(outPath, "info")
    dir.create(infoPath, recursive=TRUE, showWarnings=FALSE)
    info <- list(sessionInfo=sessionInfo(), time=saveTime, platform=Sys.info())
    info[["seed"]] <- seed
    result[["info"]] <- info
    infoFileName <- paste0(fileNamePrefix, time2char(timeIn=Sys.time()),".RData")
    save(info, file=file.path(infoPath, infoFileName))
    return(result)
}
