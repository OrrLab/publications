## Mohsen 2023-05-18.

#' Determines where you are running your pipeline: eg. Local, TACC, GENIE, etc.
#'
#' @return A list containing the name 'where' with values like 'local', 'TACC', 'GENIE', etc.
#'
#' @export
#'
whereAmI <- function(){
    result <- list('where'="local")
    ## In case we have TACC_SYSTEM in the environment, we are in TACC cluster.
    if (Sys.getenv("TACC_SYSTEM") != "")  result[['where']] <- 'TACC'
    ## In case HOSTNAME starts with m4500hpc (login nodes) or c0XX (compute nodes), we are in GENIE.
    hostname <- Sys.getenv("HOSTNAME")
    if (grepl("^m4500hpc.*", hostname) | grepl("^c0[0-9]", hostname))  result[['where']] <- 'GENIE'

    return(result)
}
