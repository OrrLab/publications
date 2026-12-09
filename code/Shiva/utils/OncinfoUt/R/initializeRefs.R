#' Create and submit a slurm job to initialize all required references
#'
#' @param file A yaml config file. Default is enough for TACC cluster.
#'
#' @export
#'
initializeRefs <- function(file=getResource("yaml", "1970-01-01_initRefs.yaml")) {
    params <- yaml::read_yaml(file)
    topDir <- params[['topDir']]
    dir.create(topDir, showWarnings=FALSE)
    srcRefs <- getResource("refs")
    file.copy(from=srcRefs, to=topDir, recursive=TRUE)
    params[['taskPath']] <- file.path(topDir, "refs")

    slurmFile <- writeJobScripts(params)[['slurmFiles']]
    message("Trying to submit: ", slurmFile)
    sbatchResult <- system(paste("sbatch", slurmFile), intern=TRUE)
    message("sbatch command result:\n", sbatchResult)

    return()
}
