#' Gives a specific task parameters
#'
#' Given `config` and `task`, this function extracts the task config
#' by combining the task params in `config` with `common` params in it.
#' Of course, the task params can override the common params.
#' Then sets the `taskPath` to the `taskPathS` value of `task` in `config`.
#' Also sets the `refs` to the content of yaml/refs.yaml file in this package.
#' This will guide to the paths of different references and indices that
#' are created with the initializeRefs function.
#'
#' @param config The config which is provided by loadExperimentConfig function
#' @param task The task name
#' @param addRefs Whether to add 'refs' to the return parameters.
#' @returns A list which contains the task and common parameters.
#'
#' @export
#'
getTaskParams <- function(config, task, addRefs=FALSE, doSaveInfo=TRUE) {
    taskParams <- mergeConfigs(config[['params']][['common']], config[['params']][[task]])
    taskParams[['task']] <- task
    ## Copy everything in `config` which are the result of enrichment process in `loadExperimentConfig()`.
    taskParams[['experiment']] <- config[['experiment']]
    taskParams[['datasetPath']] <- config[['datasetPath']]
    taskParams[['dataset']] <- config[['dataset']]
    taskParams[['proj']] <- config[['proj']]
    taskParams[['experimentPath']] <- config[['experimentPath']]
    taskParams[['taskPathS']] <- config[['taskPathS']]
    taskParams[['taskPath']] <- taskParams[['taskPathS']][[task]]
    message("This task's results will be written in the path: ", taskParams[['taskPath']])
    if (addRefs) {
        refsConfig <- yaml::read_yaml(file=getResource("yaml", "refs.yaml"))
        taskParams[['refs']] <- mergeConfigs(refsConfig, taskParams[['refs']])
    }
    ## Save the parameters and info when we are not running inside a SLURM job
    if (Sys.getenv("SLURM_JOB_ID") == "") {
        if (doSaveInfo) saveInfo(outPath=taskParams[['taskPath']])
        writeParams(params=taskParams)
    }
    return(taskParams)
}
