#' Loads list of experiment parameters
#'
#' Loads application file. Then loads the experiment config file and merge them.
#' After that, we will enrich it with some keys like 'experimentPath'.
#' These enriched keys will be added to the task params
#' when you call the function `getTaskparams`.
#'
#' You must put the experimets config files under the folder 'experiments'
#' near your runall.R script. You can find templates of the experiment configs
#' and the application config under the folder
#' 'proj/alzheimer/code/utilities/OncinfoUt/inst/extdata'.
#' Mind the "Mandatory" fields in these yaml files.
#'
#' @param experiment The experiment to load its config.
#' If "none", only the config in appConfFile will be returned.
#' In the yaml file for each experiment, you can have a 'basedOn' field
#' which must be the name of another experiment.
#' We will load recursively these experiments and merge their configs.
#' The priority of merging for similar fields would be naturally from first to last.
#' @param experimentsDir Path for experiments files. Default is './experiments'.
#' @param appConfFile By default, './application.yaml'.
#' You should keep the settings here that do not cluster or user dependent.
#' @returns A list which contains all the parameters that the experiment needs to be run.
#' We specifically add these items to this list:
#' - experiment: name of the experiment
#' - experimentPath: The path that we put all the results of this experiment on.
#' You can use it to access the results of other experiments.
#' - dataset: It is originally just the name of the dataset.
#' We then look it up in the 'datasets' section of the application yaml file
#' and replace it with the list under that name.
#' After that, we add the field 'name' under 'dataset'.
#' - datasetPath: This is the path that the actual data of the chosen dataset should be in.
#' To customize it, you can have the field 'midPath' under your chosen dataset
#' under the 'datasets' section of the application yaml file.
#'
#' @importFrom logger log_threshold
#' @importFrom yaml read_yaml
#'
#' @export
#'
loadExperimentConfig <- function(experiment,
                                 experimentsDir="experiments",
                                 appConfFile=file.path(experimentsDir, "..", "application.yaml")) {
    ## Although Oncinfo style indicates that we should "access" list elements via list$element,
    ## I encountered a bug in
    ## if (! is.null(config$dataset))
    ## which is always TRUE because 'config' always have the name 'datasets' in it.
    ## So we decided to change this style for the OncinfoUt functions.

    ## To read:
    getExpConfigFile <- function(expr) {
        return(file.path(experimentsDir, paste0(expr, ".yaml")))
    }
    appConf <- tryCatch(read_yaml(appConfFile), warning=function(.){})

    ## QC:
    errorNoConfig <- "Error reading config!\
    If you haven't created ${appConfFile}, please do so.\
    NOTE THAT you MUST put an EMPTY LINE at the end of the yaml files. \
    If you are creating a pipeline, see the examples at: \
    proj/alzheimer/code/utilities/OncinfoUt/inst/extdata"
    if (!is.list(appConf))
        stop(stringr::str_interp(errorNoConfig))
    if (experiment == "none") {
        experimentConf <- list(purpose="DryRun", tasks="none")
    } else {
        experimentConf <- tryCatch(read_yaml(getExpConfigFile(experiment)), warning=function(.){})
    }

    ## Application has purpose?
    errorApplicationDoesNotHavePurpose <-
        "Why are you running this pipeline? \
        I expect to see a 'purpose' field at the top of the ${appConfFile} file \
        describing at least when & who intends to do what. E.g. \
        purpose: '2024-05-10, Habil developed this pipeline to analysis the rapamycin mouse data. See PMID: 19649301.' \
        Please fix this error in the ${appConfFile} file."
    if (! 'purpose' %in% names(appConf)) {
        stop(stringr::str_interp(errorApplicationDoesNotHavePurpose))
    }

    ## Each task must have a purpose
    errorTaskDoesNotHavePurpose <-
        "Why are you running the task ${task}? \
    I expect to see a 'purpose' field at the 'params' section of the ${appConfFile} file \
    describing at least when & who has made this task to do what. E.g. \
    purpose: '2024-05-10, Habil made this task to plot the heatmaps of DE genes.' \
    Please fix this error for task ${task} in the ${appConfFile} file."
    allAvailableParams <- names(appConf[['params']])
    allAvailableTasks <- allAvailableParams[allAvailableParams != 'common']
    for (task in allAvailableTasks) {
        if (! 'purpose' %in% names(appConf[['params']][[task]])) {
            stop(stringr::str_interp(errorTaskDoesNotHavePurpose))
        }
    }

    ## Exists?
    errorNoExperimentConf <-
        "Experiment config (${experiment}.yaml in `experiments` folder)\
        doesn't exist. Please create it with the suitable structure. \
        NOTE THAT you MUST put an EMPTY LINE at the end of the yaml files."
    if (!is.list(experimentConf))
        stop(stringr::str_interp(errorNoExperimentConf))

    ## Added to git?
    errorNotAddedToGit <-
        "You did not add experiment config \
        (${experiment}.yaml in `experiments` folder)\
        to the git repo. Please add it first."
    gitCommandArgs <- c("clean", "-n", file.path("experiments", paste0(experiment, ".yaml")))
    gitCleanLines <- suppressWarnings(system2("git", args=gitCommandArgs, stdout=TRUE))
    if (length(gitCleanLines) > 0)
        stop(stringr::str_interp(errorNotAddedToGit))

    ## Have purpose?
    errorDoesNotHavePurpose <-
        "Why are you doing this experiment? \
        I expect to see a 'purpose' field at the top of EVERY experiment file \
        describing at least who is trying to do what & when. E.g. \
        purpose: 'Habil designed this experiment on 2024-05-10, to do DE analysis on the rapamycin mouse data. See PMID: 19649301.' \
        Please fix this error in this file: \
        ${getExpConfigFile(experimentToLoad)}"
    if (! 'purpose' %in% names(experimentConf)) {
        experimentToLoad <- experiment
        stop(stringr::str_interp(errorDoesNotHavePurpose))
    }

    ## Based on:
    while ('basedOn' %in% names(experimentConf)) {
        experimentToLoad <- experimentConf[['basedOn']]
        message("The experiment is based on ", experimentToLoad)
        parentConfig <- read_yaml(getExpConfigFile(experimentToLoad))
        if (! 'purpose' %in% names(parentConfig))
            stop(stringr::str_interp(errorDoesNotHavePurpose))
        experimentConf[['basedOn']] <- NULL
        experimentConf <- mergeConfigs(parentConfig, experimentConf)
    }
    config <- mergeConfigs(appConf, experimentConf)
    allExpTasks <- config[['tasks']]

    ## We must have 'tasks' on top level which must be a character vector
    if (! inherits(allExpTasks, "character")) {
        stop("You must have 'tasks' on the top level of your config. \
        This field should be a character vector containing the tasks you want to run.")
    }

    ## All `tasks` except "none" must be present in the application yaml
    if (! all(allExpTasks[allExpTasks!="none"] %in% allAvailableTasks)) {
        problematicTasks <- paste0(allExpTasks[! allExpTasks %in% allAvailableTasks], collapse=", ")
        stop(stringr::str_interp("These tasks are not registered in the 'params' section of your ${appConfFile} file: "), problematicTasks)
    }

    ## Check for tha params not to include any of the keywords
    ## datasetPath and projResultPath are not critical keywords.
    ## We will issue a warning to the user in case they used them in their config parameters.
    criticalKeywordList <- c("dataset", "experiment", "proj", "experimentPath", "taskPathS", "taskPath")
    for (task0 in allAvailableParams) {
        usedKeywords <- intersect(names(config[['params']][[task0]]), criticalKeywordList)
        if (length(usedKeywords) > 0) {
            stop(paste0("WOW!!! You have used these keywords in the params section of ", task0, ": ",
                        paste(usedKeywords, sep=", ")))
        }
    }

    ## Enrich config with some keys.
    ## We will copy all of these to the 'params' in the body of `getTaskParams()`.
    if (is.null(config[['resultMidfix']])) config[['resultMidfix']] <- ""
    config[['experiment']] <- experiment
    if (is.null(config[['proj']][['name']])) {
        stop("You have to specify proj:name in your application config!")
    }
    if (is.null(config[['proj']][['basePath']])) {
        stop("You have to specify proj:basePath in your experiment config!")
    }
    ## Shiva commented the line below and updated with the next if statement.
    ## The reason is that she wants to use Oncinfo packages in new folder that
    ## are not under proj anymore
    ##projPath <- path.expand(file.path(config[['proj']][['basePath']], "proj",
    ## config[['proj']][['name']]))
    legacyPath <- isTRUE(as.logical(config[['proj']][['legacyPath']]))
    repoFolder <- if (legacyPath) "proj" else "projects"

    projPath <- path.expand(
        file.path(config[['proj']][['basePath']],
                  repoFolder,
                  config[['proj']][['name']]))
    log_info("projPath is ", projPath)
    ##projPath <- path.expand(file.path(config[['proj']][['basePath']], "proj", config[['proj']][['name']]))
    if (! is.null(config[['dataset']])) {
        datasetName <- config[['dataset']]
        config[['dataset']] <- config[['datasets']][[config[['dataset']]]]
        config[['dataset']][['name']] <- datasetName
        if ('datasetPath' %in% names(config)) {
            warning("'datasetPath' was set manually but not automatically. Do you know what you are doing?")
        } else {
            config[['datasetPath']] <- file.path(projPath, "data", config[['dataset']][['midPath']])
        }
    }

    if ('projResultPath' %in% names(config)) {
        warning("'projResultPath' was set manually but not automatically. Do you know what you are doing?")
    } else {
        config[['projResultPath']] <- file.path(projPath, "result")
    }
    config[['experimentPath']] <- file.path(config[['projResultPath']], config[['resultMidfix']], config[['experiment']])
    config[['taskPathS']] <- c()
    for (task in allExpTasks) {
        taskFolder <- task  ## Default value for taskFolder is the task name itself
        if ('taskFolder' %in% names(config[['params']][[task]]))
            taskFolder <- config[['params']][[task]][['taskFolder']]
        config[['taskPathS']][task] <- file.path(config[['experimentPath']], taskFolder)
    }

    ## Setting log level
    if (! 'log' %in% names(config))
        config[['log']] <- list()
    if (! 'threshold' %in% names(config[['log']]))
        config[['log']][['threshold']] <- "INFO"
    log_threshold(config[['log']][['threshold']])

    return(config)
}
