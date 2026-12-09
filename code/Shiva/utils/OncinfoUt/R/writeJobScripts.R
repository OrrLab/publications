#' Write two script files for the given task for SLURM and local.
#'
#' This function first merges the given parameters with some default config
#' which is available at yaml/slurmDefaults.yaml among package files:
#' system.file(file.path("yaml", "slurmDefaults.yaml"), package="OncinfoUt")
#'
#' @param params The list of params provided by the getTaskParams function.
#'
#' We expect the input to be a list with some mandatory elements in it.
#' \describe{
#'   \item{task, taskPath}{These two are automatically filled by getTaskParams function.
#'                         Everything would be generated inside `taskPath`.}
#'   \item{slurm}{This one is the most important one and it is a list itself with many fields.
#'                Many of them have defaults and the defaults would be enough in most cases.
#'                We will describe the ones that needs your attention separately.
#'   \describe{
#'     \item{logFolder}{A folder name to put the logs in it.}
#'     \item{folder}{(default: "job") The folder to save .slurm and .sh files in it.}
#'     \item{template}{The template to create slurm file.
#'     \describe{
#'       \item{header}{(has default) The header for slurm file.
#'                     It contains sum guides to the sbatch commands mostly.}
#'       \item{pullImage}{(has default) The commands required to pull singularity images.}
#'       \item{singularityRun}{(has default) The command to run ours inside singularity.}
#'       \item{shellRunner}{(default: "bash") The command to run the shell file.}
#'       \item{shellFileExtension}{(default: ".sh") The extension for the shell file.}
#'       \item{slurmFileExtension}{(default: ".slurm") The extension for the main slurm file.}
#'       \item{beforeRun}{(has default) To put before running the commands.
#'                        The default one decides whether to use 'srun' or not.}
#'       \item{settings}{(default: oncinfo_settings) A shell file that would be sourced
#'                       before running the actual slurm template. You can see the defulat in
#'                       proj/genetwork/code/Habil/utils/oncinfo_settings.
#'                       In case that you use a singularity tag, the default is in
#'                       proj/genetwork/code/Habil/utils/singularity_settings.}
#'       \item{shellHeader}{(default: "#!/bin/bash") A shell template that must be added to the shell file of each job.
#'                        This is most probably not specific to each task
#'                        and would be implemented in the common section of application.yaml file.}
#'     }
#'     }
#'     \item{splitOver}{(default: empty) We can generate multiple slurm scripts simulteneously using this.
#'                      This option is a list in which any item has two fields.
#'                      The first one is 'paramName' which would be a string as the name of the parameter we want to split over.
#'                      The second one is 'paramVals' which would be a list of values for this parameter.
#'                      At each level, we will create folders like `param=val`.
#'                      You can see a good example in the tests.}
#'     \item{nodes}{(default: 1) Number of nodes to run the job in.
#'                  Usually 1 would be enough. We can handle large data
#'                  by considering submitting many slurm files using 'splitOver', each to one node.}
#'     \item{tasksPerNode}{(default: 1) Number of tasks to be run on each node.
#'                         Usually 1 would be enough.}
#'     \item{singularity$folder}{(has default) The folder in which singularity sif files are kept.}
#'     \item{singularity$module}{(default: tacc-apptainer) The module that must be load for singularity command to work.}
#'     \item{singularity$bindings}{(default: "") Extra folders, if any, that you need to bind to singularity.
#'                                 It is of the form '--bind /some/folder:/some/folder' or multiple of this form
#'                                 and it will map /some/folder between the host and the singularity container.
#'                                 Usually you do not need to set it because $HOME, /work, /scratch, and /tmp
#'                                 are automatically bound in TACC.}
#'   }
#'   \describe{
#'     \item{name}{name of the file (job) which would be created (submitted).
#'                 This would be specified in application.yaml file.}
#'     \item{shell}{A shell template that must be run.
#'                  This is specific to each task
#'                  and would be implemented in application.yaml file.}
#'     \item{queue}{The partition you want your job to be submitted in.
#'                  You must choose this one carefully in your experiment config.
#'                  For example be aware that your task needs GPU or not
#'                  or is the normal queue (default) has enough memory for your job.}
#'     \item{emailAddress}{Your email address, to be notified for start and stop of the job.}
#'     \item{singularity$tag}{(default: "") If you want to use singularity images to run your job,
#'                            specify the tag in your experiment's config.}
#'     \item{doSubmit}{(default: FALSE) Whether to actually submit the slurm file(s).}
#'   }
#'   }
#' }
#'
#' @param functions Functions to be used to glue the template strings.
#' Must be a character vector of function names which exist in the environment
#' or a named list of functions.
#'
#' @importFrom logger log_info
#' @importFrom logger log_error
#'
#' @export
#'
writeJobScripts <- function(params, functions=NULL) {
    slurmDefaults <- yaml::read_yaml(getResource(file.path("yaml", "slurmDefaults.yaml")))
    params[['slurm']] <- mergeConfigs(slurmDefaults, params[['slurm']])

    isWithSingularity <- (params[['slurm']][['singularity']][['tag']] != "")

    if (isWithSingularity)
        params[['slurm']][['template']][['settings']] <- params[['slurm']][['template']][['singularity_settings']]

    outputPath <- params[['taskPath']]
    task <- params[['task']]
    slurm <- params[['slurm']]
    slurmLogFolder <- slurm[['logFolder']]
    slurmTemplate <- slurm[['template']]
    slurmTemplateHeader <- slurmTemplate[['header']]
    slurmTemplatePullImage <- slurmTemplate[['pullImage']]
    slurmTemplateSingularityRun <- slurmTemplate[['singularityRun']]
    slurmTemplateShellRunner <- slurmTemplate[['shellRunner']]
    slurmTemplateBeforeRun <- slurmTemplate[['beforeRun']]
    slurmTemplateSlurmFileExtension <- slurmTemplate[['slurmFileExtension']]
    slurmTemplateShellFileExtension <- slurmTemplate[['shellFileExtension']]
    slurmTemplateShellHeader <- slurmTemplate[['shellHeader']]
    slurmShell <- slurm[['shell']]
    slurmFolder <- slurm[['folder']]
    slurmName <- slurm[['name']]
    slurmSplitOver <- slurm[['splitOver']]
    slurmDoSubmit <- slurm[['doSubmit']]
    slurmDoJustShellFile <- slurm[['doJustShellFile']]

    ## Creating SLURM template
    ## Start from the header
    slurmFullText <- slurmTemplateHeader
    ## Add singularity pull if required
    if (isWithSingularity)
        slurmFullText <- paste0(slurmFullText, "\n", slurmTemplatePullImage)
    ## Add beforeRun template which by default checks whether we are in SLURM or not
    slurmFullText <- paste0(slurmFullText, "\n", slurmTemplateBeforeRun)
    ## Concat singularityRun if required
    if (isWithSingularity)
        slurmFullText <- paste0(slurmFullText, " ", slurmTemplateSingularityRun)
    ## Concat shellRunner and make a new line to add the final shell file in a new line
    slurmFullText <- paste0(slurmFullText, " ", slurmTemplateShellRunner, " \\\n")

    ## Creating shell template
    shellFullText <- paste0(slurmTemplateShellHeader, "\n", slurmShell)

    splitted <- taskSplitOver(splitOverConfig=slurmSplitOver)
    slurmFiles <- NULL
    shellFiles <- NULL
    for (i0 in seq_along(splitted)) {
        suffices <- splitted[[i0]]
        if (length(suffices) > 0)
            suffices <- paste0(names(suffices), "=", suffices)
        paramsCopy <- do.call(list, params)
        paramsCopy[['slurm']][['splitParam']] <- splitted[[i0]]
        paramsCopy[['slurmOutPath']] <- do.call(file.path, as.list(c(outputPath, suffices)))
        jobSuffix <- paste0("&", suffices, collapse="")
        paramsCopy[['slurm']][['jobName']] <- paste0(params[['slurm']][['name']], jobSuffix)

        slurmOutPath <- paramsCopy[['slurmOutPath']]
        theSlurmFile <- file.path(slurmOutPath, slurmFolder, paste0(slurmName, slurmTemplateSlurmFileExtension))
        theShellFile <- file.path(slurmOutPath, slurmFolder, paste0(slurmName, slurmTemplateShellFileExtension))
        ## Add the shell file to the end of slurm template
        theSlurmFullText <- paste0(slurmFullText, '  "', theShellFile, '"')

        dir.create(slurmOutPath, recursive=TRUE, showWarnings=FALSE)
        dir.create(file.path(slurmOutPath, slurmLogFolder), showWarnings=FALSE)
        dir.create(file.path(slurmOutPath, slurmLogFolder, "pure"), showWarnings=FALSE)
        dir.create(file.path(slurmOutPath, slurmFolder), showWarnings=FALSE)

        if (!slurmDoJustShellFile) {
            slurmStr <- glueStrings(theSlurmFullText, paramsCopy, functions=functions , .open="`", .close="`", .trim=F)
            if (inherits(slurmStr, "list")) { ## Error in glue
                log_error("Something went wrong in glue_data of slurm$header and slurm$template.
                Are you sure you have slurm (and the other) params in your task params?
                See the following and look for **NULL**s.\n", slurmStr[['error']])
                return("")
            }
            writeLines(slurmStr, con=theSlurmFile)
            log_info("For task ", task, ", the following slurm was written: ", theSlurmFile)
            slurmFiles <- c(slurmFiles, theSlurmFile)
        }
        shellStr <- glueStrings(shellFullText, paramsCopy, functions=functions, .open="`", .close="`", .trim=F)
        if (inherits(shellStr, "list")) {
            log_error("Something went wrong in glue_data of slurm$shell.
            Are you sure you have slurm (and the other) params in your task params?
            See the following and look for **NULL**s.\n", shellStr[['error']])
            return("")
        }
        writeLines(shellStr, con=theShellFile)
        shellFiles <- c(shellFiles, theShellFile)
    }

    if (!is.null(slurm[['help']])) {
        message(task, ": ", slurm[['help']])
    }
    if (!is.null(slurm[['experiment_help']])) {
        message(task, ": ", slurm[['experiment_help']])
    }

    if (slurmDoSubmit)
        for (theSlurmFile in slurmFiles) {
            log_info("Submitting ", theSlurmFile)
            system2("sbatch", args=theSlurmFile)
        }

    return(list(slurmFiles=slurmFiles, shellFiles=shellFiles))
}
