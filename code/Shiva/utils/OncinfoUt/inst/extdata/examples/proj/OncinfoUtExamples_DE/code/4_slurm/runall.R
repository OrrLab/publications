## Load all required libraries throughout all the tasks.
source("libraries.R")

## Interactively choose one of the experiments in your experiment folder.
experiment <- setExperiment()

## Load settings in a list named 'config'.
source("settings.R")

## Use the 'tasks' field in the experiment yaml file.
tasks <- config$tasks
## Optional. Allow the user to interactively choose a subset of tasks.
tasks <- chooseFrom(what="task", allOptions=tasks, doAllowMultiple=TRUE)

## Now loop over all tasks
for (task in tasks[tasks!="none"]) {
    ## Load the "merged" task parameters.
    originalTaskParams <- getTaskParams(config=config, task=task)
    ## Create the output directory of this task
    dir.create(originalTaskParams[['taskPath']], recursive=TRUE, showWarnings=FALSE)
    ## Run the task's code.
    for (sp0 in taskSplitOver(originalTaskParams[['splitOver']])) {
        print(sp0)
        taskParams <- configr::config.list.merge(originalTaskParams, sp0)
        if ('stringsToGlue' %in% names(taskParams)) {
            glueParams <- glueStrings(templates=taskParams[['stringsToGlue']], params=taskParams)
            taskParams <- configr::config.list.merge(taskParams, glueParams)
        }
        source(file.path("script", paste0(task, ".R")))
    }
}
