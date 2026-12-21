## Victoria asked Shiva to reanalyze the multiomics plaque data in which
## rosalind.ai had a bug  when analyzing.
##2026-03-12

## Timing (not named starTime: the task scripts reuse that name).
pipelineStart <- Sys.time()
print("The plaque multiomics pipeline started at:")
print(pipelineStart)

## Load all required libraries throughout all the tasks.
source("libraries.R")

## Choose one of the experiments in your experiment folder, interactively,
## unless a caller (e.g. reproduce_pipeline.R) set presetExperiment.
if(exists("presetExperiment")) {
    experiment <- presetExperiment
} else {
    experiment <- setExperiment()
}

## Load settings in a list named 'exCon'.
source("settings.R")

## Use the 'tasks' field in the experiment yaml file, optionally a subset
## chosen interactively, unless a caller set presetTasks.
if(exists("presetTasks")) {
    tasks <- presetTasks
} else {
    tasks <- exCon$tasks
    tasks <- chooseFrom(what="task", allOptions=tasks, doAllowMultiple=TRUE)
}

## Each task gets only its own params (common params merged with the task's
## block; getTaskParams() takes one task at a time) and starts from the
## experiment seed, so a task gives the same result whether it runs alone or
## after other tasks.
setTask <- function(task1){
    task <<- task1
    taskParams <<- cleanYaml(getTaskParams(config=exCon, task=task1,
                                           doSaveInfo=TRUE))
    set.seed(paramsCom$seed)
}

## The task downloadGeo gets and checks the input file. A run without that task
## (e.g. only the last tasks) still needs the right file, so it is checked here.
if(!"downloadGeo" %in% tasks && !is.null(paramsCom$rawFile))
    getInputData(dataDir=dataPath, fileName=paramsCom$rawFile,
                 sources=exCon$dataset$rawFiles)

if("preProteomics" %in% tasks) {
    setTask("preProteomics")
    source("./scripts/prep_proteomics.R")
}

if("deProteom" %in% tasks) {
    setTask("deProteom")
    source("./scripts/de_proteome.R")
}

if("astVis" %in% tasks) {
    setTask("astVis")
    source("./scripts/ast_vis.R")
}

if("downloadGeo" %in% tasks) {
    setTask("downloadGeo")
    source("./scripts/download_geo.R")
}

if("prepRaw" %in% tasks) {
    setTask("prepRaw")
    source("./scripts/prep_raw.R")
}

if("normalizationDiag" %in% tasks) {
    setTask("normalizationDiag")
    source("./scripts/normalization_diagnostic.R")
}

## Protein QC and normalization. Both tasks run the same script; each gets
## its own params (getTaskParams is called per task, so the params of one
## task never leak into the other).
if("proteinPass1" %in% tasks) {
    setTask("proteinPass1")
    source("./scripts/protein_qc_norm.R")
}

if("bioInfQc" %in% tasks) {
    setTask("bioInfQc")
    source("./scripts/biology_informed_qc.R")
}

if("stabilityAudit" %in% tasks) {
    setTask("stabilityAudit")
    source("./scripts/stability_audit.R")
}

if("proteinPass2" %in% tasks) {
    setTask("proteinPass2")
    source("./scripts/protein_qc_norm.R")
}

## Run an older script once per cohort (pipeline experiments such as
## 2026-12-08_reproduce_Sun): sets task, cohort and that cohort's taskParams
## (shared params overridden by the cohort's own), then sources the script.
runPerCohort <- function(task1, script){
    tpAll <- cleanYaml(getTaskParams(config=exCon, task=task1, doSaveInfo=TRUE))
    set.seed(paramsCom$seed)
    cohortNames <- names(tpAll$cohorts)
    for(cohort1 in cohortNames){
        if(is.null(tpAll[[cohort1]])) next
        task <<- task1
        cohort <<- cohort1
        taskParams <<- modifyList(tpAll[setdiff(names(tpAll), cohortNames)],
                                  tpAll[[cohort1]])
        source(script)
    }
}

if("deProteome" %in% tasks) {
    runPerCohort("deProteome", "./scripts/de_proteome.R")
}

## prep_WTA.R runs in pipeline mode when aoiSource is set (e.g.
## 2026-12-08_reproduce_Sun), otherwise in its older mode.
if("prepWTA" %in% tasks) {
    setTask("prepWTA")
    source("./scripts/prep_WTA.R")
}

## Older experiments run pathway_de.R once with their own params; the
## pipeline experiment (normSeFrom set) runs it per cohort.
if("pathwayDe" %in% tasks) {
    if(is.null(exCon$params$pathwayDe$normSeFrom)) {
        setTask("pathwayDe")
        source("./scripts/pathway_de.R")
    } else {
        runPerCohort("pathwayDe", "./scripts/pathway_de.R")
    }
}

## Older experiments normalize the one segment in paramsCom$normOn; the
## pipeline experiment (inputTask set) normalizes every segment in turn.
if("normalizationWta" %in% tasks) {
    if(is.null(exCon$params$normalizationWta$inputTask)) {
        setTask("normalizationWta")
        source("./scripts/normalization_WTA.R")
    } else {
        setTask("normalizationWta")
        for(segment in unlist(taskParams$segments))
            source("./scripts/normalization_WTA.R")
    }
}

## Older experiments run DE on the one segment in paramsCom$normOn; the
## pipeline experiment (inputTask set) runs every segment in turn.
if("deWta" %in% tasks) {
    if(is.null(exCon$params$deWta$inputTask)) {
        setTask("deWta")
        source("./scripts/de_WTA.R")
    } else {
        setTask("deWta")
        for(segment in unlist(taskParams$segments))
            source("./scripts/de_WTA.R")
    }
}

## Shiva, 2026-12-09: HTML summary of the experiment, from the outputs above.
if("summaryReport" %in% tasks) {
    setTask("summaryReport")
    source("./scripts/summary_report.R")
}

print("The plaque multiomics pipeline took:")
print(Sys.time()-pipelineStart)
beep(sound=2)
