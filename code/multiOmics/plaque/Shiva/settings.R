log_info("Settings...")

## Load the "merged" experiment config.
exCon <- cleanYaml(loadExperimentConfig(experiment=experiment))

## Enrich config below. These are the parts that requires R code
## and cannot be embedded in the yaml files, at least easily.

## Paths, relative to this folder (the working directory when runall.R
## runs) instead of ~/projects/<proj name> where OncinfoUt puts them, so the
## pipeline runs the same from a git checkout or an untarred bundle
## (Shiva, 2026-12-09):
##   input    <this folder>/data/<dataset midPath>/     (data/ may be a symlink)
##   results  <repository root>/result/<resultMidfix>/<experiment>/<task>/
## The repository root (publications/) is 4 levels up from
## code/multiOmics/plaque/Shiva.
pipelineDir <- getwd()
repoDir <- normalizePath(file.path(pipelineDir, "..", "..", "..", ".."))
if(!is.null(exCon$dataset))
    exCon$datasetPath <- file.path(pipelineDir, "data", exCon$dataset$midPath)
oncinfoExperimentPath <- exCon$experimentPath
exCon$projResultPath <- file.path(repoDir, "result")
exCon$experimentPath <- file.path(exCon$projResultPath, exCon$resultMidfix,
                                  exCon$experiment)
## Task folders keep their name (or taskFolder) under the new experiment path.
exCon$taskPathS <- setNames(
    file.path(exCon$experimentPath,
              substring(exCon$taskPathS, nchar(oncinfoExperimentPath) + 2)),
    names(exCon$taskPathS))
log_info("Data folder:    ", exCon$datasetPath)
log_info("Results folder: ", exCon$experimentPath)

## Settings:
paramsCom <- exCon$params$common
set.seed(paramsCom$seed)

## Paths and files:
dataPath <- file.path(exCon$datasetPath)
experimentPath <- file.path(exCon$experimentPath)
dir.create(experimentPath, recursive=TRUE, showWarnings=FALSE)

## Input file: downloaded if missing and its link is known, and checked
## against its md5 if known (see rawFiles in application.yaml).
if(!is.null(paramsCom$rawFile))
    getInputData(dataDir=dataPath, fileName=paramsCom$rawFile,
                 sources=exCon$dataset$rawFiles)
