## Reproduces every R-generated result of Sun, Hudson et al. (plaque GeoMx
## multi-omics paper) from the input Excel file.
## Shiva, 2026-12-09.
##
## Usage, from anywhere:
##   source("<this folder>/reproduce_pipeline.R")    # from R or RStudio
##   Rscript <this folder>/reproduce_pipeline.R      # from a terminal
##
## It runs the paper's experiment (experiments/2026-12-08_reproduce_Sun.yaml,
## where every parameter is) with runall.R, without asking anything. Paths:
##   input    <this folder>/data/multiomics/Plaque-Multiomic-Data/Initial_Dataset_Updated_7-9-26.xlsx
##            (downloaded from GEO if missing, once its link is set in
##            application.yaml; checked against its md5 either way)
##   results  <publications folder>/result/plaque/2026-12-08_reproduce_Sun/<task>/
## Missing CRAN/Bioconductor packages are installed (libraries.R). The whole
## run takes about 15 minutes, most of it pathway analysis.

reproduceStart <- Sys.time()

## The paper's experiment and its tasks, in order. To rerun only some tasks,
## keep the earlier tasks' results and shorten this vector.
presetExperiment <- "2026-12-08_reproduce_Sun"
presetTasks <- c("prepRaw", "proteinPass1", "bioInfQc", "stabilityAudit",
                 "proteinPass2", "deProteome", "pathwayDe", "prepWTA",
                 "normalizationWta", "deWta", "summaryReport")

## logger prints the progress messages, so it is loaded first, with glue:
## logger only uses its glue formatter (which all the scripts expect) if glue
## is installed when logger is loaded.
for (pkg in c("glue", "logger"))
    if (!requireNamespace(pkg, quietly=TRUE))
        install.packages(pkg, repos="https://cloud.r-project.org")
library(logger)
log_formatter(formatter_glue)

## The folder of this script, whether it was sourced or run with Rscript.
.scriptDir <- function() {
    for (i in rev(seq_len(sys.nframe()))) {
        f <- sys.frame(i)$ofile
        if (!is.null(f)) return(dirname(normalizePath(f)))
    }
    fileArg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
    if (length(fileArg) > 0)
        return(dirname(normalizePath(sub("^--file=", "", fileArg[1]))))
    getwd()
}
pipelineDir <- .scriptDir()
log_info("Reproducing Sun, Hudson et al. from ", pipelineDir)

## runall.R reads its files relative to the working directory; the original
## one is restored at the end, and so is the interactive mode of runall.R.
oldWd <- setwd(pipelineDir)
tryCatch(source("runall.R"),
         finally={
             setwd(oldWd)
             rm(presetExperiment, presetTasks, envir=globalenv())
         })

writeLines(capture.output(sessionInfo()),
           file.path(experimentPath, "sessionInfo.txt"))
log_info("Done in ", format(round(Sys.time() - reproduceStart, 1)),
         ". Results: ", experimentPath)
