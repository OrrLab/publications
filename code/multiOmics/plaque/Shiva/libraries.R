print("Libraries...")

## Paths are relative to this folder (the working directory when runall.R
## runs), so the same file works in a git checkout and in an untarred bundle.
## functions/: helpers of this project, shared with AGBT, astrocyte, etc.
## ../../../Shiva/utils/: the OncinfoUt package source, the functions copied
## from BiggSeq 0.8.0 (BiggSeq is no longer loaded as a package), png helpers.
functionsDir <- "functions"
utilsDir <- file.path("..", "..", "..", "Shiva", "utils")

## Missing packages are installed from CRAN: a fresh R has no CRAN mirror set,
## and install.packages() then fails under Rscript. A mirror already set is kept.
if(is.na(getOption("repos")["CRAN"]) || getOption("repos")["CRAN"] == "@CRAN@")
    options(repos=c(getOption("repos")[names(getOption("repos")) != "CRAN"],
                    CRAN="https://cloud.r-project.org"))

## OncinfoUt: installed from its source folder when it is missing or older
## than that folder's version. install.packages() does not install a local
## package's dependencies, so its Imports (all on CRAN) are installed first.
oncinfoDir <- normalizePath(file.path(utilsDir, "OncinfoUt"))
oncinfoDesc <- read.dcf(file.path(oncinfoDir, "DESCRIPTION"),
                        fields=c("Version", "Imports"))
if(!requireNamespace("OncinfoUt", quietly=TRUE) ||
   packageVersion("OncinfoUt") < oncinfoDesc[1, "Version"]){
    oncinfoDeps <- trimws(sub("\\(.*", "",
                              strsplit(oncinfoDesc[1, "Imports"], ",")[[1]]))
    missingDeps <- oncinfoDeps[!vapply(oncinfoDeps, requireNamespace,
                                       logical(1), quietly=TRUE)]
    if(length(missingDeps) > 0)
        install.packages(missingDeps, repos="https://cloud.r-project.org")
    install.packages(oncinfoDir, repos=NULL, type="source")
}
library("OncinfoUt")

## DE functions copied from BiggSeq 0.8.0 (performDEs -> performDE -> deLimma,
## correctBatchEffect, prepComplexHeatmap, de.complexHeatmap) and the png
## helpers de.complexHeatmap uses.
for(f in c("performDEs", "performDE", "deLimma", "correctBatchEffect",
           "prepComplexHeatmap", "de.complexHeatmap", "png.if", "dev.off.if"))
    source(file.path(utilsDir, paste0(f, ".R")))

## This project's helper functions.
for(f in c("runPathwayAnalysis", "makeCorrPairsPlot", "makeVolcano",
           "normalizeGeoMxProtein", "buildSampleMap", "buildPrimaryColData",
           "buildGeoMxMAE", "buildGeoMxSE", "cleanYaml", "cleaNamesGeomx",
           "geoMean", "readDeFile", "getInputData", "selectInputFile"))
    source(file.path(functionsDir, paste0(f, ".R")))

## Libraries:
## Order matters: attaching
## MultiAssayExperiment early (as scater did before) lets dplyr mask IRanges /
## GenomicRanges (desc, setdiff, union, ...) and AnnotationDbi mask
## SummarizedExperiment, as in the old list. eBayes/topTable now come from
## limma (variancePartition, which masked them, is no longer attached).
called <- caLibraries(packages=c("logger", "beepr", "MultiAssayExperiment",
                                 "limma", "readxl", "ComplexHeatmap",
                                 "RColorBrewer", "SuperExactTest", "VennDiagram",
                                 "ReactomePA", "dplyr", "org.Hs.eg.db",
                                 "clusterProfiler", "circlize", "grid",
                                 "gprofiler2", "ggplot2", "openxlsx",
                                 "enrichplot", "glue"))
## The scripts' log messages need logger's glue formatter, which logger only
## picks by itself if glue was installed when logger was loaded.
log_formatter(formatter_glue)
## venn.diagram() otherwise writes a VennDiagram.<time>.log file into the
## working directory on every call.
futile.logger::flog.threshold(futile.logger::ERROR, name="VennDiagramLogger")
## Used only as pkg::fun(): installed if missing, not attached.
## pandoc (the R package) installs the pandoc program, which rmarkdown needs
## for the summary report, when the computer has none (summary_report.R).
called <- caLibraries(packages=c("GGally", "rlang", "tidyr", "tibble", "ggrepel",
                                 "scales", "rstatix", "stringr", "rmarkdown",
                                 "knitr", "ragg", "pandoc"),
                      doCalling=FALSE)
