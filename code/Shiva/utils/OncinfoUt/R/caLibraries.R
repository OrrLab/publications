## This function was originally located at alzheimer/code/Habil/utilities/call.libraries.R
## Mohsen, 2024-08-28, renamed this function from call.libraries().

#' Calls the packages after installing them if necessary.
#'
#' @param packages A character vector of the packages names.
#' @param verbose An integer determining the level of verbosity.
#' @param doMindGithub Set it to \code{FALSE} to install packages from GitHub if they are not
#' available from CRAN or Bioconductor without warning. If \code{TRUE}, the user needs to approve
#' the installation for each such package.
#' @param doCalling Logical or character indicating that actually call the packages.
#' Setting it to false, only tries to install non-installed packages.
#' Setting it to "notOnCluster", will call the packages only if you are not running on a known cluster (using whereAmI()).
#' @param ... Additional arguments passed to install.packages()
#' [in particular, use Ncpus=8 for faster installation of packages].
#'
#' @return A list of
#'   \item{required}{A Boolean vector named by the names of packages showing whether they could be called.}
#'   \item{ocp}{A character vector of the names of Oncinfo Common Packages.}
#'   \item{timeTaken}{The wall-time spent to run this function.}
#'
#' @export
#'
caLibraries <- function(packages=c("OncinfoPublished", "OncinfoGithub"), doMindGithub=TRUE, verbose=1, doCalling=TRUE, ...){

    ## packages:
    ##^Set to "OncinfoCommons" to install all common Oncinfo packages listed below.
    starTime <- Sys.time()
    if(verbose){
        print("Calling libraries started at:")
        print(starTime)
    }
    result <- list()
    packages <- unique(packages)


    ## List of Oncinfo common packages
    ## Please add new packages *** AT THE END *** of one of the lists below.
    ## List 1: ocPublished is the list of packages published in CRAN or Bioconductor:
    ocPublished <- c("BiocCheck",
                     "pheatmap", "matrixStats", "dplyr",
                     "Matrix", "SummarizedExperiment", "Pigengene",
                     "dendextend", "C50",
                     "beepr", "HelpersMG",
                     "crayon", ## To print in color.
                     "ggplot2", ##   geom_violin
                     "ggExtra", ## removeGrid
                     "ggforce",
                     "VennDiagram", "ComplexHeatmap", "pwr2",
                     "limma", "stringr", "SingleCellExperiment",
                     "readxl", "UpSetR", "caret", "SuperExactTest",
                     "minfi", "gplots", "TCGAbiolinks", "Rfast", "Homo.sapiens",
                     "getopt", "metap", "multilevelPSA", "aod", "arm",
                     "DESeq2", "edgeR", "GSA", "xcms", "fdrtool", "lars", "MAST",
                     "BiocParallel", "EnhancedVolcano",
                     "GGally", "GSEABase", "rsvd", "GEOquery",
                     "ChIPpeakAnno", "TxDb.Hsapiens.UCSC.hg19.knownGene",
                     "BSgenome.Hsapiens.UCSC.hg38",
                     "IlluminaHumanMethylation450kanno.ilmn12.hg19",
                     "hgu133plus2.db", "org.Hs.eg.db", "org.Mm.eg.db",
                     "EnsDb.Hsapiens.v75", "BSgenome.Hsapiens.UCSC.hg19",
                     "TxDb.Hsapiens.UCSC.hg38.knownGene", "VariantFiltering",
                     "SNPlocs.Hsapiens.dbSNP155.GRCh38",
                     "argparse", "logger", "configr", "tictoc", "ggthemes",
                     "genomation", "MotifDb", "universalmotif", "memes",
                     "DiffBind", "sesameData", "sesame", "maftools",
                     "biomaRt", "tokenizers", "qqman", "sqldf",
                     "tiledb", "glmnet", "devtools",
                     "M3C", "foreach", "doParallel", "Signac",
                     "BEDMatrix", "GENESIS", "SPAtest", "CompQuadForm", "survey",
                     "GWASTools", "vcfR", "SeqArray", "SeqVarTools", "data.table",
                     "GenomicRanges", "bumphunter",
                     "future", "promises",
                     "shiny", "shinyjs", "shinyWidgets", "shinyBS", "DT",
                     "sevenbridges", "CMplot", "glue",
                     ##Meghan's proteome analysis:
                     "e1071", "sas7bdat", "survival", "survminer",
                     "rcompanion", "WGCNA", "abind", "parallel",
                     "BSDA", "tidyr",
                     ##Mohsen's proteome analysis:
                     "irr", "lmerTest",
                     ##Shiva's dsp packages:
                     "readr", "gridExtra",
                     "knitr", "rmarkdown", "scales", "reshape2",
                     "ggcorrplot", "mclust", "viridis", "tradeSeq",
                     "ggsignif", "RColorBrewer", "Seurat",
                     "slingshot", "statmod",
                     ##deep:
                     "ExperimentHub",
                     "RecordLinkage", "scRNAseq", "vroom",
                     ## Competition
                     "xgboost", "DiagrammeR", "randomForest",
                     ## Mohsen 2024-05-21 replaced "SummarizedBenchmark" with "SummarizedExperiment"
                     ## due to the fact that it was not available for R 4.4 on mac
                     "SPACox",
                     "ggsurvfit",
                     "tidyverse",
                     "GenomicFeatures", "patchwork", "arrow",
                     "reticulate", "yaml",
                     "raster",
                     "openxlsx",
                     "reshape", "imager", "Biobase",
                     "liftOver", "rtracklayer", "Cairo", "forestplot",
                     "Biostrings", "VariantAnnotation",
                     ## Habil's spatial analysis:
                     "scater", "Seurat", "PRECAST",
                     ## Sognad's single cell analysis:
                     "tibble", "emdist")
    ocPublished <- unique(ocPublished)
    

    ## List 2: package2github is the list of packages NOT published in CRAN or Bioconductor.
    ## Names are package names and values are the urls or paths.
    package2github <- c("Giotto"="drieslab/Giotto@suite",
                        ## Mohsen, 2023-06-01 chose danielcoral over FanLiuLab because of a bug
                        ## regarding foreach in CGWAS.
                        "CGWAS"="danielcoral/CGWAS",
                        "dyno"="dynverse/dyno")


    ## Combine lists:
    ocp <- c(ocPublished, names(package2github))

    ##QC:
    if(any(duplicated(ocp))){
        print(ocp[duplicated(ocp)])
        stop("Duplicated package in the list of Oncinfo common packages!")
    }

    ## List of packages:
    if("OncinfoPublished" %in% packages){
        packages <- c(packages, ocPublished)
        packages <- unique(packages[-which(packages=="OncinfoPublished")])
    }
    if("OncinfoGithub" %in% packages){
        packages <- c(packages, names(package2github))
        packages <- unique(packages[-which(packages=="OncinfoGithub")])
    }
    ## All packages, even those on CRAN, can be installed using BiocManager:
    if (!requireNamespace("BiocManager", quietly=TRUE))
        install.packages("BiocManager")
    ## This function takes a package name
    ## and try to require it in case of doCalling=TRUE
    ## or check its existance only in case of doCalling=FALSE
    shouldBeInstalled <- function(p1) {
        calledSuccessfully <- FALSE
        if (doCalling == TRUE | (doCalling == "notOnCluster" & whereAmI()[['where']] == 'local'))
            calledSuccessfully <- require(p1, character.only=TRUE, quietly=TRUE)
        if (calledSuccessfully)
            return(FALSE)
        else
            return(system.file(package=p1)=="")
    }

    ## Install and call them:

    ## From Bioconductor:
    toBeInstalled <- NULL
    for(p1 in packages)
        if(shouldBeInstalled(p1) & p1!="arrow")
            toBeInstalled <- c(toBeInstalled, p1)
    if (!is.null(toBeInstalled)) {
        if(verbose)
            print(paste("Trying to install", paste0(toBeInstalled, collapse=", "), "using BiocManager ..."))
        try(BiocManager::install(toBeInstalled, ...))
    }

    ## From CRAN:
    toBeInstalled <- NULL
    for(p1 in packages)
        if(shouldBeInstalled(p1) & p1!="arrow")
            toBeInstalled <- c(toBeInstalled, p1)
    if (!is.null(toBeInstalled)) {
        if(verbose)
            print(paste("Trying to install", paste0(toBeInstalled, collapse=", "),
                        "using install.packages() ..."))
        install.packages(toBeInstalled, ...)
    }

    ## The arrow package is special:
    if (("arrow" %in% packages) && shouldBeInstalled("arrow")){
        ## According to https://arrow.apache.org/docs/7.0/r/articles/install.html
        Sys.setenv("NOT_CRAN"=TRUE)
        install.packages("arrow", ...)
        Sys.unsetenv("NOT_CRAN")
    }

    ## From Github:
    for(p1 in packages){
        if(shouldBeInstalled(p1) & p1 %in% names(package2github)){
            if(doMindGithub){
                y1 <- readline(paste("Are you sure", p1, "is not available on CRAN or Bioconductor",
                                    "(If y,Y, or yes, I try to install it from Github,",
                                    "which is NOT recommended unless we have to)? "))
                y1 <- tolower(substr(y1, 1, 1))
            } else {
                y1 <- "y"
            }
            if(y1 == "y"){
                print(paste("Installing ", p1, "using from Github ..."))
                devtools::install_github(package2github[p1], ...)
            }
        }
    }

    ## Final calling:
    required <- NULL
    for(p1 in packages){
        required[p1] <- !shouldBeInstalled(p1)
        if(! p1 %in% ocp)
            warning(p1, " package is not in the list of common Oncinfo packages. ",
                    "Please add it in the body of caLibraries.R")
    }
    timeTaken <- Sys.time()-starTime
    if(verbose){
        message(paste(sum(required), "out of", length(packages),
                      "unique packages were called successfully in:"))
        print(timeTaken)
    }
    result[["required"]] <- required
    result[["ocPublished"]] <- ocPublished
    result[["package2github"]] <- package2github
    result[["ocp"]] <- ocp
    result[["timeTaken"]] <- timeTaken
    return(result)
}
## Habil inacluded this function in the OncinfoUt package on 2023-05-23.
warning("Do not source the callLibraries() function directly! Instead use it through the OncinfoUt package.")
