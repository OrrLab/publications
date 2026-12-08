## Copied unchanged from BiggSeq 0.8.0 (R/performDEs.R), by Mohsen S. Tabar.
## License: GPL (>= 3). 

#' Shiva wrote this function to perform DE on different subsets of
#' data. This function works as a wrapper for performDE() and uses
#' all the signatures of \code{\link{performDE()}} in addition to subsets.
#' 2024-06-10.
#' @param target a dataframe with rows as cells, AOI, etc. and columns
#' are clinical and meta data, e.g. Case, Disease, Age, AT8, etc.
#' @param exprsn a dataframe of gene or protein expressions. Rows are gene
#' and columns corresponds to rows of target which can be cells, AOI, etc.
#' @param mainVar main variable to perform DE based on. This should be
#' a the name of a column in target.
#' @param confounds vector of confounding variables. This should be
#' the name of one or more columns in target. The linear model will be
#' adjusted for these confounding variables.
#' @param batch the variable used for correcting and returning the
#' matrix of corrected values. This should be a the name of a column
#' in target.
#' @param subsets a named list. The name corresponds to a column in
#' target, and the value corresponds to values of that column you wish
#' to subset for.
#' @param ... all other inputs passed to
#' \code{\link[BiggSeq:performDE()]{performDE}}.
#' @return a list containing DE genes, corrected values, heatmap.
#'
#' @export
#'
performDEs <- function(target, exprsn, mainVar, confounds=NULL,
                       batch=NULL, savePath, subsets, ...){

    allResults <- list()
    combs <- expand.grid(subsets)
    print(combs)
    for (c1 in 1:nrow(combs)) {
        cond1 <- combs[c1, , drop=FALSE]
        target1 <- target
        for (col1 in colnames(cond1)) {
            log_info("Filtering based on ", col1, " for ",
                     paste(cond1[, col1]))
            target1 <- target1[target1[, col1] %in% cond1[, col1], ]
        }
        log_info("Dim of target is:")
        print(dim(target1))

        expData <- exprsn[, rownames(target1)]
        ## Create savePath based on cond1
        condVec <- unlist(cond1)
        condFolder <- paste0(condVec, collapse = "_")
        dePath <- file.path(savePath, condFolder)
        dir.create(dePath, showWarnings=FALSE, recursive=TRUE)
        pde <- performDE(target=target1, exprsn=expData, savePath=dePath,
                         mainVar=mainVar, batch=batch, confounds=confounds, ...)
        allResults[[condFolder]] <- pde
    }

    return(allResults)
}
