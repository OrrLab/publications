## Copied unchanged from BiggSeq 0.8.0, by Mohsen S. Tabar.
## License: GPL (>= 3).

#' Shiva wrote this function to correct for a batch effect.
#' This function returns the residuals of linear model,
#' which can be used for plotting purposes.
#' 2024-06-10.
#' @param target a dataframe with rows as cells, AOI, etc. and columns
#' are clinical data including different variables, e.g. Case, Age, AT8, etc.
#' @param exprsn a dataframe of gene or protein expressions. Rows are gene
#' and columns corresponds to target rows which are cells, AOI, etc.
#' @param mainVar main variable to perform DE based on. This should be
#' a the name of a column in target.
#' @param batch the variable used for correcting and returning the
#' matrix of corrected values. This should be a the name of a column
#' in target.
#' @return A list containing two elements: a matrix with corrected
#' values, and vector of batch
#'
#' @export
#'

correctBatchEffect <- function(target, exprsn, batch, mainVar,
                               savePath=NULL, confounds=NULL, dupcor=NULL){
    log_info("Removing the effect of ", batch)
    corrected <- list()
    batchVec <- droplevels(factor(target[, batch]))
    ## ~1 + preserves intercept so R drops one reference level per factor,
    ## ensuring full rank. Do NOT use ~0 + here — it causes rank deficiency
    ## when multiple fully-encoded factors are present.
    conForm   <- if (!is.null(confounds))
                     paste("+", paste(confounds, collapse = "+"))
                 else ""
    formula1 <- as.formula(paste("~1 +", mainVar, conForm))
    d1 <- as.matrix(model.matrix(formula1, data=target))
    ## This is wrong: ^NEVER USE INTERCEPT WHEN REMOVIGN BATCH, Shiva!
    ## removeBatchEffect forwards ... to lmFit, so correlation is accepted.
    if (!is.null(dupcor)) {
        log_info("Passing dupcor consensus correlation to removeBatchEffect: ",
                 round(dupcor$consensus, 4))
    residual <- removeBatchEffect(exprsn, batch=batchVec, design=d1,
                                  correlation=dupcor$consensus)
    } else{
        residual <- removeBatchEffect(exprsn, batch = batchVec,
                                      design = d1)
    }
    if(!is.null(savePath))
        save(residual, file=file.path(savePath, "residual.RData"))

    corrected[["residual"]] <- residual
    corrected[["batch"]] <- batchVec
    return(corrected)

    }
