## Copied unchanged from BiggSeq 0.8.0 (R/performDE.R), by Mohsen S. Tabar.
## License: GPL (>= 3). 

#' Shiva wrote this function to perform DE analysis, save corrected
#' values, and make complex heatmap on any
#' continous,count, or single-cell data, 2024-06-10.
#' This script only includes continous data as of now, please include other
#' pipelines of DE within this function, if neccessary.
#' @param target a dataframe with rows as cells, AOI, etc. and columns
#' are clinical and meta data, e.g. Case, Disease, Age, AT8, etc.
#' @param exprsn a dataframe of gene or protein expressions. Rows are gene
#' and columns corresponds to rows of target which can be cells, AOI, etc.
#' Example:conditions <- list(BrainRegion=c("EC", "CA1"), Region=c("Center", "Ring"))
#' @param dataType can be "continous", "count", or "sc".
#' @param mainVar main variable to perform DE based on. This should be
#' a the name of a column in target.
#' @param confounds vector of confounding variables. This should be
#' the name of one or more columns in target. The linear model will be
#' adjusted for these confounding variables.
#' @param adjMethod p-value adjustment menthod uses in toptable() for
#' DE genes.
#' @param batch the variable used for correcting and returning the
#' matrix of corrected values. This should be a the name of a column
#' in target.
#' @param pvalue a threshold for pvalue significance.
#' @param legends a vector of legends to be included in the
#' heatmap. These should correspond to columns of target. The lengh of
#' this vector must be more than 1.
#' @return a list containing DE genes, corrected values, heatmap.
#'
#' @export
#'

performDE <- function(target, exprsn, dataType="continous", mainVar,
                      confounds=NULL, adjMethod="BH", lfcThreshold=NULL,
                      batch=NULL, pvalue, legends=NULL, precomputed_dupcor=NULL,
                      savePath){
    deResults <- list()

    if(!dataType %in% c("continous", "count", "sc"))
        stop("Please set your dataType to one of the continous, count, or sc!!")

    exprPlot <- exprsn
    if(dataType == "continous"){
        de <- deLimma(target=target, exprsn=exprsn,
                      mainVar=mainVar, confounds=confounds,
                      adjMethod=adjMethod, batch=batch,
                      savePath=savePath, pvalue=pvalue, lfcThreshold=lfcThreshold)
        deResults[["de"]] <- de
        ## Batch-correct expression for plotting — reuse dupcor from deLimma
        if(!is.null(batch)){
            log_info("Computing batch-corrected residuals for plotting...")
            conForm <- if (!is.null(confounds))
                           paste("+", paste(confounds, collapse = "+"))
                       else ""
            plotFormula <- as.formula(paste("~0 +", mainVar, conForm))
            plotDesign <- model.matrix(plotFormula, data=target)
            ## correctBatchEffect wraps removeBatchEffect
            ## Pass the dupcor consensus so the correlation structure is
            ## accounted for in the residuals as well
            rmBatch <- correctBatchEffect(target=target, mainVar=mainVar,
                                          confounds=confounds,
                                          exprsn=exprsn, batch=batch,
                                          dupcor=de[["dupcor"]], savePath=savePath)
            exprPlot <- rmBatch$residual
            deResults[["corrected"]] <- rmBatch
        }
    }

    ## Heatmap:
    if(!is.null(batch)){
        if(!is.null(legends)){
            for(n1 in names(de[['deRes']])){
                comps <- de[['deRes']][[n1]][["comparisons"]]
                log_info("Plotting the heatmap for ", n1)
                sig <- de[['deRes']][[n1]][["sig"]]

                if(length(sig) !=0){
                    prepHeat <- prepComplexHeatmap(target=target,
                                                   mainVar=mainVar,
                                                   comparison=comps, sig=sig)
                    deResults[["prepHeat"]] <- prepHeat
                    heatPath <- file.path(savePath, n1)
                    dir.create(heatPath, showWarnings=FALSE,
                               recursive=TRUE)
                    dch <- de.complexHeatmap(legends=legends,
                                             df=prepHeat[['subSorTarget']],
                                             exprsn=exprPlot,
                                             de=rownames(sig),
                                             rowAnnot1=prepHeat[['pvs']],
                                             rowAnnot2=prepHeat[['lfc']],
                                             savePath=heatPath)
                }
            }
        }

    }

    return(deResults)

}

