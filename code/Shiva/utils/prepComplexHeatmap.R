## Copied unchanged from BiggSeq 0.8.0 (R/prepComplexHeatmap.R), by Mohsen S. Tabar.
## License: GPL (>= 3). 

#' Shiva wrote this function to prepare the target and DE results for
#' de.complexHeatmap()
#' 2024-06-10.
#' @param target a dataframe with rows as cells, AOI, etc. and columns
#' are clinical data including different variables, e.g. Case, Age,
#' AT8, etc.
#' @param mainVar main variable you performed DE on. This
#' should be a the name of a column in target.
#' @param comparison the level of mainVar the user wish to
#' visualize. This can be retrieved from the output of
#' deLimma().Example: > de <- deLimma(...);
#' de[['deRes']][[n1]][["comparisons"]]
#' @param sig dataframe of significant DE genes. It should at least
#' include two columns of adj.P.Val and logFC.
#' @return a list including the sorted target, a named vector for
#' adjusted pvalues, and a named vector for log fold changes.
#'
#' @export
#'

prepComplexHeatmap <- function(target, mainVar, comparison, sig){
    log_info("Preparing the target and sig dataframes for complex heatmap...")
    prepHeat <- list()
    subTarget <- target[target[, mainVar] %in% comparison,]
    subSorTarget <- subTarget[order(subTarget[, mainVar]),]
    pvs <- sig[, "adj.P.Val"]
    ind0 <- which(pvs== 0)
    pvs[ind0] <- min(pvs[pvs!=0])
    logAdj <- log10(pvs)
    lfc <- sig[,"logFC"]
    names(logAdj) <- names(lfc) <- rownames(sig)
    pvAdj <- list(log10.adjusted.PV=logAdj)
    LFC <- list(LogFC=lfc)

    prepHeat[["subSorTarget"]] <- subSorTarget
    prepHeat[["pvs"]] <- pvAdj
    prepHeat[["lfc"]] <- LFC

    return(prepHeat)

}
