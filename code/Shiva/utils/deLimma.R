## Copied unchanged from BiggSeq 0.8.0 (R/deLimma.R), by Mohsen S. Tabar.
## License: GPL (>= 3). 

#' Shiva wrote this function to apply DE using Limma pipeline based
#' on different conditions.
#' The functions performs all pairwise comparisons for a given
#' variable.
#' This script is written based on GeoMx
#' project, please modify it if you are working with any condition not
#' listed in this function
#' 2024-06-10
#' @param target a dataframe with rows as cells, AOI, etc. and columns
#' are clinical data including different variables, e.g. Case, Age, AT8, etc.
#' @param exprsn a dataframe of gene or protein expressions. Rows are gene
#' and columns corresponds to target rows which are cells, AOI, etc.
#' @param mainVar main variable to perform DE based on. This should be
#' a the name of a column in target.
#' @param confounds vector of confounding variables. This should be a
#' the name of a columns in target.
#' @param adjMethod p-value adjustment menthod uses in toptable() for
#' DE genes.
#' @param pvalue a threshold for pvalue significance.
#' @return a list containing DE results.
#'
#' @export
#'

deLimma <- function(target, exprsn, mainVar, confounds=NULL, batch=NULL,
                    adjMethod="BH", savePath=NULL, pvalue=0.01,
                    precomputed_dupcor=NULL, 
                    lfcThreshold=NULL){
    results <- list()
    target[, mainVar] <- factor(target[, mainVar])

    if (!is.null(confounds)) {
        for (v1 in confounds) {
            if (is.character(target[,v1]) || is.factor(target[, v1])) {
                ##^either a character or already a factor
                target[, v1] <- factor(target[, v1])
            }
        }
    }

    ## Construct the formula for the design matrix
    if (!is.null(confounds)) {
        conForm <- paste("+", paste(confounds, collapse = "+"))
        ## ^confounding formula
    } else {
        conForm <- ""
    }

    formula1 <- as.formula(paste("~0 +", mainVar, conForm))

    design1 <- model.matrix(formula1, data=target)
    mainVarCols <- grep(paste0("^", mainVar), colnames(design1))
    colnames(design1)[mainVarCols] <- gsub(paste0(mainVar, ""), "",
                                           colnames(design1)[mainVarCols])
    ##colnames(design1) <- gsub(paste0(mainVar,""), "",
    ##colnames(design1))
    ##print(design1[1:3, 1:5])
    colnames(design1) <- gsub("-", "_", colnames(design1))
    ## Create contrasts based on the levels of the main variable
    varLevels <- levels(target[, mainVar])
    results[["levels"]] <- varLevels
    log_info("Levels of ", mainVar, " are ", paste0(varLevels,
                                                    collapse=","))
    if(!is.null(batch)){
        log_info("Removing batch effects...")
        log_info("Estimating intra-", batch,
                 " correlation via duplicateCorrelation...")
        blockVec <- target[, batch]
        if (!is.null(precomputed_dupcor)) {
            # Use what was already computed — don't redo it
            dupcor <- precomputed_dupcor
        } else {
        ## duplicateCorrelation requires the same design and block
            dupcor <- duplicateCorrelation(exprsn, design=design1,
                                           block=blockVec)
        }
        
        log_info("Consensus intra-", batch,
                 " correlation: ", round(dupcor$consensus, 4))
        ## Return dupcor so performDE can reuse it for removeBatchEffect
        results[["dupcor"]] <- dupcor
 
        fit1 <- lmFit(exprsn, design1, block=blockVec,
                      correlation=dupcor$consensus)
         } else {
        log_info("No random effect specified — fitting fixed effects only.")
        results[["dupcor"]] <- NULL
        fit1 <- lmFit(exprsn, design1)
    }
       
    
    ## Create pairwise contrast list
    contrastsList <- combn(x=varLevels, m=2,
                           function(x) paste(x[1], "-", x[2]),
                           simplify=TRUE) ##if FALSE, returns a list

    contrastNames <- gsub("-", "vs", contrastsList)
    contrastsMat <- makeContrasts(contrasts=setNames(contrastsList,
                                                     contrastNames),
                                  levels=design1)

    log_info("Performing DE for contrasts: ")
    print(contrastsList)

    ## fit the linear model
    ##fit1 <- lmFit(exprsn, design1)
    contFit <- contrasts.fit(fit1, contrastsMat)
    fit2 <- eBayes(contFit, trend=TRUE)
    ## Get top differentially expressed genes for each contrast,
    for(c1 in seq_along(contrastNames)){
        c2 <- gsub(" ", "", contrastNames[c1])

        ## comparisons names
        splitCont <- strsplit(c2, "vs")[[1]]
        comparisons <- c(splitCont[1], splitCont[2])
        results[["deRes"]][[c2]] <- list(comparisons=comparisons)

        log_info("Finding top DE genes for  ", c2)
        top <- topTable(fit2, coef=c1, number=Inf,
                        adjust.method=adjMethod)
        results[["deRes"]][[c2]][["all"]] <- top
        sig <- top[top[, "adj.P.Val"] < pvalue, ]
        if (!is.null(lfcThreshold) && lfcThreshold > 0) {
            sig <- sig[abs(sig[, "logFC"]) >= lfcThreshold, , drop = FALSE]
            log_info("LFC filter applied: |logFC| >= ", lfcThreshold,
                     " — ", nrow(sig), " features pass both filters")
        }
        if (nrow(sig) > 0) {
            results[["deRes"]][[c2]][["sig"]] <- sig
        } else {
            log_info("No significant DE genes found based on pvalue threshold of ",
                     pvalue)
            results[["deRes"]][[c2]][["sig"]] <- NULL
        }

        if(!is.null(savePath)){
            csvFile <- file.path(savePath, paste0(c2, ".csv"))
            write.csv(results[["deRes"]][[c2]][["all"]], file=csvFile)
            log_info("DE results were saved in: ", csvFile)
        }
    }

    return(results)

}
