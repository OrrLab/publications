## Copied unchanged from BiggSeq 0.8.0 (R/separate.R), by Mohsen S. Tabar.
## License: GPL (>= 3). 

#' Shiva, Habil, and Mohsen wrote this function on 2024-06-07 to parse
#' a vector of characters and returns a dataframe.
#'
#' @param input A character vector. Each element includes some fileds
#'     separated by \code{sep}.
#' @param sep The separator of different fields.
#' @param mapping A named character vector. Names will correspond to column
#'     names of the output dataframe. Each value is a regular
#'     expression used to identify the corresponding values from the
#'     \code{input}.
#' @param numeriCols An optional character vector. The corresponding
#'     columns of the output will become numeric.
#' @return A dataframe with columns corresponding to names of
#'     \code{mapping} and rows corresponding to \code{inpu}.
#'
#' @export
#'

separate <- function(input, sep=",", mapping, numeriCols=NULL){
    if(length(input)> 10000)
        warning("This function is not meant to be used for large data! Prepare for long running time or optimize me!!")

    ## Initialize
    results <- data.frame()

    for(i1 in input){
        fields <- unlist(strsplit(i1, sep))
        matchedFields <- list()
        for(column in names(mapping)){
            patrn <- mapping[column] ## pattern
            log_info("Finding matches for ", column, " based on ", patrn)
            matchedVals <- fields[grep(patrn, fields)]
            log_info(matchedVals)
            if(length(matchedVals) != 1){
                stop("Your vector at ", i1,
                     " does not have unique values matching for ", column, ": ",
                     paste(matchedVals, collapse="-"))
            }
            matchedFields[[column]] <- matchedVals
            if(column %in% numeriCols){
                log_info("Changing class of ", column, " to numeric...")
                matchedFields[[column]] <- as.numeric(matchedFields[[column]])
            }
        }
        tab1 <- data.frame(matchedFields)

        print(tab1)
        results <- rbind(results, tab1)
    }
    log_info("Adding rownames to dataframe")
    if(!is.null(names(input))){
        rownames(results) <- names(input)
    }else{
        rownames(results) <- input
    }
    return(results)


}
