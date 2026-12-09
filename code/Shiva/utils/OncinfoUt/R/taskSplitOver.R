#' A helper to run a task multiple times on a grid of parameters.
#'
#' @param splitOverConfig A list which specifies the parameters that we want to make a grid on them.
#' Each item should be a named list which must have the following fields:
#' \describe{
#'   \item{paramName}{The name of the parameter.}
#'   \item{paramVals}{A vector (or convertible to a vector via `unlist`) of the values for this parameter.}
#' }
#' @param glueParams A named list. The names would be added as fields to the output list.
#' The returned values would be the result of the gluing on the values using the splitted parameters.
#' For example it can be `glueParams=list(outFileName="{method}_{threshold}.RData")`
#' when we are splitting over the two parameters `method` and `threshold`.
#'
#' @return A list which has `n_1 x ... x n_k` elements when we have `k` splitting parameters
#' and `n_i` distinct values for the parameter `i` for each `1<=i<=k`.
#' Each element is a named list which contains the parameters and their values.
#' Other names would be from the names of `glueParams`.
#'
#' @examples
#' splitOverConfig <- list(list(paramName="method", paramVals=c("Meth1", "Meth2")),
#'                         list(paramName="threshold", paramVals=c(1001, 99, 245)))
#' glueParams <- list(outFileName="{method}_{threshold}.RData",
#'                    outFolderName="M={method}/T={threshold}")
#' result <- taskSplitOver(splitOverConfig=splitOverConfig, glueParams=glueParams)
#' print(result[[1]])
#'
#' path1 <- "~/proj/alzheimer/result/experiment1"
#' for (p0 in result) {
#'   dir.create(file.path(path1, p0[['outFolderName']]))
#'   print(p0[['outFileName']])
#' }
#'
#'
#' @importFrom glue glue
#'
#' @export
#'
taskSplitOver <- function(splitOverConfig, glueParams=list()) {
    if (is.null(splitOverConfig)) {
        splitDF <- as.data.frame(matrix(nrow=1, ncol=0))
    } else {
        gridList <- list()
        for (splitOver in splitOverConfig) {
            theList <- list()
            theList[[splitOver[['paramName']]]] <- unlist(splitOver[['paramVals']])
            gridList <- c(gridList, theList)
        }
        splitDF <- expand.grid(gridList, stringsAsFactors=FALSE)
    }

    result <- list()
    for (i0 in seq(nrow(splitDF))) {
        res <- list()
        for (p0 in colnames(splitDF))
            res[[p0]] <- splitDF[i0, p0]
        for (glueParamName in names(glueParams)) {
            res[[glueParamName]] <- glue(glueParams[[glueParamName]], .envir=list2env(res))
        }
        result[[i0]] <- res
    }
    return(result)
}
