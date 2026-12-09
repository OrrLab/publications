## Habil, 2023-05-18.

#' Converts the given time to a character that can be safely used in a file name.
#' 
#' @param timeIn the output of Sys.time()
#'
#' @export
#'
time2char <- function(timeIn=Sys.time()){
    charOut <- gsub(timeIn, pattern=" |:", replacement="_")
    return(charOut)
}
