#' Get a path in this package
#'
#' @param ... The path to be returned in this package.
#'
getResource <- function(...) {
    return(system.file(..., package=utils::packageName()))
}
