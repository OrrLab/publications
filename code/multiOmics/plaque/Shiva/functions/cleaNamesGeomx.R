#' Make GeoMx names safe to use as R names
#'
#' Shiva wrote this function to clean the protein/gene names and AOI names.
#' 2026-03-13
#' A trailing "+" becomes "_pos" and a trailing "-" becomes "_neg" (so that,
#' e.g., "CD45+" and "CD45-" stay different); then every run of other
#' characters that are not letters or digits becomes one "_", and "_" at
#' the start or end is removed. For example, "Amyloid-beta 1-42" becomes
#' "Amyloid_beta_1_42".
#'
#' @param n1 character vector of names.
#'
#' @return character vector of cleaned names, the same length as n1.
#'
#' @export
cleaNamesGeomx <- function(n1) {
    n1 <- gsub("\\s*\\+$", "_pos", n1)
    n1 <- gsub("\\s*-$", "_neg", n1)
    
    ## Replace all other separators
    n1 <- gsub("[^A-Za-z0-9]+", "_", n1)
    
    ## Clean up
    n1 <- gsub("_+", "_", n1)
    n1 <- gsub("^_|_$", "", n1)
    
    return(n1)
}
