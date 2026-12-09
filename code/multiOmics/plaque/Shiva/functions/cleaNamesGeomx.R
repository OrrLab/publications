cleaNamesGeomx <- function(n1) {
    ##Shiva wrote this function to clean the protein/gene names.
    ##2026-03-13
    ##n1: vector of characters
    n1 <- gsub("\\s*\\+$", "_pos", n1)
    n1 <- gsub("\\s*-$", "_neg", n1)
    
    ## Replace all other separators
    n1 <- gsub("[^A-Za-z0-9]+", "_", n1)
    
    ## Clean up
    n1 <- gsub("_+", "_", n1)
    n1 <- gsub("^_|_$", "", n1)
    
    return(n1)
}
