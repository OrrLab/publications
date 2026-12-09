cleanYaml <- function(x1) {
  if (is.list(x1)) {
    if (length(x1) == 0) {
      return(NULL)
    }
    return(lapply(x1, cleanYaml))
  }
  x1
}
