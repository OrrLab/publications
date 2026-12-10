#' Turn empty lists from a YAML file into NULL
#'
#' yaml::read_yaml() reads an empty YAML value such as `[]` or `{}` as an
#' empty list. This function walks a nested list and replaces every empty
#' list with NULL, so code can test settings with is.null(). It is applied
#' to the experiment configuration and to each task's parameters (settings.R,
#' runall.R).
#'
#' @param x1 a list (possibly nested), or any other value, which is returned
#'   unchanged.
#'
#' @return x1 with every empty list replaced by NULL.
#'
#' @export
cleanYaml <- function(x1) {
  if (is.list(x1)) {
    if (length(x1) == 0) {
      return(NULL)
    }
    return(lapply(x1, cleanYaml))
  }
  x1
}
