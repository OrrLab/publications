#' Geometric mean of the positive values
#'
#' @param x1 numeric vector (or something as.numeric() can convert).
#'
#' @return exp(mean(log(x))) over the values of x1 above 0; zeros and
#'   negative values are left out. 0 if no value is above 0.
#'
#' @export
geoMean <- function(x1) {
  x1 <- as.numeric(x1)
  x1 <- x1[x1 > 0]           ## exclude zeros for log stability
  if (length(x1) == 0) return(0)
  exp(mean(log(x1)))
}
