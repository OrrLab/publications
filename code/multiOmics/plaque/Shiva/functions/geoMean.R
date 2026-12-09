geoMean <- function(x1) {
  x1 <- as.numeric(x1)
  x1 <- x1[x1 > 0]           ## exclude zeros for log stability
  if (length(x1) == 0) return(0)
  exp(mean(log(x1)))
}
