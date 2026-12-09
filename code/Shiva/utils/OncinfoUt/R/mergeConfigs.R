mergeConfigs <- function(confLeft, confRight) {
    recursiveReplaceNull <- function(item) {
        if (is.null(item)) return(list())
        for (nm in names(item)) item[[nm]] <- recursiveReplaceNull(item[[nm]])
        return(item)
    }
    confLeft <- recursiveReplaceNull(confLeft)
    confRight <- recursiveReplaceNull(confRight)
    return(configr::config.list.merge(confLeft, confRight))
}
