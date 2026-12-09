templateExperimentArguments <- function() {
    return(
        paste(paste0('--proj-base "', proj[['basePath']], '"'),
              paste0('--config-path "', file.path(scripts[['base']], scripts[['confPath']]), '"'),
              paste0('--experiment "', experiment, '"'),
              sep=" \\\n")
    )
}
