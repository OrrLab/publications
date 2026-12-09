#' A helper function to glue multiple strings using an environment from a list of parameters.
#'
#' @param params List containing the parameters of the task.
#' @param templates A single template (as a character) or list of templates (to be glued).
#' @param ... Other arguments besides `.env` to be passed to the glue function.
#'
#' @return A list (or a character) which is the result of glue on elements of `templateList`
#' using `params` and `functions` as the environment.
#'
#' @import glue
#'
#' @export
#'
glueStrings <- function(templates, params, functions=NULL, doStopOnErr=TRUE, ...) {
    ## Preparing glue environment
    glueEnv <- new.env(parent=baseenv())
    if (inherits(functions, "character")) {
        for (fnName in functions) {
            glueEnv[[fnName]] <- eval.parent(rlang::parse_expr(fnName))
            environment(glueEnv[[fnName]]) <- glueEnv
        }
    } else if (inherits(functions, "list")) {
        if (is.null(names(functions)))
            stop("'functions' must be a named list")
        for (fnName in names(functions)) {
            glueEnv[[fnName]] <- functions[[fnName]]
            environment(glueEnv[[fnName]]) <- glueEnv
        }
    } else if (!is.null(functions)) {
        stop("'functions' must be a character vector or a named list of functions")
    }
    list2env(params, envir=glueEnv)

    .glueOrError <- function(s0) {
        str <- glue::glue(s0, .envir=glueEnv, ...)
        if (length(str) == 0) {
            if (doStopOnErr)
                stop("Error in glue of the string ", s0)
            err0 <- glue::glue(s0, .envir=glueEnv, .null="**NULL**", ...)
            return(list(error=err0))
        }
        return(str)
    }

    if (inherits(templates, "list"))
        result <- lapply(templates, .glueOrError)
    else if (inherits(templates, "character"))
        result <- .glueOrError(templates)
    else
        stop("In function glueStrings, the 'templates' argument must be a list or character!")
    return(result)
}
