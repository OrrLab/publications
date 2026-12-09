## Shiva 2023-09-06

#' Chooses from a list of options
#'
#' This function can takes input of multiple values(e.g.tasks,
#' experiments, gene lists, etc.) and asks the user and sets the value
#' of interest.
#'
#' @param sep In case of multiple input, how to separate them. The deafult is ','
#' @param what name of your input, e.g. 'task', or 'experiment'
#' @param optionIn a vector of size one or more of your currently chosen options of
#'     interest, e.g., 'tasks', or 'experiment'
#' @param allOptions  a vector of all options. E.g, tasksAll, or experimentsAll
#' @param doAllowMultiple  logical. Used when you want to run your
#'     pipeline with >1 optionIn at the same time.
#' @returns Selects and sets your option of interest. See the setExperiment() example.
#'
#' @import cli
#'
#' @export
#'

chooseFrom <- function(what, allOptions=NULL, optionIn=NULL, sep=",",
                       doAllowMultiple=FALSE, doAllowNone=TRUE,
                       doListOptions=TRUE) {

    .printMsg <- function(...) { message(...) }
    .infoMsg <- function(...) { message(cli::col_cyan(...)) }
    .errorMsg <- function(...) { message(cli::col_red(...)) }
    .linesep <- function() { .printMsg(rep("*", cli::console_width())) }

    if (doAllowNone) {
        allOptions <- unique(c("none", allOptions))
    } else {
        if ("none" %in% allOptions)
            stop("none is not allowed in allOptions!")
    }
    allOp <- paste(seq_along(allOptions)-1, allOptions, sep = ". ")

    noneInd <- which(allOptions=="none")

    ## Listing options:
    if (doListOptions) {
        .linesep()
        .linesep()
        .printMsg("All possible ", what, "s include:")
        .printMsg(cli::col_blue(cli::ansi_columns(allOp)))
        .linesep()
        ## Special cases:
        if (doAllowMultiple) {
            .infoMsg("If you want to select more than one ", what, ", ",
                     " use '", sep, "' to separate two ", what, "s.")
            .infoMsg("If you want to choose all ", what, "s, ",
                     "type 'ALL' or 'a'.")
        }
        .infoMsg("If you want to choose the last ", what, ", ",
                 "type 'LAST' or 'l'.")
        if ("none" %in% allOptions) {
            .infoMsg("If you do not need to choose any of ", what, "s, ",
                     "type 'none', 'n', or '", noneInd-1, "'")
        }
    }

    ## Updating options because optionIn was not NULL:
    if (!is.null(optionIn)) {
        .linesep()
        .printMsg("The current ", what, " set includes: ",
                  cli::col_green(paste(optionIn, collapse=sep)))

        ## Exclude non valid optionIn
        optionIn <- allOptions[allOptions %in% optionIn]
        if (length(optionIn) == 0) {
            .errorMsg("None of current ", what, "s is valid.")
            setNewWhat <- "y"
        } else {
            setNewWhat <- "not important"
        }
        while (!setNewWhat %in% c("y", "n")) {
            setNewWhat <- readline(paste0('Update ', what, ' (y/n)? '))
        }
        if (setNewWhat == "y") {
            chosen <- chooseFrom(what=what, allOptions=allOptions, optionIn=NULL, sep=sep,
                                 doAllowMultiple=doAllowMultiple, doAllowNone=doAllowNone,
                                 doListOptions=FALSE)
            return(chosen)
        }
        if (setNewWhat == "n") {
            .printMsg(what, "s not changed!")
        }
    } else {
        .printMsg("Please choose a ", what, " from the list using the corresponding number.")
    }

    ## Choosing options:
    while (length(optionIn) == 0) {
        read <- readline(paste0('Choose ', what, ': '))
        read <- unlist(strsplit(x=read, split=sep))
        if (!doAllowMultiple & length(read) > 1) {
            .errorMsg("Choosing multiple ", what,
                      "s are not allowed unless you set doAllowMultiple to TRUE.")
            next
        }
        if (any(c("none", "n") %in% read)) {
            .printMsg("No ", what, " is chosen.")
            optionIn <-  "none"
            next
        }
        if (any(c("ALL", "a") %in% read) & doAllowMultiple) {
            .printMsg("All ", what, "s are chosen.")
            optionIn <- allOptions[-noneInd]
            next
        }
        if (any(c("LAST", "l") %in% read)) {
            optionIn <- rev(allOptions)[1]
            next
        }
        ## Choosing based on numbers:
        validSelections <- intersect(as.integer(read)+1, seq_along(allOptions))
        if (length(validSelections) > 0) {
            optionIn <- allOptions[validSelections]
        } else {
            .errorMsg("Invalid selection. Please enter a valid number.")
        }
    }

    ## Output:
    .linesep()
    .printMsg(what, " set to: ")
    .printMsg(paste(optionIn, collapse=", "))
    .linesep()

    return(optionIn)
}
