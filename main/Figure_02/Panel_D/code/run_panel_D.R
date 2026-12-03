#!/usr/bin/env Rscript
# Run the common A-D pipeline so panel order and shared styling stay synchronized.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_file <- normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE)
project_root <- dirname(dirname(dirname(script_file)))
shared_runner <- file.path(project_root, "code", "reproduce_current_figure2_AD.R")
if (!file.exists(shared_runner)) stop("Shared Figure 2 A-D runner is missing.")
status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(shared_runner))
if (is.null(status)) status <- 0L
quit(status = status)

