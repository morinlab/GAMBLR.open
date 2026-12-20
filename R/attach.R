GAMBLR.core <- c("GAMBLR.data", "GAMBLR.helpers", "GAMBLR.utils", "GAMBLR.viz", "GAMBLR.predict")

# GAMBLR.predict is suggested rather than imported. GAMBLR.open never calls it -- there is no import() of it in
# NAMESPACE and no GAMBLR.predict:: anywhere in R/; it appears here only so that library(GAMBLR.open) attaches it
# for convenience. As an Import it more than doubled the install: 67 packages to 158, the extra 91 being shiny,
# plotly, DT, bslib, caret, randomForest, uwot and the rest of an interactive-app and ML stack, and it added
# cmake, pandoc, libssl-dev and libcurl4-openssl-dev to the system requirements. On a host serving only source
# builds that can fail outright, taking GAMBLR.open down with it. It is still attached whenever it is present, so
# nothing changes for anyone who has it.
GAMBLR.suggested <- "GAMBLR.predict"

# Only the suggested members may be absent. The rest are Imports, so a missing one is a broken installation and
# library() should say so rather than have it skipped silently.
GAMBLR.core_available <- function() {
    installed <- nzchar(vapply(GAMBLR.suggested, function(pkg) system.file(package = pkg), character(1)))
    setdiff(GAMBLR.core, GAMBLR.suggested[!installed])
}

GAMBLR.core_absent <- function() {
    setdiff(GAMBLR.core, GAMBLR.core_available())
}

GAMBLR.core_unloaded <- function() {
    available <- GAMBLR.core_available()
    available[!paste0("package:", available) %in% search()]
}

# Attach the package from the same package library it was loaded from before
GAMBLR.same_library <- function(pkg) {
    loc <- if (pkg %in% loadedNamespaces()) dirname(getNamespaceInfo(pkg, "path"))
    library(pkg, lib.loc = loc, character.only = TRUE, warn.conflicts = FALSE)
}

GAMBLR_attach <- function() {
    to_load <- GAMBLR.core_unloaded()

    suppressPackageStartupMessages(
        lapply(to_load, GAMBLR.same_library)
    )

    invisible(to_load)
}

GAMBLR_attach_message <- function(to_load) {
    if (length(to_load) == 0) {
        return(NULL)
    }

    header <- cli::rule(
        left = cli::style_bold("Welcome GAMBLer! Attaching open GAMBLR packages"),
        right = paste0("GAMBLR.open ", package_version_h("GAMBLR.open"))
    )

    to_load <- sort(to_load)
    versions <- vapply(to_load, package_version_h, character(1))

    packages <- paste0(
        cli::col_green(cli::symbol$tick), " ", cli::col_yellow(format(to_load)), " ",
        cli::ansi_align(versions, max(cli::ansi_nchar(versions)))
    )

    if (length(packages) %% 2 == 1) {
        packages <- append(packages, "")
    }
    col1 <- seq_len(length(packages) / 2)
    info <- paste0(packages[col1], "     ", packages[-col1])

    # Say so when a suggested package is missing, rather than leaving its functions to fail later with
    # "could not find function"
    absent <- GAMBLR.core_absent()
    footer <- if (length(absent)) {
        paste0("\n", cli::col_grey(paste0(
            cli::symbol$info, " not installed: ", paste(sort(absent), collapse = ", "),
            " (suggested, not required). Install with pak::pkg_install(\"morinlab/",
            sort(absent)[1], "\") if you need ", if (length(absent) == 1) "it" else "them", "."
        )))
    } else {
        ""
    }

    paste0(header, "\n", paste(info, collapse = "\n"), footer)
}

package_version_h <- function(pkg) {
    highlight_version(utils::packageVersion(pkg))
}

highlight_version <- function(x) {
    x <- as.character(x)

    is_dev <- function(x) {
        x <- suppressWarnings(as.numeric(x))
        !is.na(x) & x >= 9000
    }

    pieces <- strsplit(x, ".", fixed = TRUE)
    pieces <- lapply(pieces, function(x) ifelse(is_dev(x), cli::col_red(x), cli::col_blue(x)))
    vapply(pieces, paste, collapse = ".", FUN.VALUE = character(1))
}

inform_startup <- function(msg, ...) {
    if (is.null(msg)) {
        return()
    }

    rlang::inform(msg, ..., class = "packageStartupMessage")
}

.onAttach <- function(...) {
    if (!isTRUE(getOption("GAMBLR.open.shown_startup_msg"))) {
        attached <- GAMBLR_attach()
        inform_startup(GAMBLR_attach_message(attached))
        logo_lines = paste(c(
          "",
          r"{  /$$$$$$     /$$$$$$    /$$      /$$   /$$$$$$$    /$$        .:::::::    }" ,
          r"{ /$$__  $$   /$$__  $$  | $$$    /$$$  | $$__  $$  | $$        .::    .::  }" ,
          r"{| $$  \__/  | $$  \ $$  | $$$$  /$$$$  | $$  \ $$  | $$        .::    .::  }" ,
          r"{| $$ /$$$$  | $$$$$$$$  | $$ $$/$$ $$  | $$$$$$$   | $$        .: .::      }" ,
          r"{| $$|_  $$  | $$__  $$  | $$  $$$| $$  | $$__  $$  | $$        .::  .::    }" ,
          r"{| $$  \ $$  | $$  | $$  | $$\  $ | $$  | $$  \ $$  | $$        .::    .::  }" ,
          r"{|  $$$$$$/  | $$  | $$  | $$ \/  | $$  | $$$$$$$/  | $$$$$$$$  .::      .::}" ,
          r"{ \______/   |__/  |__/  |__/     |__/  |_______/   |________/}",
          r"{ ~GENOMIC~~~~~~~~~~~~~OF~~~~~~~~~~~~~~~~~B-CELL~~~~~~~~~~~~~~~~~~IN~~~~~~}",
          r"{ ~~~~~~~~~~~~ANALYSIS~~~~~~MATURE~~~~~~~~~~~~~~~~~~~LYMPHOMAS~~~~~~~~~~R~}",
          ""),collpse="\n")
        packageStartupMessage(logo_lines)
        options(GAMBLR.open.shown_startup_msg = TRUE)
    }
}
