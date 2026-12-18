# The trained models of DAISIE_A_NN: where they are looked for and how they
# are downloaded (ported from BDR_nn_download_model() of package BDR).
#
# The trained models are not part of the package. Models trained by the
# developers are in the folder models/ of the repository on GitHub
# (https://github.com/rsetienne/DAISIE); the folder is in .Rbuildignore, so
# R CMD build leaves it out of the package. DAISIE_A_nn_download_model()
# copies one of them to the computer of the user, but only when the user asks
# for it:
#   * nothing is downloaded when the package is installed or loaded, in the
#     examples or in the tests;
#   * nothing is written to a folder that the user did not choose: the folder
#     is the argument `dest`, or the option `DAISIE.model_dir`, or, only in an
#     interactive session and only after a "yes", the user data folder of R
#     (tools::R_user_dir("DAISIE", "data"));
#   * in the default user folder, older versions of a model are removed when
#     a newer one is saved (a folder that the user chose is never cleaned);
#   * the file is first saved in a temporary file and compared with the md5
#     checksum stored in this package; only a file that agrees is kept;
#   * the address must start with https:// (or be a local folder or a file://
#     address, for a mirror or for tests); the file is fetched from
#     https://raw.githubusercontent.com/rsetienne/DAISIE/<branch>/models/<file>.
# Models for other layouts are trained with the chain in models/training and
# used with DAISIE_A_NN(model = <file>).

# ---- the list of the models that this version of the package knows --------
# `ref` is the branch under which the file is looked for first; if it is not
# found there, the branches in DA_nn_models_fallback_refs are tried. A file is
# kept only if its md5 agrees with the one in this list. After a production
# run, add a row: layout (the name of the layout), version, ref, file, md5,
# size.
DAISIE_A_nn_models <- function() {
  data.frame(layout = "n3_line_k2", version = "v1", ref = "develop",
             file = "DAISIE_A_NN_n3_line_k2_v1.rds",
             md5 = "6023dcb056b08884c5443ac5855af102",
             size = 5328448, stringsAsFactors = FALSE)
}
DA_nn_models_fallback_refs <- c("develop", "DAISIE_A")
DAISIE_A_nn_models_base_url <- function(ref) {
  paste0("https://raw.githubusercontent.com/rsetienne/DAISIE/", ref,
         "/models/")
}
DAISIE_A_nn_version_number <- function(v) as.integer(sub("^v", "", v))

# the folder in which DAISIE_A_NN looks for downloaded models: the option
# DAISIE.model_dir, or else the user data folder of R, or NULL
DAISIE_A_nn_model_dir <- function() {
  opt <- getOption("DAISIE.model_dir")
  if (!is.null(opt)) {
    if (!is.character(opt) || length(opt) != 1L || is.na(opt) ||
        !nzchar(opt)) {
      stop("The option 'DAISIE.model_dir' must be one folder name.",
           call. = FALSE)
    }
    return(path.expand(opt))
  }
  f <- get0("R_user_dir", envir = asNamespace("tools"), inherits = FALSE,
            mode = "function")
  if (is.null(f)) NULL else f("DAISIE", "data")
}

# the newest DAISIE_A_NN_<layout>_v<n>.rds in the folder `dir`; "" if none
DAISIE_A_nn_find_model <- function(layout_name, dir = DAISIE_A_nn_model_dir()) {
  if (is.null(dir) || !dir.exists(dir)) return("")
  pat <- paste0("^DAISIE_A_NN_", layout_name, "_v([0-9]+)\\.rds$")
  files <- list.files(dir, pattern = pat)
  if (!length(files)) return("")
  file.path(dir, files[which.max(as.integer(sub(pat, "\\1", files)))])
}

DAISIE_A_nn_no_model_message <- function(layout_name,
                                         dir = DAISIE_A_nn_model_dir()) {
  paste0("No trained model for the layout '", layout_name, "' was found",
         if (!is.null(dir)) paste0(" (folder searched: ", dir, ")") else "",
         ". The trained models are not part of the package. Download a model ",
         "with DAISIE_A_nn_download_model() if one exists for this layout ",
         "(see DAISIE_A_nn_models()), train one with the chain in ",
         "models/training of the DAISIE repository, or give the file of a ",
         "model with the argument 'model'.")
}

#' Download a trained DAISIE_A_NN model
#'
#' @description Copies a trained model of \code{\link{DAISIE_A_NN}()} from
#'   the DAISIE repository on GitHub to your computer, after you have asked
#'   for it, and checks it against the checksum stored in the package.
#'
#' @param layout The name of the layout (or a
#'   \code{\link{DAISIE_A_nn_layout}()}) of a model in the list of
#'   \code{DAISIE:::DAISIE_A_nn_models()}.
#' @param version The version of the trained model, such as \code{"v1"}.
#'   Default: the newest that this version of the package knows.
#' @param dest The folder in which the file is saved (made if it does not
#'   exist). Default: the folder of the option \code{DAISIE.model_dir} if it
#'   is set; otherwise \code{tools::R_user_dir("DAISIE", "data")}, but only in
#'   an interactive session and after you have answered yes.
#' @param overwrite Replace a file of the same name in \code{dest} that
#'   differs from the model of the package.
#' @param quiet If \code{TRUE}, no messages.
#' @param base_url The address of the folder with the model files: an address
#'   that starts with \code{https://} (or \code{file://}) or a local folder.
#'   Default: the folder \code{models} of
#'   \url{https://github.com/rsetienne/DAISIE} (first the branch of the list,
#'   then the branches \code{develop} and \code{DAISIE_A}).
#' @return The name of the saved file, invisibly.
#' @family DAISIE_A_NN
#' @export
#' @examples
#' \dontrun{
#' options(DAISIE.model_dir = file.path(tempdir(), "DAISIE_models"))
#' DAISIE_A_nn_download_model("n3_line_k2")
#' }
DAISIE_A_nn_download_model <- function(layout,
                                       version = NULL,
                                       dest = NULL,
                                       overwrite = FALSE,
                                       quiet = FALSE,
                                       base_url = NULL) {
  if (inherits(layout, "DAISIE_A_nn_layout")) layout <- layout$name
  reg <- DAISIE_A_nn_models()
  known_layouts <- unique(reg$layout)
  reg <- reg[reg$layout == layout, , drop = FALSE]
  if (!nrow(reg)) {
    stop("No trained model is known for the layout '", layout, "' (known: ",
         if (length(known_layouts)) paste(known_layouts, collapse = ", ") else
           "none", "). Train one with the chain in models/training.",
         call. = FALSE)
  }
  if (!is.null(version)) {
    known <- reg$version
    reg <- reg[reg$version == version, , drop = FALSE]
    if (!nrow(reg)) {
      stop("No model with version '", version, "' is known for the layout '",
           layout, "' (known: ", paste(known, collapse = ", "), ").",
           call. = FALSE)
    }
  }
  reg <- reg[which.max(DAISIE_A_nn_version_number(reg$version)), ,
             drop = FALSE]
  DAISIE_A_nn_download(reg, dest = dest, overwrite = overwrite, quiet = quiet,
                       base_url = base_url)
}

# the work of DAISIE_A_nn_download_model for one row `reg` of the list of
# models (separate, so that the tests can use their own list and answers)
DAISIE_A_nn_download <- function(reg, dest = NULL, overwrite = FALSE,
                                 quiet = FALSE, base_url = NULL,
                                 is_interactive = interactive(),
                                 ask = function(msg) {
                                   utils::askYesNo(msg, default = FALSE)
                                 },
                                 fetch = DAISIE_A_nn_fetch) {
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("'overwrite' must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(quiet) || length(quiet) != 1L || is.na(quiet)) {
    stop("'quiet' must be TRUE or FALSE", call. = FALSE)
  }
  default <- is.null(base_url)
  if (!default && (!is.character(base_url) || length(base_url) != 1L ||
                   is.na(base_url) || !nzchar(base_url))) {
    stop("'base_url' must be one address or folder name", call. = FALSE)
  }
  if (!default && grepl("^http://", base_url, ignore.case = TRUE)) {
    stop("'base_url' must start with https:// or be a local folder",
         call. = FALSE)
  }
  bases <- if (default) {
    DAISIE_A_nn_models_base_url(unique(c(reg$ref, DA_nn_models_fallback_refs)))
  } else {
    base_url
  }
  remote <- grepl("^(https|file)://", bases, ignore.case = TRUE)
  srcs <- ifelse(remote, paste0(sub("/+$", "", bases), "/", reg$file),
                 file.path(path.expand(bases), reg$file))
  src <- srcs[1]
  chosen <- !is.null(dest) || !is.null(getOption("DAISIE.model_dir"))
  if (!is.null(dest)) {
    if (!is.character(dest) || length(dest) != 1L || is.na(dest) ||
        !nzchar(dest)) {
      stop("'dest' must be one folder name", call. = FALSE)
    }
    dir <- path.expand(dest)
  } else {
    dir <- DAISIE_A_nn_model_dir()
  }
  if (is.null(dir)) {
    stop("The user data folder of R is not available: give 'dest'",
         call. = FALSE)
  }
  target <- file.path(dir, reg$file)
  if (file.exists(target) && !overwrite) {
    if (identical(unname(tools::md5sum(target)), reg$md5)) {
      if (!quiet) message("The model is already there: ", target)
      return(invisible(target))
    }
    stop("The file ", target, " exists but is not the model of this version ",
         "of the package (checksum differs); use overwrite = TRUE to replace ",
         "it", call. = FALSE)
  }
  if (!chosen) {
    if (!is_interactive) {
      stop("'dest' is not given and the option 'DAISIE.model_dir' is not set: ",
           "nothing is saved in your user folder without your consent. Give ",
           "a folder with 'dest'.", call. = FALSE)
    }
    yes <- ask(paste0("Download the trained model '", reg$file, "' (",
                      format(round(reg$size / 1e6, 1), nsmall = 1),
                      " MB) from\n  ", src, "\nand save it in\n  ", dir,
                      "\n(older versions of this model there are removed) ?"))
    if (!isTRUE(yes)) {
      stop("Cancelled: nothing was downloaded or saved", call. = FALSE)
    }
  }
  tmp <- tempfile("DAISIE_A_NN_model_", fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  problems <- character(0)
  wrong <- FALSE
  for (k in seq_along(srcs)) {
    if (!quiet) message("Getting ", reg$file, " from ", srcs[k], " ...")
    problem <- fetch(srcs[k], tmp, remote[k], quiet)
    if (is.null(problem) &&
        !identical(unname(tools::md5sum(tmp)), reg$md5)) {
      problem <- "the file is not the expected model (checksum differs)"
      wrong <- TRUE
    }
    if (is.null(problem)) {
      src <- srcs[k]
      break
    }
    problems <- c(problems, paste0(srcs[k], ": ", problem))
    unlink(tmp)
  }
  if (length(problems) == length(srcs)) {
    if (wrong) {
      stop("The file is not the expected model (checksum differs): it was ",
           "not saved. Tried: ", paste(problems, collapse = "; "),
           call. = FALSE)
    }
    stop("The model could not be downloaded. Tried: ",
         paste(problems, collapse = "; "), ". Check the internet connection; ",
         "you can also download the file by hand and give it to DAISIE_A_NN ",
         "with 'model =', or point 'base_url' to a folder that holds it.",
         call. = FALSE)
  }
  if (!dir.exists(dir) &&
      !dir.create(dir, recursive = TRUE, showWarnings = FALSE)) {
    stop("The folder ", dir, " could not be made", call. = FALSE)
  }
  if (!file.copy(tmp, target, overwrite = overwrite) ||
      !identical(unname(tools::md5sum(target)), reg$md5)) {
    if (file.exists(target) &&
        !identical(unname(tools::md5sum(target)), reg$md5)) {
      unlink(target)
    }
    stop("The model could not be saved in ", dir, call. = FALSE)
  }
  if (!chosen) {
    pat <- paste0("^DAISIE_A_NN_", reg$layout, "_v([0-9]+)\\.rds$")
    found <- list.files(dir, pattern = pat)
    older <- found[as.integer(sub(pat, "\\1", found)) <
                     DAISIE_A_nn_version_number(reg$version)]
    if (length(older)) {
      unlink(file.path(dir, older))
      if (!quiet) {
        message("Removed the older version(s) of this model: ",
                paste(older, collapse = ", "))
      }
    }
  }
  if (!quiet) {
    searched <- DAISIE_A_nn_model_dir()
    found_by_itself <- !is.null(searched) &&
      identical(normalizePath(dir, mustWork = FALSE),
                normalizePath(searched, mustWork = FALSE))
    message("Saved: ", target)
    if (!found_by_itself) {
      message("Use it with DAISIE_A_NN(datalist, model = \"", target,
              "\"), or set options(DAISIE.model_dir = \"", dir, "\").")
    }
  }
  invisible(target)
}

# copy or download `src` to `file`; NULL if it worked, else a description of
# what went wrong
DAISIE_A_nn_fetch <- function(src, file, remote, quiet = TRUE) {
  if (!remote) {
    if (!file.exists(src)) return(paste0("file not found: ", src))
    return(if (file.copy(src, file, overwrite = TRUE)) NULL else
      "the file could not be copied")
  }
  old <- options(timeout = max(600, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  warn <- character(0)
  res <- tryCatch(
    withCallingHandlers(
      utils::download.file(src, file, mode = "wb", quiet = quiet),
      warning = function(w) {
        warn <<- c(warn, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) e)
  warn <- warn[!grepl("downloaded length", warn, fixed = TRUE)]
  if (inherits(res, "error")) {
    return(paste(unique(c(conditionMessage(res), warn)), collapse = "; "))
  }
  if (!identical(as.integer(res), 0L) || !file.exists(file)) {
    return("the download did not finish")
  }
  NULL
}
