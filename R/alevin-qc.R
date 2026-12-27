# alevinQC reports for alevin-fry output.

# Make sure an R package is available, installing it (CRAN or Bioconductor) when
# missing, according to options(sashimi.auto_install). The installer's
# messages go to a timestamped log in the salmon log directory.
#' @keywords internal
.ensure_r_pkg <- function(pkg, bioc = FALSE) {
  if (requireNamespace(pkg, quietly = TRUE)) return(invisible(TRUE))

  hint <- if (bioc) {
    sprintf('BiocManager::install("%s")', pkg)
  } else {
    sprintf('install.packages("%s")', pkg)
  }
  opt <- getOption("sashimi.auto_install", TRUE)
  if (isFALSE(opt)) {
    stop("The R package '", pkg, "' is required. Install it with ", hint,
         " (or set options(sashimi.auto_install = TRUE)).", call. = FALSE)
  }
  if (identical(opt, "ask")) {
    ans <- if (interactive()) utils::askYesNo(paste0("Install the R package '", pkg, "' now?"), default = TRUE) else FALSE
    if (!isTRUE(ans)) stop("The R package '", pkg, "' is required: ", hint, call. = FALSE)
  }

  log_file <- file.path(.log_dir(), format(Sys.time(), paste0("salmon_install_", pkg, "_%Y%m%d_%H%M%S.log")))
  message("Installing R package '", pkg, "' (log: ", log_file, ") ...")
  con <- file(log_file, open = "wt")
  sink(con, type = "message")
  on.exit({ sink(type = "message"); close(con) }, add = TRUE)
  writeLines(paste("# salmon R package install:", pkg, .now()), con)

  repos <- getOption("repos")
  if (is.null(repos) || any(repos == "@CRAN@")) repos <- c(CRAN = "https://cloud.r-project.org")
  tryCatch({
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) utils::install.packages("BiocManager", repos = repos)
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      utils::install.packages(pkg, repos = repos)
    }
  }, error = function(e) message("Installation error: ", conditionMessage(e)))

  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Could not install the R package '", pkg, "'. See ", log_file, "; install it manually with ", hint, call. = FALSE)
  }
  invisible(TRUE)
}

# Thin seam around alevinQC so tests can mock it.
#' @keywords internal
.call_alevinqc <- function(...) alevinQC::alevinFryQCReport(...)

# The alevinQC template ends with a `sessionInfo()` appendix. That call can fail
# for reasons unrelated to the data (for instance "$ operator is invalid for
# atomic vectors" when a package is loaded with devtools::load_all() and is not
# installed), and a failing chunk aborts the whole knit, losing the report. While
# the report is rendered, a shim earlier on the search path makes `sessionInfo()`
# return a short note instead of an error. It is removed again afterwards.
.safe_session_info <- function(..., fun = utils::sessionInfo) {
  tryCatch(fun(...), error = function(e) {
    paste0("sessionInfo() is not available here (", conditionMessage(e), ").")
  })
}

.with_safe_sessioninfo <- function(expr) {
  nm <- "salmon_sessioninfo_shield"
  shield <- new.env()
  shield$sessionInfo <- function(...) .safe_session_info(...)
  do.call("attach", list(shield, name = nm, warn.conflicts = FALSE))
  on.exit(if (nm %in% search()) detach(nm, character.only = TRUE), add = TRUE)
  force(expr)
}

#' alevinQC report for one alevin-fry sample
#'
#' Renders an [alevinQC](https://bioconductor.org/packages/alevinQC/) HTML
#' report (cell-calling plots, knee plot, mapping and UMI statistics) from the
#' output of [run_alevin_fry_pipeline()] / [run_alevin_fry_batch()]. The report
#' is produced by R itself on the Windows side, reading the files that WSL wrote
#' (no WSL call). `alevinQC` (Bioconductor) and `rmarkdown` are installed
#' automatically when missing (see `options(sashimi.auto_install)`); knitting
#' needs pandoc, which RStudio ships.
#'
#' @param quant_dir The `quant` directory of a sample (the permit-list and
#'   quantification output, as returned by the pipeline functions).
#' @param map_dir The piscem mapping directory; default `../map` next to
#'   `quant_dir`.
#' @param sample_id Name shown in the report; default: the sample directory name.
#' @param out_dir Where to write the HTML; default `../qc` next to `quant_dir`.
#' @param ... Further arguments for `alevinQC::alevinFryQCReport()`.
#' @return Invisibly, the path of the HTML report.
#' @export
run_alevin_qc <- function(quant_dir, map_dir = file.path(dirname(quant_dir), "map"),
                           sample_id = basename(dirname(.nat(quant_dir))),
                           out_dir = file.path(dirname(quant_dir), "qc"), ...) {
  .ensure_r_pkg("alevinQC", bioc = TRUE)
  .ensure_r_pkg("rmarkdown")
  quant_dir <- .nat(quant_dir)
  map_dir <- .nat(map_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_dir <- .nat(out_dir)
  out_file <- paste0(sample_id, "_alevinQC.html")

  message("alevinQC report for ", sample_id, " ...")
  .with_safe_sessioninfo(
    .call_alevinqc(mapDir = map_dir, permitDir = quant_dir, quantDir = quant_dir,
                   sampleId = sample_id, outputFile = out_file, outputDir = out_dir,
                   forceOverwrite = TRUE, ...))
  invisible(file.path(out_dir, out_file))
}

#' alevinQC reports for every sample of a batch
#'
#' Calls [run_alevin_qc()] for each element of `quant_dirs` (as returned by
#' [run_alevin_fry_batch()]). A sample whose report fails gives a warning and
#' `NA`; the others still run.
#'
#' @param quant_dirs Named character vector of quant directories.
#' @param out_dir Directory for all HTML reports (default: `qc` next to the
#'   first sample's directory's parent).
#' @param ... Passed to [run_alevin_qc()].
#' @return Invisibly, a named character vector of report paths (`NA` on failure).
#' @export
run_alevin_qc_batch <- function(quant_dirs, out_dir = NULL, ...) {
  nm <- names(quant_dirs) %||% basename(dirname(quant_dirs))
  out_dir <- out_dir %||% file.path(dirname(dirname(quant_dirs[[1]])), "qc")
  res <- vapply(seq_along(quant_dirs), function(i) {
    tryCatch(run_alevin_qc(quant_dirs[[i]], sample_id = nm[i], out_dir = out_dir, ...),
             error = function(e) {
               warning("alevinQC failed for ", nm[i], ": ", conditionMessage(e), call. = FALSE)
               NA_character_
             })
  }, character(1))
  names(res) <- nm
  invisible(res)
}
