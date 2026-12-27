#' @keywords internal
`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

#' @keywords internal
.is_windows <- function() identical(.Platform$OS.type, "windows")

# Session cache: tool discovery, versions, --help text, thread counts.
# Cleared automatically when the R session ends (or by `refresh = TRUE`).
#' @keywords internal
.cache <- new.env(parent = emptyenv())

#' @keywords internal
.key <- function(..., distro = NULL) {
  paste(c(..., distro %||% getOption("sashimi.distro") %||% "default"), collapse = "::")
}

#' @keywords internal
.now <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

#' @keywords internal
.fmt_secs <- function(s) {
  s <- round(s)
  sprintf("%dh %02dm %02ds", s %/% 3600, (s %% 3600) %/% 60, s %% 60)
}

# POSIX single-quote a string for the generated bash scripts.
#' @keywords internal
.sq <- function(x) shQuote(x, type = "sh")

#' @keywords internal
.nat <- function(path) normalizePath(path, winslash = "/", mustWork = TRUE)

#' @keywords internal
.default_threads <- function() {
  n <- parallel::detectCores(logical = FALSE)
  if (is.na(n) || n < 1) n <- parallel::detectCores(logical = TRUE)
  if (is.na(n) || n < 1) n <- 1L
  as.integer(n)
}

# Threads available to the *tool* (i.e. inside WSL when running through WSL,
# where `nproc` already honours a `processors=` cap in .wslconfig). One thread
# is left free on machines with >= 4 so RStudio stays responsive. Override
# with options(sashimi.threads = N).
#' @keywords internal
.available_threads <- function(mode = "native", distro = NULL) {
  opt <- getOption("sashimi.threads")
  if (!is.null(opt)) return(max(1L, as.integer(opt)))

  key <- .key("threads", mode, distro = distro)
  if (exists(key, envir = .cache, inherits = FALSE)) return(get(key, envir = .cache))

  n <- NA_integer_
  if (identical(mode, "wsl")) {
    r <- tryCatch(run_wsl("nproc", distro = distro, quiet = TRUE, check = FALSE),
                  error = function(e) NULL)
    if (!is.null(r) && isTRUE(r$status == 0) && length(r$output) > 0) {
      n <- suppressWarnings(as.integer(trimws(r$output[1])))
    }
  }
  if (is.na(n)) n <- .default_threads()
  n <- as.integer(if (n >= 4L) n - 1L else n)
  assign(key, n, envir = .cache)
  n
}

#' @keywords internal
.resolve_threads <- function(threads, sf, distro = NULL) {
  if (is.null(threads)) return(.available_threads(sf$mode, distro))
  threads <- suppressWarnings(as.integer(threads))
  if (length(threads) != 1 || is.na(threads) || threads < 1) {
    stop("`threads` must be a single positive integer (or NULL for automatic).", call. = FALSE)
  }
  threads
}

# Split the machine's threads between `workers` concurrent jobs.
#' @keywords internal
.plan_parallel <- function(n_jobs, workers = 1L, threads = NULL, total) {
  if (identical(workers, "auto")) {
    # ~6 threads per job: mapping scales to that, while single-threaded steps
    # (e.g. alevin-fry generate-permit-list) of one sample overlap with the
    # mapping of the next. Mind your RAM: each job loads its own index copy.
    workers <- max(1L, min(as.integer(n_jobs), as.integer(total) %/% 6L))
  }
  workers <- suppressWarnings(as.integer(workers))
  if (length(workers) != 1 || is.na(workers) || workers < 1) {
    stop("`workers` must be a single positive integer.", call. = FALSE)
  }
  workers <- max(1L, min(workers, as.integer(n_jobs)))
  if (is.null(threads)) {
    threads <- max(1L, total %/% workers)
  } else {
    threads <- as.integer(threads)
    if (workers * threads > total) {
      warning(sprintf(
        "workers (%d) x threads (%d) = %d exceeds the %d threads available; the jobs will compete for CPU.",
        workers, threads, workers * threads, total), call. = FALSE)
    }
  }
  list(workers = workers, threads = as.integer(threads))
}

#' @keywords internal
.write_meta <- function(path, ...) {
  fields <- list(...)
  df <- as.data.frame(lapply(fields, as.character), stringsAsFactors = FALSE)
  tryCatch(write.dcf(df, file = path), error = function(e) invisible(NULL))
}

#' @keywords internal
.read_meta <- function(path) {
  if (!file.exists(path)) return(NULL)
  tryCatch({
    m <- read.dcf(path)
    x <- as.character(m[1, ])
    names(x) <- colnames(m)
    as.list(x)
  }, error = function(e) NULL)
}

#' @keywords internal
.major <- function(v) suppressWarnings(as.integer(sub("\\..*$", "", v)))
