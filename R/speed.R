# Speed helpers.
#
# Inside WSL, files on a Windows drive (/mnt/c/...) are served through a slow
# 9p bridge. Tools that load an index (salmon quant, piscem map-sc) read it
# with many small random accesses, which is where that bridge hurts most.
# The index is therefore copied once to WSL's own ext4 disk
# (~/.cache/sashimi/index/...) and the tool is pointed at the copy. Copies are
# refreshed when the source files change (cp -u). Disable with
# options(sashimi.stage_index = FALSE).

#' @keywords internal
.re_escape <- function(x) gsub("([.|()\\^{}+$*?\\[\\]\\\\])", "\\\\\\1", x, perl = TRUE)

# $HOME inside WSL (cached); NA if it cannot be read.
#' @keywords internal
.wsl_home <- function(mode, distro = NULL) {
  key <- .key("home", mode, distro = distro)
  if (exists(key, envir = .cache, inherits = FALSE)) return(get(key, envir = .cache))
  r <- tryCatch(
    .run_shell_script('echo "$HOME"', mode = mode, distro = distro, quiet = TRUE, check = FALSE),
    error = function(e) NULL)
  h <- NA_character_
  if (!is.null(r) && r$status == 0 && length(r$output) > 0) {
    h <- trimws(utils::tail(r$output, 1))
    if (!grepl("^/", h)) h <- NA_character_
  }
  assign(key, h, envir = .cache)
  h
}

# Path the tool should use for an index. `native` is the R-native path of the
# index directory (prefix = FALSE) or of the index prefix (prefix = TRUE).
# Returns the plain exec path unless a faster WSL-local copy applies.
#' @keywords internal
.stage_for_speed <- function(native, mode, distro = NULL, prefix = FALSE) {
  exec <- .to_exec_path(native, mode)
  if (!identical(mode, "wsl") || !isTRUE(getOption("sashimi.stage_index", TRUE)) ||
      !grepl("^/mnt/", exec)) return(exec)
  home <- .wsl_home(mode, distro)
  if (is.na(home)) return(exec)

  src_native <- if (prefix) dirname(native) else native
  files <- if (prefix) {
    list.files(src_native, pattern = paste0("^", .re_escape(basename(native))), full.names = TRUE)
  } else {
    list.files(src_native, recursive = TRUE, full.names = TRUE)
  }
  if (length(files) == 0) return(exec)
  mt <- max(as.numeric(file.mtime(files)), na.rm = TRUE)

  src_exec <- .to_exec_path(src_native, mode)
  dest <- paste0(home, "/.cache/sashimi/index/", gsub("[^A-Za-z0-9]+", "_", sub("^/mnt/", "", src_exec)))
  result <- if (prefix) paste0(dest, "/", basename(native)) else dest

  key <- .key("staged", src_exec, if (prefix) basename(native), mt, distro = distro)
  if (exists(key, envir = .cache, inherits = FALSE)) return(result)

  message("Copying the index to WSL's own disk for faster loading (refreshed only when it changes) ...")
  copy <- if (prefix) {
    paste0("cp -u ", .sq(src_exec), "/", .sq(basename(native)), "* ", .sq(dest), "/")
  } else {
    paste0("cp -ru ", .sq(src_exec), "/. ", .sq(dest), "/")
  }
  ok <- tryCatch({
    .run_shell_script(c(paste0("mkdir -p ", .sq(dest)), copy), mode = mode, distro = distro,
                      quiet = TRUE, what = "staging the index")
    TRUE
  }, error = function(e) {
    warning("Could not copy the index to WSL's disk (", conditionMessage(e),
            "); using it in place (slower).", call. = FALSE)
    FALSE
  })
  if (!ok) return(exec)
  assign(key, TRUE, envir = .cache)
  result
}

# Fast Matrix Market reader (coordinate, general). Falls back to
# Matrix::readMM() for anything else or when data.table is not installed.
#' @keywords internal
.read_mtx <- function(f) {
  slow <- function() Matrix::readMM(f)
  if (!requireNamespace("data.table", quietly = TRUE)) return(slow())
  con <- file(f, open = "r")
  head <- tryCatch({
    h <- readLines(con, n = 1, warn = FALSE)
    n_skip <- 1L
    repeat {
      l <- readLines(con, n = 1, warn = FALSE)
      if (length(l) == 0) break
      n_skip <- n_skip + 1L
      if (!startsWith(l, "%")) break
    }
    list(banner = h, dims = l, skip = n_skip)
  }, finally = close(con))
  if (!grepl("coordinate", head$banner, fixed = TRUE) || !grepl("general", head$banner, fixed = TRUE) ||
      grepl("complex|pattern", head$banner)) return(slow())
  dims <- suppressWarnings(as.numeric(strsplit(trimws(head$dims), "[[:space:]]+")[[1]]))
  if (length(dims) != 3 || anyNA(dims)) return(slow())
  if (dims[3] == 0) return(slow())
  d <- data.table::fread(f, skip = head$skip, header = FALSE, col.names = c("i", "j", "x"),
                         colClasses = c("integer", "integer", "numeric"), showProgress = FALSE)
  if (nrow(d) != dims[3]) return(slow())
  Matrix::sparseMatrix(i = d$i, j = d$j, x = d$x, dims = as.integer(dims[1:2]))
}
