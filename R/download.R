#' Download a reference file inside WSL (resumable)
#'
#' Downloads `url` to `dest` with `curl -C -` (falling back to `wget -c`), via a
#' `.part` file that is renamed when complete, so an interrupted download is
#' resumed by calling the function again. Does nothing if `dest` already exists
#' (unless `overwrite = TRUE`). The download runs in WSL (or natively on Linux),
#' with a log in the salmon log folder.
#'
#' @param url `http(s)://`, `ftp://` or `file://` URL.
#' @param dest Destination path (folder is created).
#' @param overwrite Download again even if `dest` exists.
#' @param distro Optional WSL distro name.
#' @return Invisibly, the (R-native) destination path.
#' @export
download_reference <- function(url, dest, overwrite = FALSE, distro = NULL) {
  if (!grepl("^(https?|ftp|file)://[A-Za-z0-9._~:/?#@!$&'()*+,;=%-]+$", url)) {
    stop("Not a valid download URL: ", url, call. = FALSE)
  }
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(.nat(dirname(dest)), basename(dest))
  if (file.exists(dest) && !overwrite) return(invisible(dest))

  mode <- if (.is_windows()) "wsl" else "native"
  d <- .sq(.to_exec_path(dest, mode))
  part <- .sq(paste0(.to_exec_path(dest, mode), ".part"))
  u <- .sq(url)
  log_file <- file.path(.log_dir(), format(Sys.time(), "salmon_download_%Y%m%d_%H%M%S.log"))
  message("Downloading ", url, "\n  -> ", dest)
  .run_shell_script(c(
    paste0("if command -v curl >/dev/null 2>&1; then curl -fL --retry 3 -C - -o ", part, " ", u,
           "; else wget -c -O ", part, " ", u, "; fi"),
    paste0("mv ", part, " ", d)
  ), mode = mode, distro = distro, log_file = log_file, what = paste("download", basename(dest)))
  message("Downloaded (log: ", log_file, ")")
  invisible(dest)
}

# Download genome / GTF named in a reference config section when the file is
# missing and a URL is given.
#' @keywords internal
.fetch_reference <- function(r, which = c("genome", "gtf"), distro = NULL) {
  for (w in which) {
    path <- r[[paste0(w, if (w == "genome") "_fa" else "")]]
    url <- r[[paste0(w, "_url")]]
    if (!is.null(path) && !is.null(url) && !file.exists(path)) {
      download_reference(url, path, distro = distro)
    }
  }
  invisible(NULL)
}
