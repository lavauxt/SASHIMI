#' Copy a data folder onto WSL's own Linux disk
#'
#' Files on a Windows drive (`/mnt/c/...` inside WSL) are read through a slower
#' bridge than files on WSL's ext4 disk. For big FASTQ sets, indexes you reuse
#' a lot, or many concurrent `workers`, copy the data into WSL once with this
#' function and point the config (or the functions) at the returned path. The
#' copy runs *inside* WSL (`cp -ru`, so repeating the call only copies new or
#' changed files) and is logged; the original is left untouched.
#'
#' The returned path is how **Windows/R** sees the WSL folder
#' (`//wsl.localhost/<distro>/home/<you>/...`); salmon translates it back to
#' `/home/<you>/...` for the tools, so it can be used anywhere a path is
#' expected (`general.data_dir`, `sample_sheet`, `index_dir`, ...). On Linux/macOS
#' (no WSL) it simply copies and returns the destination.
#'
#' @param from A file or folder R can see (e.g. `"C:/data/fastq"`).
#' @param to Destination **inside WSL**: `"~/..."` or an absolute Linux path.
#'   Default `"~/salmon_data"`.
#' @param distro Optional WSL distro name.
#' @return Invisibly, the destination as an R-readable path.
#' @export
stage_data <- function(from, to = "~/salmon_data", distro = NULL) {
  if (!grepl("^(~|/)[A-Za-z0-9_./ -]*$", to)) {
    stop("`to` must be a plain Linux path such as \"~/salmon_data\" (letters, digits, _ . / - and spaces only).",
         call. = FALSE)
  }
  mode <- if (.is_windows()) "wsl" else "native"
  from_n <- .nat(from)
  from_x <- .to_exec_path(from_n, mode)
  dest <- sub("^~", "$HOME", to)
  dq <- function(x) paste0('"', x, '"')   # double quotes so $HOME expands
  src_q <- .sq(from_x)

  log_file <- file.path(.log_dir(), format(Sys.time(), "salmon_stage_%Y%m%d_%H%M%S.log"))
  copy <- if (dir.exists(from_n)) {
    c(paste0("mkdir -p ", dq(dest)), paste0("cp -ru ", src_q, "/. ", dq(dest), "/"))
  } else {
    c(paste0("mkdir -p ", dq(dest)), paste0("cp -u ", src_q, " ", dq(dest), "/"))
  }
  message("Copying ", from_n, " -> WSL:", to, " ...")
  .run_shell_script(c(copy, paste0('du -sh ', dq(dest))), mode = mode, distro = distro,
                    log_file = log_file, what = "staging data", quiet = FALSE)

  where <- .run_shell_script(
    if (mode == "wsl") paste0("wslpath -w ", dq(dest)) else paste0("echo ", dq(dest)),
    mode = mode, distro = distro, quiet = TRUE)
  p <- trimws(utils::tail(where$output, 1))
  p <- gsub("\\\\", "/", p)
  message("Staged. Use this path from R: ", p, "   (log: ", log_file, ")")
  invisible(p)
}
