#' @keywords internal
wsl_distro_args <- function(distro = NULL) {
  distro <- distro %||% getOption("sashimi.distro")
  if (is.null(distro)) character(0) else c("-d", distro)
}

#' Convert a Windows path to its WSL mount-point equivalent
#'
#' Converts paths like `"C:/Users/me/data"` or `"C:\\Users\\me\\data"` to
#' `"/mnt/c/Users/me/data"`, which is how WSL sees the Windows filesystem, and
#' `"//wsl.localhost/Ubuntu/home/me/data"` (or `\\\\wsl$\\Ubuntu\\...`) to
#' `"/home/me/data"`, i.e. data stored on WSL's own Linux disk.
#' Paths that already look like POSIX paths (start with `/`) are returned
#' unchanged. This is a pure string operation (no filesystem access), so it
#' works the same regardless of which OS R itself is running on.
#'
#' @param path Character vector of Windows paths. Relative paths should be
#'   made absolute first (e.g. with `normalizePath()`) since a bare drive
#'   letter is required.
#' @return Character vector of equivalent WSL paths.
#' @export
win_to_wsl_path <- function(path) {
  vapply(path, .win_to_wsl_path_one, character(1), USE.NAMES = FALSE)
}

#' @keywords internal
.win_to_wsl_path_one <- function(path) {
  p <- gsub("\\\\", "/", path)

  # WSL's own filesystem seen from Windows: \\wsl.localhost\Ubuntu\home\me\x (or \\wsl$\...)
  u <- regmatches(p, regexec("^//wsl(\\.localhost|\\$)/[^/]+(/.*)?$", p))[[1]]
  if (length(u) == 3) return(if (nzchar(u[3])) u[3] else "/")

  if (grepl("^/", path)) return(path) # already POSIX/WSL-style

  m <- regmatches(p, regexec("^([A-Za-z]):/?(.*)$", p))[[1]]
  if (length(m) != 3) {
    stop(
      "Not a recognised Windows path (expected e.g. 'C:/...', 'C:\\\\...' or '//wsl.localhost/<distro>/...'): ",
      path, call. = FALSE
    )
  }
  paste0("/mnt/", tolower(m[2]), "/", m[3])
}

#' @keywords internal
.to_exec_path <- function(path, mode) {
  if (identical(mode, "wsl")) win_to_wsl_path(path) else path
}

# ---------------------------------------------------------------------------
# Process execution + logging
# ---------------------------------------------------------------------------

#' @keywords internal
.append_log <- function(log_file, lines) {
  if (is.null(log_file) || length(lines) == 0) return(invisible())
  cat(paste0(lines, "\n"), file = log_file, sep = "", append = TRUE)
}

# Run `command args` and return list(status, output). Output is streamed to the
# console and appended to `log_file` line by line while the process runs when
# the 'processx' package is installed (strongly recommended: live progress, safe
# argument quoting on Windows, and the child is killed on interrupt); otherwise
# falls back to system2() and reports at the end.
#' @keywords internal
.spawn <- function(command, args = character(0), quiet = FALSE, log_file = NULL) {
  if (requireNamespace("processx", quietly = TRUE)) {
    cb <- function(line, proc) {
      if (!quiet) message(line)
      .append_log(log_file, line)
    }
    res <- processx::run(command, args,
                         error_on_status = FALSE, stderr_to_stdout = TRUE,
                         stdout_line_callback = cb)
    out <- if (nzchar(res$stdout)) strsplit(res$stdout, "\r?\n")[[1]] else character(0)
    status <- if (is.na(res$status)) -1L else as.integer(res$status)
    return(list(status = status, output = out))
  }

  out <- suppressWarnings(system2(command, args = args, stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status") %||% 0L
  if (!quiet) for (line in out) message(line)
  .append_log(log_file, out)
  list(status = as.integer(status), output = as.character(out))
}

# Core logged execution: writes a header, streams output, writes a footer
# (exit status + elapsed time), and optionally errors on non-zero exit.
#' @keywords internal
.exec_logged <- function(command, args, quiet = FALSE, log_file = NULL,
                          header = character(0), check = TRUE, what = command) {
  if (!is.null(log_file)) {
    dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
    writeLines(c(header, ""), log_file)
  }
  if (!quiet && length(header) > 0) message(utils::tail(header, 1))

  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch(
    .spawn(command, args, quiet = quiet, log_file = log_file),
    error = function(e) {
      stop(
        "Could not start `", command, "`",
        if (identical(command, "wsl")) " -- is WSL installed and on PATH? (try `wsl --install` from an elevated Windows terminal)" else "",
        ". Underlying error: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )
  elapsed <- proc.time()[["elapsed"]] - t0

  footer <- sprintf("# exit status: %d | elapsed: %s", res$status, .fmt_secs(elapsed))
  .append_log(log_file, c("", footer))
  if (!quiet) message(footer)

  if (check && res$status != 0) {
    stop(
      "`", what, "` failed (exit status ", res$status, ").",
      if (!is.null(log_file)) paste0("\nFull log: ", log_file) else "",
      "\nLast output:\n", paste(utils::tail(res$output, 15), collapse = "\n"),
      call. = FALSE
    )
  }

  invisible(list(status = res$status, output = res$output, elapsed = elapsed))
}

#' Run a command inside WSL
#'
#' Thin wrapper around `wsl [-d distro] <cmd> <args>`: adds distro selection,
#' streams output to the console (unless `quiet = TRUE`), optionally writes
#' a timestamped log to `log_file` (command, output, exit status, elapsed
#' time), and stops with an informative error on non-zero exit (unless
#' `check = FALSE`).
#'
#' @param cmd Character scalar, the command to run inside WSL (e.g.
#'   `"salmon"`, or an absolute path to a binary).
#' @param args Character vector of arguments to `cmd`.
#' @param distro Optional WSL distro name (e.g. `"Ubuntu-22.04"`). If `NULL`,
#'   uses `getOption("sashimi.distro")`, or WSL's own default distro if
#'   that option is unset.
#' @param quiet If `TRUE`, suppress streaming output to the console.
#' @param log_file If given, write the command and its combined
#'   stdout/stderr to this path.
#' @param check If `TRUE` (default), throw an error on non-zero exit.
#' @return Invisibly, a list with `status`, `output` and `elapsed` (seconds).
#' @export
run_wsl <- function(cmd, args = character(0), distro = NULL, quiet = FALSE,
                     log_file = NULL, check = TRUE) {
  full_args <- c(wsl_distro_args(distro), cmd, args)
  .exec_logged(
    "wsl", full_args, quiet = quiet, log_file = log_file,
    header = c("# salmon log", paste("# started:", .now()),
               paste("# command: wsl", paste(full_args, collapse = " "))),
    check = check, what = paste(c(cmd, args), collapse = " ")
  )
}

#' Run a small shell script inside WSL
#'
#' Writes `script_lines` to a temporary `.sh` file with LF line endings
#' (opened in binary mode, so Windows CRLF translation can't corrupt the
#' shebang line) and executes it inside WSL with `bash`. Useful for
#' multi-command pipelines (pipes, redirects, loops) that are awkward to
#' express as a single [run_wsl()] call, and avoids the quoting problems of
#' passing a whole pipeline as a `bash -c "..."` string.
#'
#' @param script_lines Character vector of shell script lines (no shebang
#'   needed; one is added automatically, along with `set -euo pipefail`).
#' @inheritParams run_wsl
#' @return Invisibly, a list with `status`, `output` and `elapsed`.
#' @export
run_wsl_script <- function(script_lines, distro = NULL, quiet = FALSE,
                            log_file = NULL, check = TRUE) {
  .run_shell_script(script_lines, mode = "wsl", distro = distro, quiet = quiet,
                     log_file = log_file, check = check)
}

#' @keywords internal
.run_shell_script <- function(script_lines, mode, distro = NULL, quiet = FALSE,
                               log_file = NULL, check = TRUE, header = NULL,
                               what = "shell script") {
  tmp <- tempfile(fileext = ".sh")
  con <- file(tmp, open = "wb")
  writeLines(c("#!/bin/bash", "set -euo pipefail", script_lines), con)
  close(con)
  on.exit(unlink(tmp), add = TRUE)

  header <- header %||% c("# salmon log", paste("# started:", .now()),
                          paste("# script:", paste(script_lines, collapse = " ; ")))

  if (identical(mode, "wsl")) {
    p <- .nat(tmp)
    # 8.3 short path: no spaces in e.g. C:/Users/John Doe/AppData/Local/Temp
    if (.is_windows()) p <- gsub("\\\\", "/", utils::shortPathName(p))
    full_args <- c(wsl_distro_args(distro), "bash", win_to_wsl_path(p))
    return(.exec_logged("wsl", full_args, quiet = quiet, log_file = log_file,
                         header = header, check = check, what = what))
  }

  .exec_logged("bash", tmp, quiet = quiet, log_file = log_file,
               header = header, check = check, what = what)
}

# ---------------------------------------------------------------------------
# Tool discovery (salmon, alevin-fry, piscem)
# ---------------------------------------------------------------------------

#' @keywords internal
.tools <- c("salmon", "alevin-fry", "piscem")

# Helpers used to prepare references: gffread (transcriptome FASTA from
# genome + GTF) and pyroe (splici reference for alevin-fry).
#' @keywords internal
.aux_tools <- c("pyroe", "gffread", "bedtools")

#' Locate a tool (native PATH, or inside WSL as a fallback)
#'
#' Checks for the executable directly on the system PATH via [Sys.which()]
#' first -- this covers a native Linux/macOS session, or an R session already
#' running inside WSL. If nothing is found there and R is running on
#' Windows, falls back to searching inside WSL: a plain PATH lookup, then
#' `~/.cargo/bin`, `~/.local/bin` and `/usr/local/bin` (where the official
#' installer scripts put binaries), then conda/mamba environments (a
#' conda environment is usually **not** on the PATH of a non-interactive
#' `wsl -- <cmd>` shell, because the `conda init` hook lives in `.bashrc`).
#' Results are cached for the rest of the R session.
#'
#' `find_salmon()`, `find_alevin_fry()` and `find_piscem()` are shortcuts for
#' `find_tool()` with the tool name filled in.
#'
#' @param tool One of `"salmon"`, `"alevin-fry"`, `"piscem"` (or the helpers
#'   `"pyroe"`, `"gffread"`). If it is missing, installation is offered/performed
#'   according to `options(sashimi.auto_install = TRUE | "ask" | FALSE)`; see
#'   [install_salmon_tools()].
#' @param distro Optional WSL distro name.
#' @param refresh Force re-discovery instead of using the cached result.
#' @return Invisibly, a list with `mode` (`"native"` or `"wsl"`) and `bin`
#'   (the resolved executable path -- WSL-side when `mode == "wsl"`).
#' @export
find_tool <- function(tool, distro = NULL, refresh = FALSE) {
  tool <- match.arg(tool, c(.tools, .aux_tools))
  key <- .key("tool", tool, distro = distro)
  if (!refresh && exists(key, envir = .cache, inherits = FALSE)) {
    return(invisible(get(key, envir = .cache)))
  }

  native <- Sys.which(tool)
  if (nzchar(native)) {
    result <- list(mode = "native", bin = unname(native))
    assign(key, result, envir = .cache)
    return(invisible(result))
  }

  mode <- if (.is_windows()) "wsl" else "native"
  bin <- .find_tool_in_linux(tool, distro, mode)

  if (is.null(bin)) {
    # Not installed: offer / perform the installation, then look once more.
    if (.maybe_auto_install(tool, distro)) {
      w <- Sys.which(tool)
      if (nzchar(w)) {
        mode <- "native"
        bin <- unname(w)
      } else {
        bin <- .find_tool_in_linux(tool, distro, mode)
      }
    }
  }
  if (is.null(bin)) {
    stop(
      "Could not find `", tool, "`",
      if (.is_windows()) " inside WSL" else "",
      if (!is.null(distro)) paste0(" (distro: ", distro, ")") else "",
      " (checked PATH, ~/.cargo/bin, ~/.local/bin and conda/mamba environments).\n",
      "Install it with `install_salmon_tools()` (conda/bioconda), or set ",
      "options(sashimi.auto_install = TRUE) to let sashimi install missing tools ",
      "automatically; see the README for the official installer scripts.",
      call. = FALSE
    )
  }

  result <- list(mode = mode, bin = bin)
  assign(key, result, envir = .cache)
  if (identical(mode, "wsl")) message("Using ", tool, " inside WSL: ", bin)
  invisible(result)
}

# Decide whether to install missing tools automatically.
# options(sashimi.auto_install = TRUE (default) | "ask" | FALSE)
#' @keywords internal
.maybe_auto_install <- function(tool, distro = NULL) {
  if (isTRUE(get0("installing", envir = .cache, inherits = FALSE))) return(FALSE)
  opt <- getOption("sashimi.auto_install", TRUE)
  if (isFALSE(opt)) return(FALSE)
  if (identical(opt, "ask")) {
    if (!interactive()) return(FALSE)
    ans <- utils::askYesNo(
      paste0("`", tool, "` is not installed. Install ", paste(c(.tools, .aux_tools), collapse = ", "),
             " now with conda", if (.is_windows()) " inside WSL" else "", "? (needs network access; takes a few minutes)"),
      default = TRUE)
    if (!isTRUE(ans)) return(FALSE)
  }
  tryCatch({
    install_salmon_tools(distro = distro, install_miniforge = TRUE)
    TRUE
  }, error = function(e) {
    message("Automatic installation failed: ", conditionMessage(e))
    FALSE
  })
}

#' @rdname find_tool
#' @export
find_salmon <- function(distro = NULL, refresh = FALSE) find_tool("salmon", distro, refresh)

#' @rdname find_tool
#' @export
find_alevin_fry <- function(distro = NULL, refresh = FALSE) find_tool("alevin-fry", distro, refresh)

#' @rdname find_tool
#' @export
find_piscem <- function(distro = NULL, refresh = FALSE) find_tool("piscem", distro, refresh)

#' @keywords internal
.find_tool_in_linux <- function(tool, distro = NULL, mode = "wsl") {
  if (identical(mode, "wsl")) {
    plain <- run_wsl("which", tool, distro = distro, quiet = TRUE, check = FALSE)
    if (plain$status == 0 && length(plain$output) >= 1 && nzchar(plain$output[1])) {
      return(trimws(plain$output[1]))
    }
  }

  probe <- .run_shell_script(c(
    paste0('for dir in "$HOME/.cargo/bin" "$HOME/.local/bin" "/usr/local/bin"; do'),
    paste0('  if [ -x "$dir/', tool, '" ]; then echo "$dir/', tool, '"; exit 0; fi'),
    'done',
    'for base in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3" "/opt/conda"; do',
    paste0('  if [ -x "$base/envs/salmon/bin/', tool, '" ]; then echo "$base/envs/salmon/bin/', tool, '"; exit 0; fi'),
    'done',
    'for base in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3" "/opt/conda"; do',
    paste0('  if [ -x "$base/bin/', tool, '" ]; then echo "$base/bin/', tool, '"; exit 0; fi'),
    '  if [ -d "$base/envs" ]; then',
    '    for envdir in "$base/envs/"*; do',
    paste0('      if [ -x "$envdir/bin/', tool, '" ]; then echo "$envdir/bin/', tool, '"; exit 0; fi'),
    '    done',
    '  fi',
    'done',
    'exit 1'
  ), mode = mode, distro = distro, quiet = TRUE, check = FALSE)

  if (probe$status == 0 && length(probe$output) >= 1 && nzchar(probe$output[1])) {
    trimws(probe$output[1])
  } else {
    NULL
  }
}

#' Version of an installed tool
#'
#' Runs `<tool> --version` and extracts the version number. Cached for the
#' session.
#'
#' @inheritParams find_tool
#' @return A version string such as `"2.7.0"`, or `NA` if it could not be
#'   determined.
#' @export
tool_version <- function(tool, distro = NULL, refresh = FALSE) {
  tool <- match.arg(tool, c(.tools, .aux_tools))
  key <- .key("version", tool, distro = distro)
  if (!refresh && exists(key, envir = .cache, inherits = FALSE)) {
    return(get(key, envir = .cache))
  }
  r <- tryCatch(
    .run_tool(tool, "--version", distro = distro, quiet = TRUE, check = FALSE,
              with_version = FALSE),
    error = function(e) NULL
  )
  v <- NA_character_
  # a failing --version (e.g. a Python tool that crashes on import) must not be
  # mistaken for a version number hidden in its traceback
  if (!is.null(r) && isTRUE(r$status == 0)) {
    m <- regmatches(r$output, regexpr("[0-9]+\\.[0-9]+(\\.[0-9]+)?", r$output))
    if (length(m) > 0) v <- m[1]
  }
  assign(key, v, envir = .cache)
  v
}

# Run a tool (resolving native vs WSL), with a log header recording the tool,
# its version and the exact command line.
#' @keywords internal
.run_tool <- function(tool, args, distro = NULL, quiet = FALSE, log_file = NULL,
                       check = TRUE, with_version = TRUE) {
  sf <- find_tool(tool, distro)
  ver <- if (with_version) tool_version(tool, distro) else NA_character_
  header <- c(
    "# salmon log",
    paste("# started:", .now()),
    paste0("# tool: ", tool, " ", ver %||% "(version unknown)", " [", sf$bin, ", ", sf$mode, "]"),
    paste("# command:", paste(c(basename(sf$bin), args), collapse = " "))
  )
  what <- paste(c(tool, args), collapse = " ")

  # Native Windows executable: no shell in between.
  if (identical(sf$mode, "native") && .is_windows()) {
    return(.exec_logged(sf$bin, args, quiet = quiet, log_file = log_file,
                        header = header, check = check, what = what))
  }

  # Everything else goes through a tiny bash script so that every argument is
  # POSIX-quoted exactly once (paths with spaces survive wsl.exe's re-parsing).
  # The tool's own bin directory goes first on PATH so that companion programs
  # installed in the same conda env are found (e.g. pyroe uses bedtools).
  line <- c(if (grepl("^/", sf$bin)) paste0("export PATH=", .sq(dirname(sf$bin)), ':"$PATH"'),
            paste("exec", paste(.sq(c(sf$bin, args)), collapse = " ")))
  .run_shell_script(line, mode = sf$mode, distro = distro, quiet = quiet,
                    log_file = log_file, check = check, header = header, what = what)
}

# Does `<tool> <subcmd> --help` mention `flag`? Used to adapt to CLI changes
# between releases (e.g. Salmon 1.x -> 2.x). If the help text can't be read,
# assume yes.
#' @keywords internal
.tool_help <- function(tool, subcmd, distro = NULL) {
  key <- .key("help", tool, subcmd, distro = distro)
  if (exists(key, envir = .cache, inherits = FALSE)) return(get(key, envir = .cache))
  r <- tryCatch(
    .run_tool(tool, c(subcmd, "--help"), distro = distro, quiet = TRUE,
              check = FALSE, with_version = FALSE),
    error = function(e) NULL
  )
  txt <- if (is.null(r)) character(0) else r$output
  assign(key, txt, envir = .cache)
  txt
}

#' @keywords internal
.supports_flag <- function(tool, subcmd, flag, distro = NULL) {
  txt <- .tool_help(tool, subcmd, distro)
  if (length(txt) < 3) return(TRUE)
  any(grepl(flag, txt, fixed = TRUE))
}

# Keep only the optional flags the installed tool advertises. `flags` is a list
# of character vectors whose first element is the flag name.
#' @keywords internal
.opt_flags <- function(tool, subcmd, flags, distro = NULL, warn = TRUE) {
  out <- character(0)
  for (f in flags) {
    if (.supports_flag(tool, subcmd, f[1], distro)) {
      out <- c(out, f)
    } else if (warn) {
      warning("`", tool, " ", subcmd, "` does not list `", f[1],
              "` in this version; dropping it.", call. = FALSE)
    }
  }
  out
}
