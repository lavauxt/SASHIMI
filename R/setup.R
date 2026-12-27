# Environment check, installation and updates.

# Last release numbers seen when this package version was written; only used as
# a fallback when GitHub can't be reached.
#' @keywords internal
.known_latest <- c(salmon = "2.13.0", "alevin-fry" = "0.19.0", piscem = "0.25.0")

#' @keywords internal
.tool_repo <- c(salmon = "COMBINE-lab/salmon", "alevin-fry" = "COMBINE-lab/alevin-fry",
                piscem = "COMBINE-lab/piscem", pyroe = "COMBINE-lab/pyroe", gffread = "gpertea/gffread")

#' @keywords internal
.latest_release <- function(repo) {
  url <- paste0("https://api.github.com/repos/", repo, "/releases/latest")
  old <- options(timeout = 8)
  on.exit(options(old), add = TRUE)
  txt <- tryCatch({
    con <- url(url)
    on.exit(close(con), add = TRUE)
    paste(readLines(con, warn = FALSE), collapse = "")
  }, error = function(e) NA_character_, warning = function(w) NA_character_)
  if (is.na(txt)) return(NA_character_)
  m <- regmatches(txt, regexec('"tag_name"\\s*:\\s*"v?([^"]+)"', txt))[[1]]
  if (length(m) == 2) m[2] else NA_character_
}

#' @keywords internal
.probe_environment <- function(distro = NULL) {
  mode <- if (.is_windows()) "wsl" else "native"
  r <- .run_shell_script(c(
    ". /etc/os-release 2>/dev/null || true",
    'echo "OS=${PRETTY_NAME:-unknown}"',
    'echo "ID=${ID:-}"',
    'echo "ID_LIKE=${ID_LIKE:-}"',
    'echo "KERNEL=$(uname -r)"',
    'echo "CORES=$(nproc 2>/dev/null || echo 1)"',
    "echo \"MEM_GB=$(awk '/MemTotal/ {printf \"%.1f\", $2/1048576}' /proc/meminfo 2>/dev/null)\"",
    'echo "CONDA=$(command -v mamba || command -v conda || true)"'
  ), mode = mode, distro = distro, quiet = TRUE, check = FALSE)
  kv <- regmatches(r$output, regexec("^([A-Z_]+)=(.*)$", r$output))
  kv <- Filter(function(x) length(x) == 3, kv)
  out <- lapply(kv, `[`, 3)
  names(out) <- vapply(kv, `[`, "", 2)
  out$status <- r$status
  out
}

#' Check that the WSL/Ubuntu environment and the tools are ready
#'
#' Verifies, in this order: that WSL is callable (on Windows), that the Linux
#' distribution is Ubuntu/Debian-based and WSL2, how many threads and how much
#' memory the Linux side sees (this is what multithreading can actually use;
#' cap or raise it with a `.wslconfig` file), whether conda/mamba exist, and,
#' for `salmon`, `alevin-fry` and `piscem`, where each is installed, its
#' version, and (optionally) whether a newer GitHub release exists.
#'
#' @param distro Optional WSL distro name.
#' @param latest If `TRUE` (default), query GitHub for the newest release of
#'   each tool (falls back to the last versions known to this package when
#'   offline).
#' @param quiet Don't print the report (just return it).
#' @return Invisibly, an object of class `salmon_check`: a list with a
#'   `checks` data.frame (`item`, `status` = OK/WARN/FAIL, `detail`) and an
#'   `ok` flag (`FALSE` if anything FAILed).
#' @export
check_salmon <- function(distro = NULL, latest = TRUE, quiet = FALSE) {
  rows <- list()
  add <- function(item, status, detail = "") {
    rows[[length(rows) + 1]] <<- data.frame(item = item, status = status, detail = detail,
                                             stringsAsFactors = FALSE)
  }

  env_ok <- TRUE
  if (.is_windows() && !nzchar(Sys.which("wsl"))) {
    add("WSL", "FAIL", "`wsl` not found on PATH. Run `wsl --install -d Ubuntu` in an elevated terminal, then reboot.")
    env_ok <- FALSE
  } else {
    env <- tryCatch(.probe_environment(distro), error = function(e) list(status = 1L, err = conditionMessage(e)))
    if (!identical(env$status, 0L) && is.null(env$OS)) {
      add("WSL", "FAIL", paste0("Could not run a command inside ", if (.is_windows()) "WSL" else "bash",
                                if (!is.null(env$err)) paste0(": ", env$err) else "",
                                ". Is the distro installed and started (`wsl -l -v`)?"))
      env_ok <- FALSE
    } else {
      add(if (.is_windows()) "WSL" else "System", "OK", env$OS %||% "unknown")
      deb <- grepl("ubuntu|debian", tolower(paste(env$ID, env$ID_LIKE)))
      add("Linux distribution", if (deb) "OK" else "WARN",
          if (deb) "Ubuntu/Debian-based" else "Not Ubuntu/Debian-based; the install helper and examples assume apt-style Linux.")
      kernel <- env$KERNEL %||% ""
      if (.is_windows()) {
        wsl2 <- grepl("WSL2", kernel, ignore.case = TRUE)
        add("WSL version", if (wsl2) "OK" else "WARN",
            if (wsl2) paste("WSL2 (kernel", kernel, ")") else paste0("Looks like WSL1 (kernel ", kernel, "); WSL2 is much faster. `wsl --set-version <distro> 2`"))
      }
      cores <- suppressWarnings(as.integer(env$CORES %||% NA))
      mem <- suppressWarnings(as.numeric(env$MEM_GB %||% NA))
      thr <- .available_threads(if (.is_windows()) "wsl" else "native", distro)
      add("Threads / memory", if (!is.na(mem) && mem < 8) "WARN" else "OK",
          sprintf("%s thread(s) visible, default %d used per job; %s GB RAM%s", cores %||% "?", thr, mem %||% "?",
                  if (!is.na(mem) && mem < 8) " (low: a human Salmon index needs ~4 GB per concurrent job; raise `memory=` in .wslconfig)" else ""))
      add("conda / mamba", if (nzchar(env$CONDA %||% "")) "OK" else "WARN",
          if (nzchar(env$CONDA %||% "")) env$CONDA else "not found on PATH (install_salmon_tools(install_miniforge = TRUE) can add Miniforge)")
    }
  }

  if (env_ok) {
    # checking must never trigger an installation
    if (!isTRUE(get0("installing", envir = .cache, inherits = FALSE))) {
      assign("installing", TRUE, envir = .cache)
      on.exit(rm(list = "installing", envir = .cache), add = TRUE)
    }
    for (tool in c(.tools, .aux_tools)) {
      sf <- tryCatch(find_tool(tool, distro, refresh = TRUE), error = function(e) NULL)
      if (is.null(sf)) {
        add(tool, if (tool %in% .tools) "FAIL" else "WARN",
            paste0("not found -- run install_salmon_tools()",
                   if (tool %in% .aux_tools) " (only needed to build references from a GTF)" else ""))
        next
      }
      ver <- tool_version(tool, distro, refresh = TRUE)
      detail <- paste0(if (is.na(ver)) "version unknown" else ver, "  [", sf$bin, "]")
      status <- if (is.na(ver)) "WARN" else "OK"
      if (latest && !is.na(ver)) {
        repo <- if (tool %in% names(.tool_repo)) .tool_repo[[tool]] else NA_character_
        newest <- if (is.na(repo)) NA_character_ else .latest_release(repo)
        src <- "GitHub"
        if (is.na(newest)) {
          newest <- if (tool %in% names(.known_latest)) .known_latest[[tool]] else NA_character_
          src <- "last known"
        }
        if (!is.na(newest) && utils::compareVersion(ver, newest) < 0) {
          status <- "WARN"
          detail <- paste0(detail, " -- newer release available: ", newest, " (", src,
                           "); update_salmon_tools()")
        } else if (!is.na(newest)) {
          detail <- paste0(detail, " -- up to date (", src, ": ", newest, ")")
        }
      }
      add(tool, status, detail)
    }
  }

  pk <- c(processx = "live output", Matrix = "single-cell import", yaml = "config files",
          alevinQC = "alevin-fry QC reports", tximport = "bulk import")
  have <- vapply(names(pk), requireNamespace, logical(1), quietly = TRUE)
  add("R packages", if (all(have)) "OK" else "WARN",
      if (all(have)) paste(names(pk), collapse = ", ") else
        paste0("missing: ", paste0(names(pk)[!have], " (", pk[!have], ")", collapse = ", "),
               "; yaml/alevinQC are installed automatically on first use"))

  checks <- do.call(rbind, rows)
  res <- structure(list(checks = checks, ok = !any(checks$status == "FAIL")),
                   class = "salmon_check")
  if (!quiet) print(res)
  invisible(res)
}

#' @export
print.salmon_check <- function(x, ...) {
  cat("salmon environment check\n")
  for (i in seq_len(nrow(x$checks))) {
    r <- x$checks[i, ]
    cat(sprintf("  [%-4s] %-20s %s\n", r$status, r$item, r$detail))
  }
  cat(if (x$ok) "Ready.\n" else "Not ready: fix the FAIL items above.\n")
  invisible(x)
}

#' Install (or update) Salmon, alevin-fry and piscem inside WSL with conda
#'
#' Creates (or updates) a conda environment inside WSL/Linux holding the
#' requested tools from the `bioconda` and `conda-forge` channels, then runs
#' [check_salmon()]. [find_tool()] picks up the `salmon` environment
#' automatically; no PATH or `conda init` setup is needed.
#'
#' Bioconda can lag a few days behind the GitHub release, and Salmon 2.x also
#' ships prebuilt binaries and `cargo install salmon-cli` (see the README) if
#' you need the newest build immediately.
#'
#' **Salmon major upgrades change the index format**: after moving from
#' Salmon 1.x to 2.x every index must be rebuilt
#' ([build_salmon_index()], [build_decoy_aware_index()]).
#'
#' @param env_name Name of the conda environment (default `"salmon"`).
#' @param tools Tools to install; default salmon, alevin-fry, piscem plus the
#'   reference helpers pyroe, gffread and bedtools.
#' @param distro Optional WSL distro name.
#' @param update If `TRUE`, update the tools in an existing environment to the
#'   newest version bioconda offers.
#' @param install_miniforge If `TRUE` and no conda/mamba is found, install
#'   Miniforge into `~/miniforge3` first.
#' @return Invisibly, the [check_salmon()] result.
#' @export
install_salmon_tools <- function(env_name = "salmon", tools = c(.tools, .aux_tools),
                                     distro = NULL, update = FALSE,
                                     install_miniforge = FALSE) {
  tools <- match.arg(tools, c(.tools, .aux_tools), several.ok = TRUE)
  if (!grepl("^[A-Za-z0-9_.-]+$", env_name)) stop("Invalid `env_name`.", call. = FALSE)
  mode <- if (.is_windows()) "wsl" else "native"
  pkgs <- paste(tools, collapse = " ")
  # pyroe -> pyranges needs pkg_resources, which setuptools >= 82 no longer ships
  if ("pyroe" %in% tools) pkgs <- paste(pkgs, "'setuptools<81'")
  assign("installing", TRUE, envir = .cache)
  on.exit(if (exists("installing", envir = .cache, inherits = FALSE)) rm(list = "installing", envir = .cache), add = TRUE)
  log_file <- file.path(.log_dir(), format(Sys.time(), "salmon_install_%Y%m%d_%H%M%S.log"))
  chan <- "-c conda-forge -c bioconda"

  before <- vapply(tools, function(t) {
    tryCatch(tool_version(t, distro, refresh = TRUE), error = function(e) NA_character_)
  }, character(1))

  install_mf <- if (isTRUE(install_miniforge)) c(
    'ARCH=$(uname -m)',
    'URL="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-${ARCH}.sh"',
    'if command -v curl >/dev/null 2>&1; then curl -fsSL "$URL" -o /tmp/miniforge.sh; else wget -q "$URL" -O /tmp/miniforge.sh; fi',
    'bash /tmp/miniforge.sh -b -p "$HOME/miniforge3"',
    'rm -f /tmp/miniforge.sh',
    'CONDA="$HOME/miniforge3/bin/conda"'
  ) else c(
    'echo "conda/mamba not found. Re-run with install_miniforge = TRUE, or install Miniforge:" >&2',
    'echo "  https://github.com/conda-forge/miniforge" >&2',
    'exit 2'
  )

  script <- c(
    'CONDA=""',
    'for base in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3" "/opt/conda"; do',
    '  if [ -x "$base/bin/conda" ]; then CONDA="$base/bin/conda"; break; fi',
    'done',
    'if [ -z "$CONDA" ] && command -v conda >/dev/null 2>&1; then CONDA="$(command -v conda)"; fi',
    'if [ -z "$CONDA" ]; then',
    paste0("  ", install_mf),
    'fi',
    'BASE="$("$CONDA" info --base)"',
    paste0('if [ -d "$BASE/envs/', env_name, '" ]; then'),
    if (update) paste0('  "$CONDA" update -y -n ', env_name, ' ', chan, ' ', pkgs)
    else paste0('  "$CONDA" install -y -n ', env_name, ' ', chan, ' ', pkgs),
    'else',
    paste0('  "$CONDA" create -y -n ', env_name, ' ', chan, ' ', pkgs),
    'fi'
  )

  message(if (update) "Updating" else "Installing", " ", pkgs, " in conda env '", env_name,
          "' (this can take several minutes) ...")
  .run_shell_script(script, mode = mode, distro = distro,
                    log_file = log_file,
                    what = "conda install", header = c("# salmon install", paste("# started:", .now()),
                                                       paste("# env:", env_name, "| tools:", pkgs)))

  message("Install log: ", log_file)
  rm(list = setdiff(ls(envir = .cache, all.names = TRUE), "installing"), envir = .cache)
  res <- check_salmon(distro, latest = TRUE)

  after <- vapply(tools, function(t) {
    tryCatch(tool_version(t, distro), error = function(e) NA_character_)
  }, character(1))
  sv <- function(x) if ("salmon" %in% names(x)) unname(x[["salmon"]]) else NA_character_
  if (!is.na(sv(before)) && !is.na(sv(after)) && !identical(.major(sv(before)), .major(sv(after)))) {
    warning("Salmon went from ", sv(before), " to ", sv(after),
            ": the index format changed, so rebuild your Salmon indexes.", call. = FALSE)
  }
  invisible(res)
}

#' @rdname install_salmon_tools
#' @export
update_salmon_tools <- function(env_name = "salmon", tools = c(.tools, .aux_tools),
                                    distro = NULL, install_miniforge = FALSE) {
  install_salmon_tools(env_name = env_name, tools = tools, distro = distro,
                           update = TRUE, install_miniforge = install_miniforge)
}

# Persistent log directory (override with options(sashimi.log_dir = ...)).
#' @keywords internal
.log_dir <- function() {
  d <- getOption("sashimi.log_dir") %||% file.path(tools::R_user_dir("sashimi", "cache"), "logs")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

#' Make sure every tool is installed, installing what is missing
#'
#' Checks salmon, alevin-fry, piscem, pyroe, gffread and bedtools (without running
#' them) and, if any is missing, installs the whole set in one conda call
#' ([install_salmon_tools()], logged). Does nothing when everything is
#' present. Called automatically at the start of [prepare_references()]; call it
#' yourself once at the top of a script if you want installation to happen
#' up front rather than at first use. Honours `options(sashimi.auto_install)`:
#' with `FALSE`, missing tools raise an error instead of being installed.
#'
#' @param tools Tools to require; default all five.
#' @param distro Optional WSL distro name.
#' @return Invisibly, a named logical vector: was each tool present *before*
#'   the call.
#' @export
ensure_tools <- function(tools = c(.tools, .aux_tools), distro = NULL) {
  tools <- match.arg(tools, c(.tools, .aux_tools), several.ok = TRUE)
  mode <- if (.is_windows()) "wsl" else "native"
  present <- vapply(tools, function(t) {
    nzchar(Sys.which(t)) || !is.null(tryCatch(.find_tool_in_linux(t, distro, mode), error = function(e) NULL))
  }, logical(1))
  if (all(present)) return(invisible(present))

  message("Missing tool(s): ", paste(tools[!present], collapse = ", "))
  if (isFALSE(getOption("sashimi.auto_install", TRUE))) {
    stop("Missing tool(s): ", paste(tools[!present], collapse = ", "),
         ". Run install_salmon_tools() or set options(sashimi.auto_install = TRUE).", call. = FALSE)
  }
  install_salmon_tools(distro = distro, install_miniforge = TRUE)
  invisible(present)
}
