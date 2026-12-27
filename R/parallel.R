# Concurrent execution of independent jobs (one per sample).
#
# Each job is a short bash script (a chain of commands that stops at the first
# failure) with its own log file and status file. A single driver script runs
# them with `xargs -P <workers>` inside WSL (or natively), so the whole batch is
# one process from R's point of view: it streams "started/finished" lines to the
# console, is interrupted cleanly, and needs no R-level parallel backend.

#' @keywords internal
.job_script <- function(label, cmds, log_exec, status_exec) {
  lines <- c(
    "#!/bin/bash",
    "set -uo pipefail",
    paste0("LOG=", .sq(log_exec)),
    paste0("echo ", .sq(paste0("[salmon] started:  ", label))),
    "T0=$(date +%s)",
    "{ echo '# salmon log'; echo \"# started: $(date '+%Y-%m-%d %H:%M:%S')\"; } > \"$LOG\"",
    "run() { { echo ''; echo \"# command: $*\"; } >> \"$LOG\"; \"$@\" >> \"$LOG\" 2>&1; }",
    "rc=0"
  )
  for (cmd in cmds) {
    lines <- c(lines, paste0(
      "if [ \"$rc\" -eq 0 ]; then run ", paste(.sq(c(cmd$bin, cmd$args)), collapse = " "),
      " || rc=$?; fi"
    ))
  }
  c(
    lines,
    "echo \"\" >> \"$LOG\"",
    "echo \"# exit status: $rc | elapsed: $(( $(date +%s) - T0 ))s\" >> \"$LOG\"",
    paste0("echo \"$rc\" > ", .sq(status_exec)),
    paste0("echo ", .sq(paste0("[salmon] finished: ", label, " -- exit status ")), " \"$rc\""),
    "exit 0"
  )
}

# jobs: named list; each element list(cmds = list(list(tool =, args =), ...),
# log = <R-native log path>). Returns an integer vector of exit statuses named
# like `jobs` (NA if a job never reported).
#' @keywords internal
.run_jobs <- function(jobs, workers, distro = NULL, quiet = FALSE) {
  tools <- unique(unlist(lapply(jobs, function(j) vapply(j$cmds, `[[`, "", "tool"))))
  sfs <- lapply(tools, find_tool, distro = distro)
  names(sfs) <- tools
  modes <- unique(vapply(sfs, `[[`, "", "mode"))
  if (length(modes) != 1) {
    stop("The tools involved were found in different places (native vs WSL); ",
         "install them all in the same environment.", call. = FALSE)
  }
  mode <- modes

  jd <- tempfile("sashimi-jobs-")
  dir.create(jd)
  on.exit(unlink(jd, recursive = TRUE), add = TRUE)

  script_exec <- character(0)
  status_native <- character(length(jobs))
  for (i in seq_along(jobs)) {
    j <- jobs[[i]]
    dir.create(dirname(j$log), recursive = TRUE, showWarnings = FALSE)
    status_native[i] <- paste0(j$log, ".status")
    unlink(status_native[i])

    cmds <- lapply(j$cmds, function(cmd) list(bin = sfs[[cmd$tool]]$bin, args = cmd$args))
    logdir_exec <- .to_exec_path(.nat(dirname(j$log)), mode)
    lines <- .job_script(
      label = names(jobs)[i], cmds = cmds,
      log_exec = paste0(logdir_exec, "/", basename(j$log)),
      status_exec = paste0(logdir_exec, "/", basename(status_native[i]))
    )
    f <- file.path(jd, sprintf("job%04d.sh", i))
    con <- file(f, open = "wb")
    writeLines(lines, con)
    close(con)
    script_exec <- c(script_exec, .to_exec_path(.nat(f), mode))
  }

  driver <- paste0(
    "printf '%s\\n' ", paste(.sq(script_exec), collapse = " "),
    " | xargs -d '\\n' -n 1 -P ", as.integer(workers), " bash"
  )
  message(sprintf("Running %d job(s), %d at a time ...", length(jobs), as.integer(workers)))
  .run_shell_script(driver, mode = mode, distro = distro, quiet = quiet, check = FALSE,
                    what = "parallel job driver")

  status <- vapply(status_native, function(f) {
    if (file.exists(f)) suppressWarnings(as.integer(readLines(f, n = 1, warn = FALSE))) else NA_integer_
  }, integer(1), USE.NAMES = FALSE)
  names(status) <- names(jobs)
  status
}

#' @keywords internal
.stop_if_failed <- function(status, jobs) {
  bad <- is.na(status) | status != 0
  if (!any(bad)) return(invisible(TRUE))
  detail <- vapply(names(status)[bad], function(nm) {
    lg <- jobs[[nm]]$log
    tail_txt <- if (file.exists(lg)) paste(utils::tail(readLines(lg, warn = FALSE), 8), collapse = "\n    ") else "(no log written)"
    paste0("  * ", nm, " (status ", status[[nm]], ")\n    log: ", lg, "\n    ", tail_txt)
  }, character(1))
  stop(sum(bad), " of ", length(status), " job(s) failed:\n",
       paste(detail, collapse = "\n"), call. = FALSE)
}
