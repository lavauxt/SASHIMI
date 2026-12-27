# Build the `salmon quant` argument vector (shared by the single-sample and the
# parallel batch code paths).
#' @keywords internal
.salmon_quant_args <- function(index_dir, fastq_1, fastq_2, out_dir, lib_type,
                                threads, gc_bias, seq_bias, validate_mappings,
                                num_bootstraps, extra_args, distro) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  idx_native <- .nat(index_dir)
  out_native <- .nat(out_dir)
  # a cell may list several lanes separated by ";" (or pass a vector)
  r1_native <- vapply(unlist(lapply(fastq_1, .split_files, multi_lane = TRUE)), .nat, "", USE.NAMES = FALSE)
  r2_native <- vapply(unlist(lapply(fastq_2, .split_files, multi_lane = TRUE)), .nat, "", USE.NAMES = FALSE)

  sf <- find_tool("salmon", distro)
  .check_index_compat(idx_native, distro)
  threads <- .resolve_threads(threads, sf, distro)

  reads_args <- if (length(r2_native) > 0) {
    if (length(r2_native) != length(r1_native)) stop("fastq_1 and fastq_2 must list the same number of files.", call. = FALSE)
    c("-1", .to_exec_path(r1_native, sf$mode), "-2", .to_exec_path(r2_native, sf$mode))
  } else {
    c("-r", .to_exec_path(r1_native, sf$mode))
  }

  # Only pass optional flags the installed Salmon advertises (CLI drift between
  # releases). --validateMappings is the default since Salmon 1.0, so it is
  # dropped silently; the others warn.
  soft <- .opt_flags("salmon", "quant",
                      if (isTRUE(validate_mappings)) list("--validateMappings"),
                      distro, warn = FALSE)
  hard <- .opt_flags("salmon", "quant",
                      c(if (isTRUE(gc_bias)) list("--gcBias"),
                        if (isTRUE(seq_bias)) list("--seqBias"),
                        if (num_bootstraps > 0) list(c("--numBootstraps", as.character(num_bootstraps)))),
                      distro, warn = TRUE)

  args <- c(
    "quant",
    "-i", .stage_for_speed(idx_native, sf$mode, distro),
    "-l", lib_type,
    reads_args,
    "-p", as.character(threads),
    soft, hard,
    "-o", .to_exec_path(out_native, sf$mode),
    extra_args
  )
  list(args = args, out = out_native, threads = threads)
}

#' Quantify one sample with Salmon
#'
#' Runs `salmon quant` for a single paired- or single-end sample against an
#' existing index. Output is streamed to the console and written, with the
#' exact command, tool version, exit status and elapsed time, to
#' `salmon_quant.log` inside `out_dir`.
#'
#' @param index_dir Path to an index built with [build_salmon_index()] or
#'   [build_decoy_aware_index()] by the installed Salmon major version.
#' @param fastq_1 Path to the R1 (or single-end) FASTQ file; several lanes can be
#'   given as a vector or one string joined with `;`.
#' @param fastq_2 Path to the R2 FASTQ file, or `NULL`/`NA`/`""` for
#'   single-end data.
#' @param out_dir Output directory for this sample's quantification
#'   (`quant.sf` and friends land here).
#' @param lib_type Salmon library type; default `"A"` (automatic detection).
#' @param threads Threads for `salmon quant -p`; `NULL` = automatic (see
#'   [build_salmon_index()]).
#' @param gc_bias,seq_bias Whether to pass `--gcBias`/`--seqBias`. Both
#'   default `TRUE`: cheap to compute and recommended by both the Salmon
#'   docs and the DESeq2 vignette unless you're certain your library has no
#'   such bias. Dropped with a warning if the installed Salmon doesn't list
#'   the flag.
#' @param validate_mappings Pass `--validateMappings` (default since Salmon
#'   1.0, so a no-op on current versions; silently dropped if unsupported).
#' @param num_bootstraps Number of bootstrap inferential replicates (`0` =
#'   off, the default). Set this > 0 (e.g. `30`) if downstream work needs
#'   transcript-level inferential uncertainty -- DTE/DTU testing, unlike
#'   gene-level DGE, doesn't cancel this out by summing isoforms to genes.
#' @param distro Optional WSL distro name; only used when running via WSL.
#' @param extra_args Character vector of any extra `salmon quant` arguments.
#' @return Invisibly, the (R-native) path to `out_dir`.
#' @export
run_salmon_quant <- function(index_dir,
                              fastq_1,
                              fastq_2 = NULL,
                              out_dir,
                              lib_type = "A",
                              threads = NULL,
                              gc_bias = TRUE,
                              seq_bias = TRUE,
                              validate_mappings = TRUE,
                              num_bootstraps = 0,
                              distro = NULL,
                              extra_args = character(0)) {
  b <- .salmon_quant_args(index_dir, fastq_1, fastq_2, out_dir, lib_type, threads,
                           gc_bias, seq_bias, validate_mappings, num_bootstraps,
                           extra_args, distro)

  .run_tool("salmon", b$args, distro = distro,
            log_file = file.path(b$out, "salmon_quant.log"))

  if (!file.exists(file.path(b$out, "quant.sf"))) {
    stop("salmon exited successfully but no quant.sf was written to ", b$out,
         "\nSee ", file.path(b$out, "salmon_quant.log"), call. = FALSE)
  }
  invisible(b$out)
}

#' Quantify every sample in a sample sheet
#'
#' Loops over each row of a sample sheet. With `workers = 1` (default) samples
#' run one after another, each using all available threads. With `workers > 1`
#' several samples run **concurrently** (one `salmon quant` process each) and
#' the machine's threads are split between them (`threads` per job =
#' available threads %/% `workers`, unless you set `threads` yourself) -- this
#' is usually faster than one big job when you have many samples, because
#' Salmon's per-sample I/O and startup don't scale with threads. Each job has
#' its own log (`<out_dir>/<sample>/salmon_quant.log`); a failed sample
#' does not stop the others, and all failures are reported at the end.
#'
#' Memory: every concurrent job loads its own copy of the index (about 3-4 GB
#' for a human transcriptome), so keep `workers` within your RAM.
#'
#' @param sample_sheet A data.frame or path to a CSV; see
#'   [read_sample_sheet()] for the expected columns.
#' @param index_dir Path to a Salmon index.
#' @param out_dir Parent output directory; each sample is written to
#'   `file.path(out_dir, sample)`.
#' @param workers Number of samples to quantify at the same time, or `"auto"`
#'   (about one job per 6 available threads).
#' @param data_dir Optional data folder against which relative FASTQ paths in the
#'   sample sheet are resolved (see [read_sample_sheet()]).
#' @param warn_below Warn about samples whose mapping rate (percent) is below
#'   this value (when Salmon's `aux_info/meta_info.json` is readable).
#' @inheritParams run_salmon_quant
#' @return Invisibly, a named character vector of (R-native) output
#'   directories, one per sample -- pass this straight to
#'   [import_salmon_counts()].
#' @export
run_salmon_quant_batch <- function(sample_sheet, index_dir, out_dir,
                                    workers = 1L, threads = NULL,
                                    lib_type = "A", gc_bias = TRUE, seq_bias = TRUE,
                                    validate_mappings = TRUE, num_bootstraps = 0,
                                    distro = NULL, extra_args = character(0),
                                    warn_below = 50, data_dir = NULL) {
  sheet <- read_sample_sheet(sample_sheet, multi_lane = TRUE, data_dir = data_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  sf <- find_tool("salmon", distro)
  plan <- .plan_parallel(nrow(sheet), workers, threads, .available_threads(sf$mode, distro))
  fq2 <- function(s) if ("fastq_2" %in% names(s)) s$fastq_2 else NULL

  out_paths <- character(nrow(sheet))
  names(out_paths) <- sheet$sample
  t0 <- proc.time()[["elapsed"]]

  if (plan$workers == 1L) {
    for (i in seq_len(nrow(sheet))) {
      s <- sheet[i, , drop = FALSE]
      message(sprintf("[%d/%d] Quantifying %s", i, nrow(sheet), s$sample))
      out_paths[[s$sample]] <- run_salmon_quant(
        index_dir = index_dir, fastq_1 = s$fastq_1, fastq_2 = fq2(s),
        out_dir = file.path(out_dir, s$sample), lib_type = lib_type,
        threads = plan$threads, gc_bias = gc_bias, seq_bias = seq_bias,
        validate_mappings = validate_mappings, num_bootstraps = num_bootstraps,
        distro = distro, extra_args = extra_args
      )
    }
  } else {
    message(sprintf("%d samples, %d concurrent jobs x %d threads", nrow(sheet),
                    plan$workers, plan$threads))
    jobs <- lapply(seq_len(nrow(sheet)), function(i) {
      s <- sheet[i, , drop = FALSE]
      b <- .salmon_quant_args(index_dir, s$fastq_1, fq2(s), file.path(out_dir, s$sample),
                               lib_type, plan$threads, gc_bias, seq_bias,
                               validate_mappings, num_bootstraps, extra_args, distro)
      list(cmds = list(list(tool = "salmon", args = b$args)),
           log = file.path(b$out, "salmon_quant.log"), out = b$out)
    })
    names(jobs) <- sheet$sample
    status <- .run_jobs(jobs, plan$workers, distro = distro)
    .stop_if_failed(status, jobs)
    out_paths[] <- vapply(jobs, `[[`, "", "out")
  }

  message("All ", nrow(sheet), " sample(s) done in ",
          .fmt_secs(proc.time()[["elapsed"]] - t0), ".")

  rates <- salmon_mapping_rates(out_paths)
  if (any(!is.na(rates$percent_mapped))) {
    print(rates, row.names = FALSE)
    low <- !is.na(rates$percent_mapped) & rates$percent_mapped < warn_below
    if (any(low)) {
      warning("Low mapping rate (< ", warn_below, "%) for: ",
              paste(rates$sample[low], collapse = ", "),
              ". Check the index/species, read orientation (lib_type) and adapter trimming.",
              call. = FALSE)
    }
  }

  invisible(out_paths)
}

#' Mapping rates from Salmon quantification output
#'
#' Reads `aux_info/meta_info.json` for each sample and reports
#' `percent_mapped`. Samples whose file is missing or in an unexpected format
#' get `NA` rather than an error.
#'
#' @param quant_dirs Named character vector of per-sample output directories
#'   (as returned by [run_salmon_quant_batch()]).
#' @return A data.frame with columns `sample` and `percent_mapped`.
#' @export
salmon_mapping_rates <- function(quant_dirs) {
  nm <- names(quant_dirs) %||% basename(quant_dirs)
  rate <- vapply(quant_dirs, function(d) {
    f <- file.path(d, "aux_info", "meta_info.json")
    if (!file.exists(f)) return(NA_real_)
    txt <- paste(readLines(f, warn = FALSE), collapse = " ")
    m <- regmatches(txt, regexec('"percent_mapped"\\s*:\\s*([0-9.eE+-]+)', txt))[[1]]
    if (length(m) == 2) suppressWarnings(as.numeric(m[2])) else NA_real_
  }, numeric(1), USE.NAMES = FALSE)
  data.frame(sample = nm, percent_mapped = round(rate, 2), stringsAsFactors = FALSE)
}
