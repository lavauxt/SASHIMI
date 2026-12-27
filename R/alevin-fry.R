# Single-cell RNA-seq with alevin-fry.
#
# Salmon 2.x removed `salmon alevin`: single-cell quantification now lives in
# the alevin-fry ecosystem. The pipeline is
#
#   piscem build      reference (splici / spliceu FASTA) -> index
#   piscem map-sc     FASTQ -> RAD file                    (mapping)
#   alevin-fry generate-permit-list   barcode correction / cell filtering
#   alevin-fry collate                group records by corrected barcode
#   alevin-fry quant                  UMI resolution -> sparse count matrix
#
# This file wraps each step and the whole chain, for one sample or a batch.

.fry_resolutions <- c("cr-like", "cr-like-em", "parsimony", "parsimony-em",
                      "parsimony-gene", "parsimony-gene-em", "trivial")

# Convert an R-native path (or vector) to the path as the tool sees it.
#' @keywords internal
.xp <- function(path, mode) .to_exec_path(.nat(path), mode)

# piscem and alevin-fry must run in the same place (both native or both WSL).
#' @keywords internal
.sc_mode <- function(distro = NULL) {
  m <- c(find_tool("piscem", distro)$mode, find_tool("alevin-fry", distro)$mode)
  if (length(unique(m)) != 1) {
    stop("piscem and alevin-fry were found in different places (native vs WSL); ",
         "install both in the same environment (install_salmon_tools()).", call. = FALSE)
  }
  m[1]
}

#' Build a piscem index for single-cell mapping
#'
#' Wraps `piscem build`. The reference is normally a *splici* (spliced +
#' intronic) or *spliceu* FASTA, plus a matching transcript-to-gene table
#' (`t2g`) that you pass to [run_alevin_fry()] later. Build both with
#' `simpleaf index`, `pyroe make-splici`, or in R with the Bioconductor
#' package `roers` (`roers::make_splici_txome()`); a plain transcriptome FASTA
#' also works for gene-level counts without intronic reads (nuclei/velocity
#' work needs splici).
#'
#' @param ref_fasta Reference FASTA (uncompressed).
#' @param index_prefix Output *prefix* (not a directory), e.g.
#'   `"C:/refs/piscem_splici/index"` -- piscem writes several files starting
#'   with it. The parent directory is created if needed.
#' @param k,m k-mer and minimizer lengths (piscem defaults 31 and 19).
#' @param threads Threads; `NULL` = automatic (see [build_salmon_index()]).
#' @param distro Optional WSL distro name.
#' @param extra_args Extra `piscem build` arguments.
#' @return Invisibly, the (R-native) index prefix.
#' @export
build_sc_index <- function(ref_fasta, index_prefix, k = 31, m = 19, threads = NULL,
                            distro = NULL, extra_args = character(0)) {
  dir.create(dirname(index_prefix), recursive = TRUE, showWarnings = FALSE)
  prefix <- file.path(.nat(dirname(index_prefix)), basename(index_prefix))
  sf <- find_tool("piscem", distro)
  threads <- .resolve_threads(threads, sf, distro)

  args <- c("build", "-s", .xp(ref_fasta, sf$mode),
            "-k", as.character(k), "-m", as.character(m),
            "-t", as.character(threads),
            "-o", .to_exec_path(prefix, sf$mode), extra_args)
  .run_tool("piscem", args, distro = distro, log_file = paste0(prefix, "_piscem_build.log"))
  .write_meta(paste0(prefix, "_salmon_meta.dcf"), tool = "piscem",
              piscem_version = tool_version("piscem", distro), built = .now(), k = k, m = m)
  invisible(prefix)
}

# --- argument builders ------------------------------------------------------

#' @keywords internal
.piscem_map_args <- function(index_prefix, fastq_1, fastq_2, map_dir, geometry,
                              threads, extra_args, mode, distro = NULL) {
  prefix_exec <- .stage_for_speed(paste0(.nat(dirname(index_prefix)), "/", basename(index_prefix)),
                                  mode, distro, prefix = TRUE)
  join <- function(x) paste(vapply(x, function(f) .xp(f, mode), ""), collapse = ",")
  c("map-sc", "-i", prefix_exec, "-g", geometry,
    "-1", join(fastq_1), "-2", join(fastq_2),
    "-t", as.character(threads), "-o", .to_exec_path(map_dir, mode), extra_args)
}

#' @keywords internal
.fry_filter_args <- function(unfiltered_pl, expect_cells, force_cells, valid_bc, mode) {
  given <- c(unfiltered_pl = !is.null(unfiltered_pl), expect_cells = !is.null(expect_cells),
             force_cells = !is.null(force_cells), valid_bc = !is.null(valid_bc))
  if (sum(given) > 1) {
    stop("Give at most one of `unfiltered_pl`, `expect_cells`, `force_cells`, `valid_bc` ",
         "(none = automatic knee-distance filtering). Got: ",
         paste(names(given)[given], collapse = ", "), call. = FALSE)
  }
  if (given[["unfiltered_pl"]]) return(c("--unfiltered-pl", .xp(unfiltered_pl, mode)))
  if (given[["valid_bc"]])     return(c("--valid-bc", .xp(valid_bc, mode)))
  if (given[["expect_cells"]]) return(c("--expect-cells", as.character(as.integer(expect_cells))))
  if (given[["force_cells"]])  return(c("--force-cells", as.character(as.integer(force_cells))))
  "--knee-distance"
}

# permit-list -> collate -> quant, as a list of list(tool, name, args).
#' @keywords internal
.fry_cmds <- function(map_dir, t2g, fry_dir, mode, expected_ori, filter_args,
                       resolution, threads, distro) {
  map_x <- .to_exec_path(map_dir, mode)
  fry_x <- .to_exec_path(fry_dir, mode)
  collate_threads <- if (.supports_flag("alevin-fry", "collate", "--threads", distro)) {
    c("-t", as.character(threads))
  }
  list(
    list(tool = "alevin-fry", name = "alevin_fry_permit",
         args = c("generate-permit-list", "--input", map_x, "--output-dir", fry_x,
                  "--expected-ori", expected_ori, filter_args)),
    list(tool = "alevin-fry", name = "alevin_fry_collate",
         args = c("collate", "-i", fry_x, "-r", map_x, collate_threads)),
    list(tool = "alevin-fry", name = "alevin_fry_quant",
         args = c("quant", "-i", fry_x, "-o", fry_x, "-t", as.character(threads),
                  "-r", resolution, "-m", .xp(t2g, mode)))
  )
}

# Sequential runner: one log per step in `log_dir`.
#' @keywords internal
.run_cmds <- function(cmds, log_dir, distro, quiet = FALSE) {
  for (cmd in cmds) {
    .run_tool(cmd$tool, cmd$args, distro = distro, quiet = quiet,
              log_file = file.path(log_dir, paste0("salmon_", cmd$name, ".log")))
  }
  invisible(TRUE)
}

#' @keywords internal
.check_fry_output <- function(fry_dir) {
  if (is.null(.find_fry_matrix(fry_dir))) {
    stop("alevin-fry finished but no quants_mat.mtx was found under ", fry_dir, call. = FALSE)
  }
  invisible(TRUE)
}

# --- public steps -----------------------------------------------------------

#' Map single-cell reads with piscem (`piscem map-sc`)
#'
#' @param index_prefix Prefix returned by [build_sc_index()].
#' @param fastq_1,fastq_2 FASTQ files (character vectors: several lanes allowed
#'   and passed comma-joined). For 10x Chromium, `fastq_1` is R1
#'   (barcode + UMI) and `fastq_2` is R2 (cDNA).
#' @param out_dir Output directory for the RAD mapping files.
#' @param geometry Read geometry: a preset such as `"chromium_v3"` /
#'   `"chromium_v2"`, or a custom string like `"1{b[16]u[12]x:}2{r:}"`.
#' @inheritParams build_sc_index
#' @return Invisibly, the (R-native) `out_dir`.
#' @export
run_piscem_map_sc <- function(index_prefix, fastq_1, fastq_2, out_dir,
                               geometry = "chromium_v3", threads = NULL,
                               distro = NULL, extra_args = character(0)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_native <- .nat(out_dir)
  sf <- find_tool("piscem", distro)
  threads <- .resolve_threads(threads, sf, distro)
  args <- .piscem_map_args(index_prefix, fastq_1, fastq_2, out_native, geometry,
                            threads, extra_args, sf$mode, distro)
  .run_tool("piscem", args, distro = distro,
            log_file = file.path(out_native, "salmon_piscem_map.log"))
  invisible(out_native)
}

#' Run alevin-fry on a piscem mapping: permit list, collate, quant
#'
#' Runs `alevin-fry generate-permit-list`, `collate` and `quant` in sequence.
#' Cell calling is chosen by (at most) one of `unfiltered_pl`, `valid_bc`,
#' `expect_cells`, `force_cells`; with none, the automatic knee-distance
#' method is used. One log per step is written to `out_dir`.
#'
#' @param map_dir Directory with the RAD output of [run_piscem_map_sc()].
#' @param t2g Transcript-to-gene table (2 columns, or 3 for USA mode with
#'   spliced/unspliced/ambiguous) matching the reference.
#' @param out_dir Output directory; the count matrix is written to
#'   `out_dir/alevin/` (or `out_dir/`, depending on the alevin-fry version).
#' @param expected_ori Expected read orientation: `"fw"` (10x v2/v3 and most
#'   protocols), `"rc"`, `"both"` or `"either"`.
#' @param unfiltered_pl Path to the full list of possible barcodes for the
#'   chemistry (e.g. the 10x whitelist).
#' @param valid_bc Path to a list of known-good barcodes.
#' @param expect_cells,force_cells Expected / forced number of cells.
#' @param resolution UMI resolution strategy: one of `"cr-like"` (default),
#'   `"cr-like-em"`, `"parsimony"`, `"parsimony-em"`, `"parsimony-gene"`,
#'   `"parsimony-gene-em"`, `"trivial"`.
#' @param threads Threads; `NULL` = automatic.
#' @param distro Optional WSL distro name.
#' @return Invisibly, the (R-native) `out_dir`; pass it to
#'   [import_alevin_fry_counts()].
#' @export
run_alevin_fry <- function(map_dir, t2g, out_dir, expected_ori = "fw",
                            unfiltered_pl = NULL, valid_bc = NULL,
                            expect_cells = NULL, force_cells = NULL,
                            resolution = "cr-like", threads = NULL, distro = NULL) {
  expected_ori <- match.arg(expected_ori, c("fw", "rc", "both", "either"))
  resolution <- match.arg(resolution, .fry_resolutions)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_native <- .nat(out_dir)
  mode <- .sc_mode(distro)
  threads <- .resolve_threads(threads, list(mode = mode), distro)

  cmds <- .fry_cmds(.nat(map_dir), t2g, out_native, mode, expected_ori,
                     .fry_filter_args(unfiltered_pl, expect_cells, force_cells, valid_bc, mode),
                     resolution, threads, distro)
  .run_cmds(cmds, out_native, distro)
  .check_fry_output(out_native)
  invisible(out_native)
}

#' Single-cell pipeline for one sample: piscem map-sc + alevin-fry
#'
#' Maps with piscem into `out_dir/map` and quantifies with alevin-fry into
#' `out_dir/quant`.
#'
#' @inheritParams run_piscem_map_sc
#' @inheritParams run_alevin_fry
#' @param map_extra_args Extra arguments for `piscem map-sc`.
#' @return Invisibly, the (R-native) quantification directory
#'   (`out_dir/quant`).
#' @export
run_alevin_fry_pipeline <- function(index_prefix, t2g, fastq_1, fastq_2, out_dir,
                                     geometry = "chromium_v3", expected_ori = "fw",
                                     unfiltered_pl = NULL, valid_bc = NULL,
                                     expect_cells = NULL, force_cells = NULL,
                                     resolution = "cr-like", threads = NULL,
                                     distro = NULL, map_extra_args = character(0)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_native <- .nat(out_dir)
  map_dir <- file.path(out_native, "map")
  run_piscem_map_sc(index_prefix, fastq_1, fastq_2, map_dir, geometry = geometry,
                     threads = threads, distro = distro, extra_args = map_extra_args)
  run_alevin_fry(map_dir, t2g, file.path(out_native, "quant"), expected_ori = expected_ori,
                  unfiltered_pl = unfiltered_pl, valid_bc = valid_bc,
                  expect_cells = expect_cells, force_cells = force_cells,
                  resolution = resolution, threads = threads, distro = distro)
}

#' Single-cell pipeline over a sample sheet, optionally in parallel
#'
#' Runs [run_alevin_fry_pipeline()] for every row. The sample sheet needs
#' `sample`, `fastq_1` (R1: barcode + UMI) and `fastq_2` (R2: cDNA); several
#' lanes per cell can be given separated by `;`. With `workers > 1`, samples
#' are processed concurrently (the full map -> permit-list -> collate -> quant
#' chain per sample, one log per sample: `<out_dir>/<sample>/salmon_pipeline.log`)
#' and threads are split between workers. A failed sample doesn't stop the
#' others.
#'
#' @param sample_sheet A data.frame or CSV path; see [read_sample_sheet()].
#' @param out_dir Parent output directory (one subdirectory per sample).
#' @param workers Number of samples processed at once, or `"auto"` (about one
#'   job per 6 available threads; helpful because `generate-permit-list` is
#'   single-threaded).
#' @param data_dir Optional data folder for relative FASTQ paths in the sheet.
#' @inheritParams run_alevin_fry_pipeline
#' @param map_extra_args Extra arguments for `piscem map-sc`.
#' @return Invisibly, a named character vector of quantification directories,
#'   one per sample -- pass to [import_alevin_fry_counts()].
#' @export
run_alevin_fry_batch <- function(sample_sheet, index_prefix, t2g, out_dir,
                                  workers = 1L, threads = NULL,
                                  geometry = "chromium_v3", expected_ori = "fw",
                                  unfiltered_pl = NULL, valid_bc = NULL,
                                  expect_cells = NULL, force_cells = NULL,
                                  resolution = "cr-like", distro = NULL,
                                  map_extra_args = character(0), data_dir = NULL) {
  expected_ori <- match.arg(expected_ori, c("fw", "rc", "both", "either"))
  resolution <- match.arg(resolution, .fry_resolutions)
  sheet <- read_sample_sheet(sample_sheet, multi_lane = TRUE, require_fastq_2 = TRUE, data_dir = data_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  mode <- .sc_mode(distro)
  plan <- .plan_parallel(nrow(sheet), workers, threads, .available_threads(mode, distro))
  filter_args <- .fry_filter_args(unfiltered_pl, expect_cells, force_cells, valid_bc, mode)

  sample_cmds <- function(s) {
    sdir <- file.path(.nat(out_dir), s$sample)
    dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
    sdir <- .nat(sdir)
    map_dir <- file.path(sdir, "map")
    dir.create(map_dir, showWarnings = FALSE)
    fry_dir <- file.path(sdir, "quant")
    dir.create(fry_dir, showWarnings = FALSE)
    cmds <- c(
      list(list(tool = "piscem", name = "piscem_map",
                args = .piscem_map_args(index_prefix, .split_files(s$fastq_1, TRUE),
                                         .split_files(s$fastq_2, TRUE), map_dir, geometry,
                                         plan$threads, map_extra_args, mode, distro))),
      .fry_cmds(map_dir, t2g, fry_dir, mode, expected_ori, filter_args, resolution,
                plan$threads, distro)
    )
    list(cmds = cmds, sdir = sdir, quant = fry_dir)
  }

  out_paths <- character(nrow(sheet))
  names(out_paths) <- sheet$sample
  t0 <- proc.time()[["elapsed"]]

  if (plan$workers == 1L) {
    for (i in seq_len(nrow(sheet))) {
      s <- sheet[i, , drop = FALSE]
      message(sprintf("[%d/%d] Single-cell pipeline: %s", i, nrow(sheet), s$sample))
      sc <- sample_cmds(s)
      .run_cmds(sc$cmds, sc$sdir, distro)
      .check_fry_output(sc$quant)
      out_paths[[s$sample]] <- sc$quant
    }
  } else {
    message(sprintf("%d samples, %d concurrent jobs x %d threads", nrow(sheet),
                    plan$workers, plan$threads))
    jobs <- lapply(seq_len(nrow(sheet)), function(i) {
      sc <- sample_cmds(sheet[i, , drop = FALSE])
      list(cmds = sc$cmds, log = file.path(sc$sdir, "salmon_pipeline.log"), out = sc$quant)
    })
    names(jobs) <- sheet$sample
    status <- .run_jobs(jobs, plan$workers, distro = distro)
    .stop_if_failed(status, jobs)
    for (nm in names(jobs)) .check_fry_output(jobs[[nm]]$out)
    out_paths[] <- vapply(jobs, `[[`, "", "out")
  }

  message("All ", nrow(sheet), " sample(s) done in ",
          .fmt_secs(proc.time()[["elapsed"]] - t0), ".")
  invisible(out_paths)
}

# --- import -----------------------------------------------------------------

#' @keywords internal
.find_fry_matrix <- function(dir) {
  for (sub in c("alevin", ".")) {
    f <- file.path(dir, sub, "quants_mat.mtx")
    if (file.exists(f)) return(normalizePath(f, winslash = "/"))
  }
  NULL
}

#' Import alevin-fry counts into R
#'
#' Reads the Matrix Market output of `alevin-fry quant`
#' (`quants_mat.mtx` + `quants_mat_rows.txt` + `quants_mat_cols.txt`) and
#' returns a sparse **features x cells** matrix with dimnames (the orientation
#' Seurat/SingleCellExperiment expect). With a 3-column `t2g` (USA mode) the
#' matrix has three rows per gene (spliced, unspliced, ambiguous); for that
#' and for ready-made `SingleCellExperiment` objects, `fishpond::loadFry()`
#' understands the same directory.
#'
#' Requires the `Matrix` package.
#'
#' @param quant_dirs Quantification directory/directories (as returned by
#'   [run_alevin_fry()], [run_alevin_fry_pipeline()] or
#'   [run_alevin_fry_batch()]).
#' @return A sparse matrix for a single directory, or a named list of them
#'   for several.
#' @export
import_alevin_fry_counts <- function(quant_dirs) {
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The 'Matrix' package is required: install.packages(\"Matrix\")", call. = FALSE)
  }
  read_one <- function(d) {
    f <- .find_fry_matrix(d)
    if (is.null(f)) stop("quants_mat.mtx not found under ", d, call. = FALSE)
    base <- sub("\\.mtx$", "", f)
    m <- .read_mtx(f)
    rows <- readLines(paste0(base, "_rows.txt"), warn = FALSE)
    cols <- readLines(paste0(base, "_cols.txt"), warn = FALSE)
    if (length(rows) != nrow(m) || length(cols) != ncol(m)) {
      stop("quants_mat dimensions do not match its rows/cols files in ", d, call. = FALSE)
    }
    dimnames(m) <- list(rows, cols)
    Matrix::t(m) # alevin-fry writes cells x features
  }
  res <- lapply(quant_dirs, read_one)
  if (length(res) == 1 && is.null(names(quant_dirs))) res[[1]] else res
}
