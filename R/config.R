# YAML-driven runs: one config file describes a whole Salmon or alevin-fry run.

#' @keywords internal
.cfg_defaults <- function() {
  list(
    general = list(distro = NULL, threads = NULL, workers = 1L, auto_install = NULL, log_dir = NULL, data_dir = NULL),
    annotation = list(ensdb = NULL),
    salmon = list(
      reference = list(genome_fa = NULL, gtf = NULL, genome_url = NULL, gtf_url = NULL,
                       transcriptome_fa = NULL, index_dir = NULL,
                       decoy_aware = TRUE, k = 31L, extra_args = NULL, overwrite = FALSE),
      quant = list(sample_sheet = NULL, out_dir = NULL, lib_type = "A", gc_bias = TRUE,
                   seq_bias = TRUE, validate_mappings = TRUE, num_bootstraps = 0L,
                   extra_args = NULL, warn_below = 50),
      import = list(run = FALSE, tx2gene = "auto", type = "salmon", tximport_args = list(), out_rds = NULL)
    ),
    alevin = list(
      reference = list(genome_fa = NULL, gtf = NULL, genome_url = NULL, gtf_url = NULL, read_length = 91L, flank_trim_length = 5L,
                       splici_fa = NULL, t2g = NULL, index_prefix = NULL, k = 31L, m = 19L,
                       extra_args = NULL, overwrite = FALSE),
      quant = list(sample_sheet = NULL, out_dir = NULL, geometry = "chromium_v3", map_extra_args = NULL,
                   expected_ori = "fw", unfiltered_pl = NULL, valid_bc = NULL, expect_cells = NULL,
                   force_cells = NULL, resolution = "cr-like"),
      qc = list(run = TRUE, out_dir = NULL),
      import = list(run = FALSE, out_rds = NULL)
    )
  )
}

# Keys holding file-system paths (resolved against the config file's folder).
#' @keywords internal
.cfg_path_keys <- c("genome_fa", "gtf", "transcriptome_fa", "index_dir", "sample_sheet", "out_dir",
                    "out_rds", "splici_fa", "t2g", "index_prefix", "unfiltered_pl", "valid_bc", "log_dir", "data_dir")

#' @keywords internal
.is_abs_path <- function(p) grepl("^([A-Za-z]:[/\\\\]|/|\\\\\\\\|~)", p)

# Merge user values onto the defaults; reject unknown keys.
#' @keywords internal
.cfg_merge <- function(defaults, user, path = "") {
  if (is.null(user)) return(defaults)
  if (!is.list(user) || (length(user) > 0 && is.null(names(user)))) {
    stop("Config section `", sub("\\.$", "", path), "` must be a mapping of option: value.", call. = FALSE)
  }
  for (key in names(user)) {
    full <- paste0(path, key)
    if (!(key %in% names(defaults))) {
      stop("Unknown config option `", full, "`. Valid options here: ",
           paste(names(defaults), collapse = ", "), call. = FALSE)
    }
    d <- defaults[[key]]
    u <- user[[key]]
    if (is.list(d) && length(d) > 0 && !is.null(names(d))) {
      defaults[[key]] <- .cfg_merge(d, u, paste0(full, "."))
    } else {
      defaults[key] <- list(u)
    }
  }
  defaults
}

#' @keywords internal
.cfg_resolve_paths <- function(x, base) {
  for (key in names(x)) {
    v <- x[[key]]
    if (is.list(v) && !is.null(names(v)) && length(v) > 0) {
      x[[key]] <- .cfg_resolve_paths(v, base)
    } else if (key %in% .cfg_path_keys && is.character(v) && length(v) == 1 && !.is_abs_path(v)) {
      x[[key]] <- file.path(base, v)
    }
  }
  x
}

#' Write a commented configuration template
#'
#' Copies the template that documents **every** option of [salmon()] and
#' [alevin()] to `file`.
#'
#' @param file Destination path (default `sashimi_config.yaml` in the working
#'   directory).
#' @param overwrite Overwrite an existing file.
#' @param preset `"generic"` (placeholders) or `"mouse"`: a ready-to-edit
#'   configuration for mouse (GRCm39, Ensembl release 110) with Chromium v3
#'   defaults, downloading the matching genome and GTF automatically and using
#'   `EnsDb.Mmusculus.v110` for annotation.
#' @return Invisibly, `file`.
#' @export
write_config_template <- function(file = "sashimi_config.yaml", overwrite = FALSE,
                                   preset = c("generic", "mouse")) {
  preset <- match.arg(preset)
  src <- system.file("extdata", if (preset == "mouse") "config_mouse_ensembl110.yaml" else "config_template.yaml",
                     package = "sashimi")
  if (!nzchar(src)) stop("config_template.yaml not found in the installed package.", call. = FALSE)
  if (file.exists(file) && !overwrite) stop("`", file, "` exists; use overwrite = TRUE.", call. = FALSE)
  file.copy(src, file, overwrite = TRUE)
  message("Wrote ", file, " -- edit it, then salmon(\"", file, "\") or alevin(\"", file, "\").")
  invisible(file)
}

#' Read and validate a configuration
#'
#' Parses the YAML file, fills in defaults for omitted options, rejects unknown
#' options (typos), and resolves relative paths against the file's folder.
#' The `yaml` package is installed automatically if missing.
#'
#' @param config Path to a YAML file, the name of a built-in preset (`"mouse"`,
#'   `"generic"`; paths then resolve against the working directory), or an
#'   already-parsed list.
#' @param base_dir Folder that relative paths are resolved against (default: the
#'   config file's folder, or the working directory for presets and lists).
#' @return The complete configuration as a nested list.
#' @export
read_config <- function(config, base_dir = NULL) {
  if (is.character(config) && length(config) == 1) {
    file <- config
    if (!file.exists(file)) {
      # built-in preset by name: "mouse" / "generic"
      preset <- c(mouse = "config_mouse_ensembl110.yaml", generic = "config_template.yaml")[config]
      if (!is.na(preset)) {
        file <- system.file("extdata", preset, package = "sashimi")
        base_dir <- base_dir %||% getwd()
      } else {
        stop("Config file not found: ", normalizePath(file, winslash = "/", mustWork = FALSE),
             "\n  (working directory: ", getwd(), ")\n",
             "  Create one with write_config_template(\"", file, "\", preset = \"mouse\"), ",
             "or pass the built-in preset by name, e.g. alevin(\"mouse\").", call. = FALSE)
      }
    }
    .ensure_r_pkg("yaml")
    user <- yaml::read_yaml(file)
    cfg_dir <- dirname(normalizePath(file, winslash = "/", mustWork = TRUE))
    # a preset read straight from the package's own extdata folder resolves its
    # relative paths against the working directory, not against the package
    shipped <- normalizePath(system.file("extdata", package = "sashimi"), winslash = "/", mustWork = FALSE)
    base <- base_dir %||% (if (identical(cfg_dir, shipped)) getwd() else cfg_dir)
  } else if (is.list(config)) {
    user <- config
    base <- base_dir %||% getwd()
  } else {
    stop("`config` must be a path to a YAML file, a preset name, or a list.", call. = FALSE)
  }
  base <- normalizePath(base, winslash = "/", mustWork = FALSE)
  cfg <- .cfg_merge(.cfg_defaults(), user)
  cfg <- .cfg_resolve_paths(cfg, base)
  t2g <- cfg$salmon$import$tx2gene
  if (is.character(t2g) && length(t2g) == 1 && !identical(t2g, "auto") && !identical(t2g, "ensdb") &&
      !.is_abs_path(t2g)) {
    cfg$salmon$import$tx2gene <- file.path(base, t2g)
  }
  cfg
}

#' @keywords internal
.chr <- function(x) if (is.null(x)) character(0) else as.character(unlist(x))

#' @keywords internal
.need <- function(section, keys, label) {
  miss <- keys[vapply(keys, function(k) is.null(section[[k]]), logical(1))]
  if (length(miss) > 0) {
    stop("Config option(s) required for this run are missing: ",
         paste0(label, ".", miss, collapse = ", "), call. = FALSE)
  }
}

# Apply `general` as session options (only the ones that are set, so a null
# leaves the user's own session options alone); returns the old values so the
# caller can restore them with on.exit(options(old)).
#' @keywords internal
.apply_general <- function(g) {
  new <- list(
    sashimi.threads = if (is.null(g$threads)) NULL else as.integer(g$threads),
    sashimi.distro = g$distro,
    sashimi.auto_install = g$auto_install,
    sashimi.log_dir = g$log_dir
  )
  new <- new[!vapply(new, is.null, logical(1))]
  if (length(new) == 0) return(invisible(list()))
  options(new)
}

#' @keywords internal
.write_config_used <- function(cfg, dir) {
  if (!requireNamespace("yaml", quietly = TRUE)) return(invisible(NULL))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, "sashimi_config_used.yaml")
  tryCatch({ yaml::write_yaml(cfg, f); f }, error = function(e) NULL)
}

# Sample sheet from the config: the user's CSV (relative FASTQ paths resolved
# against general.data_dir), or one generated from data_dir when none is given.
#' @keywords internal
.config_sheet <- function(sample_sheet, data_dir, out_dir, label) {
  if (!is.null(sample_sheet)) return(list(sheet = sample_sheet, data_dir = data_dir))
  if (is.null(data_dir)) {
    stop("Set `", label, "` (a CSV) or `general.data_dir` (a folder of FASTQ files to scan).", call. = FALSE)
  }
  if (!dir.exists(data_dir)) {
    stop("general.data_dir does not exist: ", data_dir, "\n  (relative paths are resolved against the config file's folder, ",
         "or the working directory for a preset; use base_dir = or an absolute path to change that)", call. = FALSE)
  }
  f <- file.path(out_dir, "sample_sheet.csv")
  sheet <- make_sample_sheet(data_dir, out_file = f)
  message("Generated sample sheet: ", f, " (check the sample names)")
  list(sheet = sheet, data_dir = NULL)
}

#' @keywords internal
.find_splici <- function(dir) {
  fa <- list.files(dir, pattern = "splici.*\\.fa$", full.names = TRUE)
  t3 <- list.files(dir, pattern = "t2g_3col\\.tsv$", full.names = TRUE)
  t2 <- c(t3, setdiff(list.files(dir, pattern = "t2g.*\\.tsv$", full.names = TRUE), t3))
  if (length(fa) == 0 || length(t2) == 0) return(NULL)
  list(fasta = fa[1], t2g = t2[1])
}

#' Run a whole Salmon (bulk) analysis from a YAML config
#'
#' One call that, from the `salmon:` and `general:` sections of the config:
#' installs missing tools, builds the transcriptome and (decoy-aware) index if
#' the index does not exist yet, quantifies every sample of the sample sheet
#' (concurrently with `general.workers`), and optionally imports the counts
#' with tximport using a tx2gene table generated from the GTF. A copy of the
#' resolved configuration is saved next to the results as
#' `sashimi_config_used.yaml`. Create a documented config with
#' [write_config_template()].
#'
#' @param config Path to the YAML file, the name of a built-in preset (`"mouse"`
#'   or `"generic"`), or a list; see [read_config()].
#' @param base_dir Folder that relative paths in the config are resolved against.
#'   Default: the folder of the config file (the working directory for a preset
#'   name or a file inside the package's own `extdata`).
#' @return Invisibly, a list with `index`, `quant_dirs`, `tx2gene` (path or
#'   `NULL`) and `txi` (the tximport result, or `NULL`).
#' @export
salmon <- function(config, base_dir = NULL) {
  cfg <- read_config(config, base_dir)
  old_opts <- .apply_general(cfg$general)
  on.exit(options(old_opts), add = TRUE)
  g <- cfg$general; r <- cfg$salmon$reference; q <- cfg$salmon$quant; imp <- cfg$salmon$import
  .need(q, "out_dir", "salmon.quant")
  .need(r, "index_dir", "salmon.reference")
  sheet <- .config_sheet(q$sample_sheet, g$data_dir, q$out_dir, "salmon.quant.sample_sheet")

  index_ok <- file.exists(file.path(r$index_dir, "salmon_meta.dcf")) && !isTRUE(r$overwrite)
  need_gffread <- !index_ok && is.null(r$transcriptome_fa)
  ensure_tools(c("salmon", if (need_gffread) "gffread"), distro = g$distro)

  if (index_ok) {
    message("[salmon] index exists, skipping: ", r$index_dir)
  } else {
    .fetch_reference(r, if (is.null(r$transcriptome_fa)) c("genome", "gtf") else "genome", g$distro)
    tx <- r$transcriptome_fa
    if (is.null(tx)) {
      .need(r, c("genome_fa", "gtf"), "salmon.reference")
      tx <- make_transcriptome_fasta(r$genome_fa, r$gtf,
                                      file.path(dirname(r$index_dir), "transcriptome", "transcripts.fa"),
                                      distro = g$distro)
    }
    if (isTRUE(r$decoy_aware)) {
      .need(r, "genome_fa", "salmon.reference (decoy_aware: true)")
      build_decoy_aware_index(tx, r$genome_fa, r$index_dir, k = r$k, threads = g$threads,
                               distro = g$distro, extra_args = .chr(r$extra_args))
    } else {
      build_salmon_index(tx, r$index_dir, k = r$k, threads = g$threads,
                          distro = g$distro, extra_args = .chr(r$extra_args))
    }
  }

  quant_dirs <- run_salmon_quant_batch(
    sheet$sheet, r$index_dir, q$out_dir, workers = g$workers, threads = g$threads,
    lib_type = q$lib_type, gc_bias = isTRUE(q$gc_bias), seq_bias = isTRUE(q$seq_bias),
    validate_mappings = isTRUE(q$validate_mappings), num_bootstraps = q$num_bootstraps,
    distro = g$distro, extra_args = .chr(q$extra_args), warn_below = q$warn_below,
    data_dir = sheet$data_dir
  )

  tx2g <- NULL; txi <- NULL
  if (isTRUE(imp$run)) {
    t2 <- imp$tx2gene
    ens <- cfg$annotation$ensdb
    if (identical(t2, "auto") || identical(t2, "ensdb")) {
      if (identical(t2, "ensdb") && is.null(ens)) {
        stop("salmon.import.tx2gene is 'ensdb' but annotation.ensdb is not set.", call. = FALSE)
      }
      t2 <- file.path(q$out_dir, "tx2gene.tsv")
      if (!is.null(ens)) {
        ensdb_tx2gene(ens, t2)
      } else {
        .fetch_reference(r, "gtf", g$distro)
        .need(r, "gtf", "salmon.reference (import.tx2gene: auto)")
        make_tx2gene(r$gtf, t2)
      }
    }
    tx2g <- t2
    if (is.character(tx2g)) .check_tx2gene_coverage(read_tx2gene(tx2g), quant_dirs)
    txi <- do.call(import_salmon_counts,
                   c(list(quant_dirs, tx2gene = tx2g, type = imp$type), imp$tximport_args))
    out_rds <- imp$out_rds %||% file.path(q$out_dir, "txi.rds")
    saveRDS(txi, out_rds)
    message("[salmon] tximport result saved: ", out_rds)
  }

  .write_config_used(cfg, q$out_dir)
  invisible(list(index = r$index_dir, quant_dirs = quant_dirs, tx2gene = tx2g, txi = txi))
}

#' Run a whole single-cell analysis (piscem + alevin-fry + alevinQC) from a YAML config
#'
#' From the `alevin:` and `general:` sections of the config: installs missing
#' tools, builds the splici reference (pyroe) and the piscem index when the
#' index does not exist, maps and quantifies every sample (concurrently with
#' `general.workers`), writes an alevinQC report per sample (`alevin.qc`), and
#' optionally imports the count matrices. A copy of the resolved configuration
#' is saved as `sashimi_config_used.yaml`.
#'
#' @inheritParams salmon
#' @return Invisibly, a list with `index_prefix`, `t2g`, `quant_dirs`, `qc`
#'   (named vector of report paths, or `NULL`) and `counts` (or `NULL`).
#' @export
alevin <- function(config, base_dir = NULL) {
  cfg <- read_config(config, base_dir)
  old_opts <- .apply_general(cfg$general)
  on.exit(options(old_opts), add = TRUE)
  g <- cfg$general; r <- cfg$alevin$reference; q <- cfg$alevin$quant
  qc <- cfg$alevin$qc; imp <- cfg$alevin$import
  .need(q, "out_dir", "alevin.quant")
  .need(r, "index_prefix", "alevin.reference")
  sheet <- .config_sheet(q$sample_sheet, g$data_dir, q$out_dir, "alevin.quant.sample_sheet")

  prefix <- r$index_prefix
  built <- file.exists(paste0(prefix, "_salmon_meta.dcf")) && !isTRUE(r$overwrite)
  sp_dir <- file.path(dirname(prefix), "splici")
  have_ref <- !is.null(r$splici_fa) && !is.null(r$t2g)
  ensure_tools(c("piscem", "alevin-fry", if (!built && !have_ref) "pyroe"), distro = g$distro)

  fasta <- r$splici_fa; t2g <- r$t2g
  if (!built) {
    if (is.null(fasta) || is.null(t2g)) {
      sp <- if (!isTRUE(r$overwrite)) .find_splici(sp_dir) else NULL
      if (is.null(sp)) {
        .fetch_reference(r, c("genome", "gtf"), g$distro)
        .need(r, c("genome_fa", "gtf"), "alevin.reference")
        sp <- make_splici_reference(r$genome_fa, r$gtf, sp_dir, read_length = r$read_length,
                                     flank_trim_length = r$flank_trim_length, distro = g$distro)
      }
      fasta <- fasta %||% sp$fasta
      t2g <- t2g %||% sp$t2g
    }
    build_sc_index(fasta, prefix, k = r$k, m = r$m, threads = g$threads,
                    distro = g$distro, extra_args = .chr(r$extra_args))
  } else {
    message("[alevin] piscem index exists, skipping: ", prefix)
    if (is.null(t2g)) {
      sp <- .find_splici(sp_dir)
      if (is.null(sp)) stop("alevin.reference.t2g is required (no splici reference found in ", sp_dir, ").", call. = FALSE)
      t2g <- sp$t2g
    }
  }

  quant_dirs <- run_alevin_fry_batch(
    sheet$sheet, prefix, t2g, q$out_dir, workers = g$workers, threads = g$threads,
    geometry = q$geometry, expected_ori = q$expected_ori,
    unfiltered_pl = q$unfiltered_pl, valid_bc = q$valid_bc,
    expect_cells = q$expect_cells, force_cells = q$force_cells,
    resolution = q$resolution, distro = g$distro, map_extra_args = .chr(q$map_extra_args),
    data_dir = sheet$data_dir
  )

  qc_files <- NULL
  if (isTRUE(qc$run)) {
    qc_files <- run_alevin_qc_batch(quant_dirs, out_dir = qc$out_dir %||% file.path(q$out_dir, "qc"))
  }

  counts <- NULL
  if (isTRUE(imp$run)) {
    counts <- import_alevin_fry_counts(quant_dirs)
    out_rds <- imp$out_rds %||% file.path(q$out_dir, "counts.rds")
    saveRDS(counts, out_rds)
    message("[alevin] count matrices saved: ", out_rds)
  }

  if (!is.null(cfg$annotation$ensdb)) {
    tryCatch(ensdb_gene_table(cfg$annotation$ensdb, file.path(q$out_dir, "gene_annotation.tsv")),
             error = function(e) warning("Could not write gene_annotation.tsv: ", conditionMessage(e), call. = FALSE))
  }

  .write_config_used(cfg, q$out_dir)
  invisible(list(index_prefix = prefix, t2g = t2g, quant_dirs = quant_dirs, qc = qc_files, counts = counts))
}

#' Run Salmon or alevin-fry from one config file
#'
#' Single entry point: `tool = "salmon"` calls [salmon()], `tool =
#' "alevin"` calls [alevin()], both reading the same YAML file (each uses
#' its own section plus `general`).
#'
#' @param config Path to the YAML file (see [write_config_template()]).
#' @param tool `"salmon"` or `"alevin"`.
#' @return The result of [salmon()] / [alevin()].
#' @export
salmon_run <- function(config, tool = c("salmon", "alevin"), base_dir = NULL) {
  tool <- match.arg(tool)
  switch(tool, salmon = salmon(config, base_dir), alevin = alevin(config, base_dir))
}
