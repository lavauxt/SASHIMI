#' Read and validate a sample sheet
#'
#' @param x A data.frame, or a path to a CSV file, with at least the columns
#'   `sample` and `fastq_1`, and optionally `fastq_2` for paired-end reads
#'   (leave blank/`NA` for single-end samples in an otherwise paired-end
#'   sheet). See `system.file("extdata", "sample_sheet_template.csv",
#'   package = "sashimi")` for a starting template.
#' @param multi_lane If `TRUE`, a `fastq_1`/`fastq_2` cell may list several
#'   files (e.g. one per lane) separated by `;`; every file is checked.
#'   Used by the single-cell (alevin-fry) functions.
#' @param require_fastq_2 If `TRUE`, every sample must have a `fastq_2`
#'   (single-cell chemistries always have two reads).
#' @param data_dir Optional data folder: FASTQ paths in the sheet that are not
#'   absolute are taken relative to it, so the sheet can list bare file names.
#' @return The validated data.frame (column types as read; `sample` values
#'   are guaranteed unique and every FASTQ path is checked to exist).
#' @export
read_sample_sheet <- function(x, multi_lane = FALSE, require_fastq_2 = FALSE, data_dir = NULL) {
  sheet <- if (is.character(x)) {
    utils::read.csv(x, stringsAsFactors = FALSE)
  } else {
    x
  }

  if (!is.null(data_dir)) {
    for (col in intersect(c("fastq_1", "fastq_2"), names(sheet))) {
      sheet[[col]] <- vapply(sheet[[col]], .prefix_cell, "", dir = data_dir, multi = multi_lane,
                             USE.NAMES = FALSE)
    }
  }

  required <- c("sample", "fastq_1", if (require_fastq_2) "fastq_2")
  missing_cols <- setdiff(required, names(sheet))
  if (length(missing_cols) > 0) {
    stop("Sample sheet is missing required column(s): ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  blank <- is.na(sheet$sample) | !nzchar(sheet$sample)
  if (any(blank)) {
    stop("Sample sheet has ", sum(blank), " row(s) with a blank/NA `sample` value.", call. = FALSE)
  }

  if (anyDuplicated(sheet$sample) > 0) {
    dupes <- unique(sheet$sample[duplicated(sheet$sample)])
    stop("Sample sheet has duplicate `sample` value(s): ",
         paste(dupes, collapse = ", "), call. = FALSE)
  }

  all_exist <- function(cell) {
    files <- .split_files(cell, multi_lane)
    length(files) > 0 && all(file.exists(files))
  }

  missing_r1 <- !vapply(sheet$fastq_1, all_exist, logical(1))
  if (any(missing_r1)) {
    stop("fastq_1 not found for sample(s): ",
         paste(sheet$sample[missing_r1], collapse = ", "), call. = FALSE)
  }

  if ("fastq_2" %in% names(sheet)) {
    has_r2 <- !is.na(sheet$fastq_2) & nzchar(sheet$fastq_2)
    if (require_fastq_2 && !all(has_r2)) {
      stop("fastq_2 is empty for sample(s): ",
           paste(sheet$sample[!has_r2], collapse = ", "), call. = FALSE)
    }
    missing_r2 <- has_r2 & !vapply(sheet$fastq_2, function(cell) {
      if (is.na(cell) || !nzchar(cell)) TRUE else all_exist(cell)
    }, logical(1))
    if (any(missing_r2)) {
      stop("fastq_2 not found for sample(s): ",
           paste(sheet$sample[missing_r2], collapse = ", "), call. = FALSE)
    }
  }

  sheet
}

#' @keywords internal
.split_files <- function(cell, multi_lane = FALSE) {
  if (is.na(cell) || !nzchar(cell)) return(character(0))
  if (!multi_lane) return(cell)
  trimws(strsplit(cell, ";", fixed = TRUE)[[1]])
}

#' @keywords internal
.prefix_cell <- function(cell, dir, multi = FALSE) {
  if (is.na(cell) || !nzchar(cell)) return(cell)
  files <- .split_files(cell, multi)
  files <- ifelse(.is_abs_path(files), files, file.path(dir, files))
  paste(files, collapse = if (multi) ";" else "")
}

#' Build a sample sheet from a folder of FASTQ files
#'
#' Scans `data_dir` for `*.fastq[.gz]` / `*.fq[.gz]` and pairs them up by
#' name. Recognised patterns: Illumina/10x `Sample_S1_L001_R1_001.fastq.gz`,
#' `sample_R1.fastq.gz`, `sample.R1.fastq.gz`, and `sample_1.fastq.gz` (`.`, `_` or `-` before the read tag); index reads (`_I1`, `_I2`) are
#' ignored; files without a read tag count as single-end. Several lanes of the
#' same sample are joined with `;` in one row (used as such by [salmon()] and
#' [alevin()]). Check the result before running: sample names come from the file
#' names.
#'
#' @param data_dir Folder with the FASTQ files (any path R can see, including
#'   `//wsl.localhost/<distro>/home/...`).
#' @param out_file Optional CSV path to write the sheet to.
#' @param recursive Also look in sub-folders.
#' @return A data.frame with `sample`, `fastq_1`, `fastq_2` (absolute paths;
#'   `NA` for single-end samples).
#' @export
make_sample_sheet <- function(data_dir, out_file = NULL, recursive = FALSE) {
  data_dir <- .nat(data_dir)
  files <- list.files(data_dir, pattern = "\\.(fastq|fq)(\\.gz)?$", recursive = recursive,
                      full.names = TRUE, ignore.case = TRUE)
  files <- files[!grepl("[._-]I[12](_001)?\\.(fastq|fq)", basename(files), ignore.case = TRUE)]
  if (length(files) == 0) {
    stop("No FASTQ files (*.fastq[.gz], *.fq[.gz]) found in ", data_dir, call. = FALSE)
  }
  bn <- basename(files)
  stem <- sub("\\.(fastq|fq)(\\.gz)?$", "", bn, ignore.case = TRUE)

  is_R <- grepl("[._-]R[12](_001)?$", stem, ignore.case = TRUE)
  is_n <- !is_R & grepl("[._-][12]$", stem)
  read <- rep("1", length(files))
  read[is_R] <- sub(".*[._-]R([12])(_001)?$", "\\1", stem[is_R], ignore.case = TRUE)
  read[is_n] <- sub(".*[._-]([12])$", "\\1", stem[is_n])
  sample <- stem
  sample[is_R] <- sub("[._-]R[12](_001)?$", "", stem[is_R], ignore.case = TRUE)
  sample[is_n] <- sub("[._-][12]$", "", stem[is_n])
  sample <- sub("[._-]L[0-9]{3}$", "", sample)
  sample <- sub("[._-]S[0-9]+$", "", sample)

  samples <- sort(unique(sample))
  rows <- lapply(samples, function(s) {
    r1 <- sort(files[sample == s & read == "1"])
    r2 <- sort(files[sample == s & read == "2"])
    if (length(r2) > 0 && length(r1) != length(r2)) {
      warning("Sample ", s, ": ", length(r1), " R1 file(s) but ", length(r2), " R2 file(s).", call. = FALSE)
    }
    data.frame(sample = s, fastq_1 = paste(r1, collapse = ";"),
               fastq_2 = if (length(r2) > 0) paste(r2, collapse = ";") else NA_character_,
               stringsAsFactors = FALSE)
  })
  sheet <- do.call(rbind, rows)
  message(sprintf("Sample sheet: %d sample(s), %s, from %s", nrow(sheet),
                  if (all(is.na(sheet$fastq_2))) "single-end" else "paired-end", data_dir))
  if (!is.null(out_file)) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(sheet, out_file, row.names = FALSE, na = "")
  }
  sheet
}
