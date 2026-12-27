# Reference preparation: genome FASTA + GTF -> transcriptome FASTA (bulk) and
# splici reference (single-cell), then the Salmon / piscem indexes.

# Genome as an uncompressed FASTA path (gffread and pyroe need random access).
# Gzipped genomes are expanded into `work_dir` (inside WSL, with zcat).
#' @keywords internal
.plain_genome <- function(genome_fa, work_dir, mode, distro) {
  if (!grepl("\\.gz$", genome_fa, ignore.case = TRUE)) return(.nat(genome_fa))
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(.nat(work_dir), sub("\\.gz$", "", basename(genome_fa), ignore.case = TRUE))
  if (!file.exists(out)) {
    message("Decompressing genome to ", out, " ...")
    .run_shell_script(
      sprintf("zcat %s > %s", .sq(.to_exec_path(.nat(genome_fa), mode)), .sq(.to_exec_path(out, mode))),
      mode = mode, distro = distro, quiet = TRUE,
      log_file = file.path(.nat(work_dir), "genome_decompress.log"), what = "genome decompression")
  }
  out
}

#' Extract a transcriptome FASTA from a genome and a GTF (gffread)
#'
#' Runs `gffread -w <out> -g <genome> <gtf>`. Use the result as
#' `transcriptome_fa` for [build_decoy_aware_index()].
#'
#' @param genome_fa Genome FASTA (plain or `.gz`).
#' @param gtf Gene annotation (GTF/GFF3, plain or `.gz`).
#' @param out_fa Output transcriptome FASTA path.
#' @param distro Optional WSL distro name.
#' @return Invisibly, the (R-native) path of `out_fa`.
#' @export
make_transcriptome_fasta <- function(genome_fa, gtf, out_fa, distro = NULL) {
  dir.create(dirname(out_fa), recursive = TRUE, showWarnings = FALSE)
  out_native <- file.path(.nat(dirname(out_fa)), basename(out_fa))
  sf <- find_tool("gffread", distro)
  genome <- .plain_genome(genome_fa, file.path(dirname(out_native), "genome_plain"), sf$mode, distro)
  .run_tool("gffread", c("-w", .to_exec_path(out_native, sf$mode),
                          "-g", .to_exec_path(genome, sf$mode), .xp(gtf, sf$mode)),
            distro = distro, log_file = paste0(out_native, ".gffread.log"))
  if (!file.exists(out_native) || file.size(out_native) == 0) {
    stop("gffread produced no transcripts; check that the GTF and genome use the same sequence names.",
         call. = FALSE)
  }
  invisible(out_native)
}

#' Build a splici reference for alevin-fry (pyroe)
#'
#' Runs `pyroe make-splici`, which writes a spliced + intronic transcript FASTA
#' and the matching transcript-to-gene table(s) from a genome and a GTF.
#'
#' @param genome_fa,gtf Genome FASTA (plain or `.gz`) and annotation GTF.
#' @param out_dir Output directory.
#' @param read_length Length of the cDNA read (91 for 10x v3 R2); the intron
#'   flank is `read_length - flank_trim_length`.
#' @param flank_trim_length Flank trim (default 5).
#' @param distro Optional WSL distro name.
#' @param extra_args Extra `pyroe make-splici` arguments.
#' @return Invisibly, a list with `fasta` and `t2g` (the 3-column table when
#'   pyroe wrote one, else the 2-column one), both R-native paths.
#' @export
make_splici_reference <- function(genome_fa, gtf, out_dir, read_length = 91,
                                   flank_trim_length = 5, distro = NULL,
                                   extra_args = character(0)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_native <- .nat(out_dir)
  sf <- find_tool("pyroe", distro)
  .ensure_pyroe_works(distro)
  # bedtools (>= 2.30) makes pyroe extract sequences much faster; without it pyroe
  # falls back to Biopython. Optional, so a failure here is only a warning.
  tryCatch(find_tool("bedtools", distro),
           error = function(e) warning("bedtools not available; pyroe will use its slower Biopython fallback.", call. = FALSE))
  genome <- .plain_genome(genome_fa, file.path(out_native, "genome_plain"), sf$mode, distro)
  args <- c("make-splici", .to_exec_path(genome, sf$mode), .xp(gtf, sf$mode),
            as.character(read_length), .to_exec_path(out_native, sf$mode),
            "--flank-trim-length", as.character(flank_trim_length), extra_args)
  .run_tool("pyroe", args, distro = distro, log_file = file.path(out_native, "salmon_splici.log"))

  fasta <- list.files(out_native, pattern = "splici.*\\.fa$", full.names = TRUE)
  t2g3 <- list.files(out_native, pattern = "t2g_3col\\.tsv$", full.names = TRUE)
  t2g2 <- setdiff(list.files(out_native, pattern = "t2g.*\\.tsv$", full.names = TRUE), t2g3)
  t2g <- c(t2g3, t2g2)
  if (length(fasta) == 0 || length(t2g) == 0) {
    stop("pyroe finished but no splici FASTA / t2g table was found in ", out_native,
         "; see ", file.path(out_native, "salmon_splici.log"), call. = FALSE)
  }
  invisible(list(fasta = fasta[1], t2g = t2g[1]))
}

#' Prepare all references from a genome FASTA and a GTF
#'
#' One call that (1) extracts the transcriptome (gffread), (2) builds the
#' decoy-aware Salmon index for bulk RNA-seq, (3) builds the splici reference
#' (pyroe), and (4) builds the piscem index for alevin-fry. It also writes
#' `tx2gene.tsv` from the GTF ([make_tx2gene()]). Missing tools are installed
#' first ([ensure_tools()]). Steps whose outputs
#' already exist (same `out_dir`) are skipped unless `overwrite = TRUE`, so the
#' call is safe to repeat. Each step writes its own log inside `out_dir`.
#'
#' @param genome_fa,gtf Genome FASTA (plain or `.gz`) and GTF.
#' @param out_dir Output directory; creates `transcriptome/`, `salmon_index/`,
#'   `splici/` and `piscem_index/` inside it.
#' @param bulk,sc Build the bulk (Salmon) and/or single-cell (piscem) references.
#' @param read_length cDNA read length for the splici reference.
#' @param threads Threads; `NULL` = automatic.
#' @param overwrite Rebuild even if outputs exist.
#' @param distro Optional WSL distro name.
#' @return Invisibly, a list with `transcriptome_fa`, `salmon_index`, `splici_fa`,
#'   `t2g`, `piscem_index` and `tx2gene` (path of a tx2gene TSV, readable by
#'   [read_tx2gene()] and accepted directly by [import_salmon_counts()]) (entries are `NULL` for steps not requested).
#'   Pass `salmon_index` to [run_salmon_quant_batch()], `piscem_index` and `t2g`
#'   to [run_alevin_fry_batch()].
#' @export
prepare_references <- function(genome_fa, gtf, out_dir, bulk = TRUE, sc = TRUE,
                                read_length = 91, threads = NULL, overwrite = FALSE,
                                distro = NULL) {
  ensure_tools(distro = distro)  # install anything missing up front, in one logged step
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out <- .nat(out_dir)
  res <- list(transcriptome_fa = NULL, salmon_index = NULL, splici_fa = NULL,
              t2g = NULL, piscem_index = NULL, tx2gene = NULL)

  tx2g_file <- file.path(out, "tx2gene.tsv")
  if (overwrite || !file.exists(tx2g_file)) {
    message("[references] writing tx2gene from the GTF ...")
    make_tx2gene(gtf, tx2g_file)
  } else message("[references] tx2gene exists, skipping")
  res$tx2gene <- tx2g_file

  if (bulk) {
    tx <- file.path(out, "transcriptome", "transcripts.fa")
    if (overwrite || !file.exists(tx)) {
      message("[references] extracting transcriptome with gffread ...")
      make_transcriptome_fasta(genome_fa, gtf, tx, distro = distro)
    } else message("[references] transcriptome exists, skipping")
    res$transcriptome_fa <- tx

    idx <- file.path(out, "salmon_index")
    if (overwrite || !file.exists(file.path(idx, "salmon_meta.dcf"))) {
      message("[references] building decoy-aware Salmon index ...")
      build_decoy_aware_index(tx, genome_fa, idx, threads = threads, distro = distro)
    } else message("[references] Salmon index exists, skipping")
    res$salmon_index <- idx
  }

  if (sc) {
    sp <- file.path(out, "splici")
    existing <- list.files(sp, pattern = "splici.*\\.fa$", full.names = TRUE)
    if (overwrite || length(existing) == 0) {
      message("[references] building splici reference with pyroe ...")
      ref <- make_splici_reference(genome_fa, gtf, sp, read_length = read_length, distro = distro)
    } else {
      t2g3 <- list.files(sp, pattern = "t2g_3col\\.tsv$", full.names = TRUE)
      t2g <- c(t2g3, setdiff(list.files(sp, pattern = "t2g.*\\.tsv$", full.names = TRUE), t2g3))
      ref <- list(fasta = existing[1], t2g = t2g[1])
      message("[references] splici reference exists, skipping")
    }
    res$splici_fa <- ref$fasta
    res$t2g <- ref$t2g

    prefix <- file.path(out, "piscem_index", "index")
    if (overwrite || !file.exists(paste0(prefix, "_salmon_meta.dcf"))) {
      message("[references] building piscem index ...")
      build_sc_index(ref$fasta, prefix, threads = threads, distro = distro)
    } else message("[references] piscem index exists, skipping")
    res$piscem_index <- prefix
  }

  invisible(res)
}

#' Generate a transcript-to-gene table from a GTF
#'
#' Pure-R parser (no external tool needed): reads `transcript` features (falling
#' back to `exon` features if the file has none) and extracts `transcript_id`,
#' `gene_id` and, when present, `gene_name`. Works on plain or `.gz` GTF from
#' Ensembl or GENCODE. Transcript IDs keep their version suffix (e.g.
#' `ENST00000456328.2`), matching the transcriptome extracted by
#' [make_transcriptome_fasta()] and therefore the Salmon `quant.sf` names.
#'
#' @param gtf Path to a GTF (plain or gzipped). GFF3 is not supported.
#' @param out_file Optional path; if given, the table is also written there as
#'   a tab-separated file with a header.
#' @return Invisibly, a data.frame with columns `TXNAME`, `GENEID` (the two
#'   columns `tximport` expects, in that order) and, if available, `GENENAME`.
#' @export
make_tx2gene <- function(gtf, out_file = NULL) {
  con <- if (grepl("\\.gz$", gtf, ignore.case = TRUE)) gzfile(gtf, "rt") else file(gtf, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[!startsWith(lines, "#")]
  if (length(lines) == 0) stop("The GTF contains no records: ", gtf, call. = FALSE)

  feat <- vapply(strsplit(lines, "\t", fixed = TRUE), function(x) if (length(x) >= 3) x[3] else NA_character_, "")
  rows <- lines[feat %in% "transcript"]
  if (length(rows) == 0) rows <- lines[feat %in% "exon"]
  if (length(rows) == 0) {
    stop("No `transcript` or `exon` records found; is this a GTF (not GFF3)? ", gtf, call. = FALSE)
  }
  attr <- vapply(strsplit(rows, "\t", fixed = TRUE), function(x) if (length(x) >= 9) x[9] else "", "")
  get <- function(key) {
    m <- regmatches(attr, regexpr(paste0(key, ' "[^"]*"'), attr))
    out <- rep(NA_character_, length(attr))
    has <- grepl(paste0(key, ' "'), attr, fixed = TRUE)
    out[has] <- sub(paste0('^', key, ' "([^"]*)"$'), "\\1", m)
    out
  }
  df <- data.frame(TXNAME = get("transcript_id"), GENEID = get("gene_id"), stringsAsFactors = FALSE)
  gn <- get("gene_name")
  if (any(!is.na(gn))) df$GENENAME <- gn
  df <- df[!is.na(df$TXNAME) & !is.na(df$GENEID), , drop = FALSE]
  df <- df[!duplicated(df$TXNAME), , drop = FALSE]
  if (nrow(df) == 0) stop("Could not find transcript_id / gene_id attributes in ", gtf, call. = FALSE)
  rownames(df) <- NULL

  if (!is.null(out_file)) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  invisible(df)
}

#' Read a tx2gene table written by [make_tx2gene()]
#'
#' @param file Path to the TSV.
#' @return A data.frame (`TXNAME`, `GENEID`, ...).
#' @export
read_tx2gene <- function(file) {
  utils::read.delim(file, stringsAsFactors = FALSE, check.names = FALSE)
}

# pyroe imports pyranges, which imports pkg_resources; recent setuptools releases
# dropped it, so a fresh conda install can leave pyroe unable to start. Detect that
# (a failing --version) and install setuptools<81 into pyroe's own environment.
#' @keywords internal
.ensure_pyroe_works <- function(distro = NULL) {
  if (!is.na(tool_version("pyroe", distro, refresh = TRUE))) return(invisible(TRUE))
  sf <- find_tool("pyroe", distro)
  prefix <- dirname(dirname(sf$bin))
  message("pyroe does not start (newer setuptools no longer provide pkg_resources, which pyranges needs). ",
          "Installing setuptools<81 into ", prefix, " ...")
  .run_shell_script(
    paste(.sq(paste0(prefix, "/bin/python")), "-m pip install", .sq("setuptools<81")),
    mode = sf$mode, distro = distro, check = TRUE, what = "pyroe repair (setuptools<81)",
    log_file = file.path(.log_dir(), format(Sys.time(), "salmon_repair_pyroe_%Y%m%d_%H%M%S.log")))
  if (is.na(tool_version("pyroe", distro, refresh = TRUE))) {
    stop("pyroe still does not start after installing setuptools<81. Run `",
         sf$bin, " --version` inside WSL to see the error.", call. = FALSE)
  }
  invisible(TRUE)
}
