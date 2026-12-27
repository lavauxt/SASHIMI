#' Build a Salmon index (transcriptome-only)
#'
#' Wraps `salmon index` on a transcriptome FASTA alone. For bulk RNA-seq
#' against a well-annotated reference genome, prefer
#' [build_decoy_aware_index()] instead -- it is the approach Salmon's
#' authors recommend (selective alignment against a genome-plus-transcriptome
#' "gentrome") and avoids some spurious mappings that a transcriptome-only
#' index can't rule out.
#'
#' The Salmon version used is recorded next to the index
#' (`salmon_meta.dcf`). Salmon 2.x changed the on-disk index format, so
#' [run_salmon_quant()] refuses to use an index built by a different major
#' version and tells you to rebuild it.
#'
#' @param transcriptome_fa Path to the transcriptome FASTA (e.g. a GENCODE
#'   or Ensembl cDNA file, optionally gzipped).
#' @param index_dir Output directory for the index (created if missing).
#' @param k K-mer size (default `31`, appropriate for reads >= ~75bp; use a
#'   smaller odd value, e.g. `23`, for shorter reads).
#' @param threads Threads for `salmon index -p`. `NULL` (default) uses the
#'   threads visible to the tool (inside WSL: `nproc`, minus one on machines
#'   with 4+ threads); override globally with `options(sashimi.threads = N)`.
#' @param distro Optional WSL distro name; only used when running via WSL
#'   (see [find_tool()]).
#' @param extra_args Character vector of any extra `salmon index` arguments
#'   (e.g. `"--gencode"` if `transcriptome_fa` uses GENCODE-style headers).
#' @return Invisibly, the (R-native) path to `index_dir`.
#' @export
build_salmon_index <- function(transcriptome_fa,
                                index_dir,
                                k = 31,
                                threads = NULL,
                                distro = NULL,
                                extra_args = character(0)) {
  dir.create(index_dir, recursive = TRUE, showWarnings = FALSE)
  index_dir_native <- .nat(index_dir)
  tx_native <- .nat(transcriptome_fa)

  sf <- find_tool("salmon", distro)
  threads <- .resolve_threads(threads, sf, distro)
  args <- c(
    "index",
    "-t", .to_exec_path(tx_native, sf$mode),
    "-i", .to_exec_path(index_dir_native, sf$mode),
    "-k", as.character(k),
    "-p", as.character(threads),
    extra_args
  )

  .run_tool("salmon", args, distro = distro,
            log_file = file.path(index_dir_native, "salmon_index.log"))
  .write_meta(file.path(index_dir_native, "salmon_meta.dcf"),
              tool = "salmon", salmon_version = tool_version("salmon", distro),
              built = .now(), k = k, decoy_aware = FALSE)
  invisible(index_dir_native)
}

#' Build a decoy-aware Salmon index (recommended for bulk RNA-seq)
#'
#' Concatenates the transcriptome and genome into a "gentrome" FASTA, writes
#' a decoys file listing the genome sequence names, and builds the index on
#' the combined file -- the selective-alignment approach recommended in the
#' Salmon documentation. Any target listed in `decoys.txt` is used to
#' improve mapping specificity but never appears in the quantification
#' output itself. Transcripts come first and decoys last in the gentrome, as
#' Salmon requires.
#'
#' @param transcriptome_fa,genome_fa Paths to the transcriptome and genome
#'   FASTA files, plain or gzipped (read with `zcat -f`, which handles both).
#' @param index_dir Output directory for the index.
#' @param work_dir Directory to write the intermediate `gentrome.fa.gz` /
#'   `decoys.txt` files into. Default: a `gentrome` subdirectory of
#'   `index_dir`. These intermediates are large (genome-sized) and safe to
#'   delete once the index is built.
#' @inheritParams build_salmon_index
#' @return Invisibly, the (R-native) path to `index_dir`.
#' @export
build_decoy_aware_index <- function(transcriptome_fa,
                                     genome_fa,
                                     index_dir,
                                     work_dir = file.path(index_dir, "gentrome"),
                                     k = 31,
                                     threads = NULL,
                                     distro = NULL,
                                     extra_args = character(0)) {
  dir.create(index_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

  index_dir_native <- .nat(index_dir)
  work_dir_native  <- .nat(work_dir)
  tx_native        <- .nat(transcriptome_fa)
  genome_native    <- .nat(genome_fa)

  sf <- find_tool("salmon", distro)
  threads  <- .resolve_threads(threads, sf, distro)
  tx_p     <- .to_exec_path(tx_native, sf$mode)
  genome_p <- .to_exec_path(genome_native, sf$mode)
  work_p   <- .to_exec_path(work_dir_native, sf$mode)
  idx_p    <- .to_exec_path(index_dir_native, sf$mode)

  decoys_p   <- paste0(work_p, "/decoys.txt")
  gentrome_p <- paste0(work_p, "/gentrome.fa.gz")

  # `zcat -f` reads plain and gzipped FASTA alike. shQuote so spaces in a
  # Windows path (e.g. "C:/My Data/...") survive the POSIX shell.
  .run_shell_script(
    c(
      sprintf("zcat -f %s | grep '^>' | sed 's/^>//' | cut -d ' ' -f1 > %s", .sq(genome_p), .sq(decoys_p)),
      sprintf("zcat -f %s %s | gzip -c > %s", .sq(tx_p), .sq(genome_p), .sq(gentrome_p))
    ),
    mode = sf$mode, distro = distro,
    log_file = file.path(work_dir_native, "gentrome_build.log"),
    what = "gentrome construction"
  )

  args <- c(
    "index",
    "-t", gentrome_p,
    "-d", decoys_p,
    "-i", idx_p,
    "-k", as.character(k),
    "-p", as.character(threads),
    extra_args
  )
  .run_tool("salmon", args, distro = distro,
            log_file = file.path(index_dir_native, "salmon_index.log"))
  .write_meta(file.path(index_dir_native, "salmon_meta.dcf"),
              tool = "salmon", salmon_version = tool_version("salmon", distro),
              built = .now(), k = k, decoy_aware = TRUE)

  invisible(index_dir_native)
}

# Refuse an index built by a different Salmon major version (the on-disk format
# changed between 1.x and 2.x), with an actionable message.
#' @keywords internal
.check_index_compat <- function(index_native, distro = NULL) {
  meta <- .read_meta(file.path(index_native, "salmon_meta.dcf"))
  if (is.null(meta) || is.null(meta$salmon_version)) return(invisible(TRUE))
  built <- meta$salmon_version
  cur <- tool_version("salmon", distro)
  if (is.na(cur) || is.na(built) || is.na(.major(built)) || is.na(.major(cur))) return(invisible(TRUE))
  if (.major(built) != .major(cur)) {
    stop(
      "This index was built with Salmon ", built, " but Salmon ", cur, " is installed. ",
      "The index format changed between major versions, so rebuild it with ",
      "build_salmon_index() / build_decoy_aware_index() (or install the matching Salmon).",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
