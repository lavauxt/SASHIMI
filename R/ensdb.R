# Annotation from an Ensembl EnsDb: tx2gene and a gene table.

# Species prefixes of EnsDb package names -> AnnotationHub species names.
#' @keywords internal
.ensdb_species <- c(Hsapiens = "Homo sapiens", Mmusculus = "Mus musculus",
                    Rnorvegicus = "Rattus norvegicus", Drerio = "Danio rerio",
                    Dmelanogaster = "Drosophila melanogaster", Sscrofa = "Sus scrofa",
                    Ggallus = "Gallus gallus", Btaurus = "Bos taurus")

#' Load an EnsDb object
#'
#' `spec` can be the name of an installed annotation package (e.g.
#' `"EnsDb.Mmusculus.v79"`), an AnnotationHub identifier (`"AH..."`), or a
#' package-style name for a release that exists only on AnnotationHub, such as
#' `"EnsDb.Mmusculus.v110"` (Ensembl release 110): it is then looked up as
#' "Ensembl 110 EnsDb for Mus musculus" on AnnotationHub and downloaded (cached
#' by AnnotationHub). `ensembldb` and `AnnotationHub` are installed
#' automatically when missing.
#'
#' @param spec Package name, AnnotationHub id, or `EnsDb.<Species>.v<release>`.
#' @return An `EnsDb` object.
#' @export
load_ensdb <- function(spec) {
  .ensure_r_pkg("ensembldb", bioc = TRUE)
  if (requireNamespace(spec, quietly = TRUE)) return(getExportedValue(spec, spec))

  .ensure_r_pkg("AnnotationHub", bioc = TRUE)
  ah <- AnnotationHub::AnnotationHub()
  if (grepl("^AH[0-9]+$", spec)) return(ah[[spec]])

  m <- regmatches(spec, regexec("^EnsDb\\.([A-Za-z]+)\\.v([0-9]+)$", spec))[[1]]
  if (length(m) != 3 || !(m[2] %in% names(.ensdb_species))) {
    stop("Cannot resolve EnsDb '", spec, "': give an installed package name, an AnnotationHub id ",
         "(AH...), or EnsDb.<Species>.v<release> for one of: ",
         paste(names(.ensdb_species), collapse = ", "), call. = FALSE)
  }
  hit <- AnnotationHub::query(ah, c("EnsDb", .ensdb_species[[m[2]]], m[3]))
  titles <- hit$title
  hit <- hit[grepl(paste0("^Ensembl ", m[3], " EnsDb"), titles)]
  if (length(hit) == 0) {
    stop("No 'Ensembl ", m[3], " EnsDb for ", .ensdb_species[[m[2]]], "' found on AnnotationHub. ",
         "Try the AnnotationHub id directly, or a different release.", call. = FALSE)
  }
  message("Loading ", spec, " from AnnotationHub (", names(hit)[1], ") ...")
  ah[[names(hit)[1]]]
}

# Seam for tests.
#' @keywords internal
.ensdb_transcripts <- function(edb) {
  ensembldb::transcripts(edb, columns = c("tx_id", "gene_id", "gene_name", "gene_biotype"),
                         return.type = "data.frame")
}

#' tx2gene table from an EnsDb
#'
#' Columns `TXNAME`, `GENEID`, `GENENAME`, `GENEBIOTYPE` (Ensembl IDs without
#' version suffix, matching a transcriptome extracted from the Ensembl GTF of
#' the same release).
#'
#' @param ensdb An `EnsDb` object or anything accepted by [load_ensdb()].
#' @param out_file Optional TSV path to write.
#' @return Invisibly, the data.frame.
#' @export
ensdb_tx2gene <- function(ensdb, out_file = NULL) {
  edb <- if (is.character(ensdb)) load_ensdb(ensdb) else ensdb
  tx <- .ensdb_transcripts(edb)
  df <- data.frame(TXNAME = tx$tx_id, GENEID = tx$gene_id, GENENAME = tx$gene_name,
                   GENEBIOTYPE = tx$gene_biotype, stringsAsFactors = FALSE)
  df <- df[!duplicated(df$TXNAME), , drop = FALSE]
  rownames(df) <- NULL
  if (!is.null(out_file)) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  invisible(df)
}

#' Gene annotation table (ID, symbol, biotype) from an EnsDb
#'
#' One row per gene: `GENEID`, `GENENAME`, `GENEBIOTYPE`. Written next to
#' single-cell results by [alevin()] so matrix row names (Ensembl IDs) can be
#' mapped to symbols.
#'
#' @inheritParams ensdb_tx2gene
#' @return Invisibly, the data.frame.
#' @export
ensdb_gene_table <- function(ensdb, out_file = NULL) {
  tx <- ensdb_tx2gene(ensdb)
  g <- tx[!duplicated(tx$GENEID), c("GENEID", "GENENAME", "GENEBIOTYPE"), drop = FALSE]
  rownames(g) <- NULL
  if (!is.null(out_file)) {
    dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(g, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  invisible(g)
}

# Warn if a tx2gene table doesn't cover the transcripts that were quantified
# (a sign that genome/GTF/EnsDb come from different releases).
#' @keywords internal
.check_tx2gene_coverage <- function(tx2gene, quant_dirs, min_fraction = 0.95) {
  f <- file.path(quant_dirs[[1]], "quant.sf")
  if (!file.exists(f) || is.null(tx2gene)) return(invisible(NA_real_))
  ids <- utils::read.delim(f, stringsAsFactors = FALSE)$Name
  frac <- mean(ids %in% tx2gene[[1]])
  msg <- sprintf("tx2gene covers %.1f%% of the quantified transcripts.", 100 * frac)
  if (frac < min_fraction) {
    warning(msg, " Genome, GTF and annotation (EnsDb) should come from the same Ensembl release; ",
            "otherwise gene-level counts will silently lose transcripts.", call. = FALSE)
  } else message("[tx2gene] ", msg)
  invisible(frac)
}
