#' Import Salmon quant.sf files into R via tximport
#'
#' Convenience wrapper that assembles a `files` vector from batch
#' quantification output and calls `tximport::tximport()`. This is the
#' hand-off point into whatever downstream analysis you drive from
#' RStudio/Positron (e.g. gene-level DGE via DESeq2, or a companion
#' transcript-level DTE/DTU package) -- `salmon` stops here and leaves
#' that modelling to it.
#'
#' Requires the Bioconductor package `tximport`
#' (`BiocManager::install("tximport")`), which is in `Suggests` rather than
#' `Imports` so the rest of the package works without it.
#'
#' @param quant_dirs Named character vector of per-sample output
#'   directories, as returned by [run_salmon_quant_batch()] (names = sample
#'   IDs). These are already R-native paths (not WSL paths) -- tximport
#'   reads `quant.sf` straight off the shared Windows filesystem, no WSL
#'   bridging needed for this step.
#' @param tx2gene Optional two-column data.frame/matrix mapping transcript
#'   IDs to gene IDs, **or the path to a tx2gene TSV** such as the one written by
#'   [prepare_references()] / [make_tx2gene()], passed to `tximport(tx2gene = )` for gene-level
#'   summarisation. Leave `NULL` for transcript-level counts.
#' @param type Passed to `tximport(type = )`; default `"salmon"`.
#' @param ... Additional arguments forwarded to `tximport::tximport()`
#'   (e.g. `countsFromAbundance`, or `txOut = TRUE`). If you quantified with
#'   `num_bootstraps > 0`, tximport imports the inferential replicates
#'   automatically when present -- pass `dropInfReps = TRUE` here to skip
#'   them instead.
#' @return The list returned by `tximport::tximport()` (`$counts`,
#'   `$abundance`, `$length`, `$countsFromAbundance`).
#' @export
import_salmon_counts <- function(quant_dirs, tx2gene = NULL, type = "salmon", ...) {
  if (!requireNamespace("tximport", quietly = TRUE)) {
    stop(
      "The 'tximport' package is required for import_salmon_counts().\n",
      "Install it with:\n",
      '  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")\n',
      '  BiocManager::install("tximport")',
      call. = FALSE
    )
  }

  if (is.character(tx2gene) && length(tx2gene) == 1) tx2gene <- read_tx2gene(tx2gene)
  if (is.data.frame(tx2gene)) tx2gene <- tx2gene[, 1:2]

  files <- file.path(quant_dirs, "quant.sf")
  names(files) <- names(quant_dirs)

  missing <- !file.exists(files)
  if (any(missing)) {
    stop(
      "quant.sf not found for sample(s): ", paste(names(files)[missing], collapse = ", "),
      "\nCheck that run_salmon_quant_batch() completed successfully for these samples.",
      call. = FALSE
    )
  }

  tximport::tximport(files, type = type, tx2gene = tx2gene, ...)
}
