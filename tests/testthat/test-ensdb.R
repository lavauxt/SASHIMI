fake_tx <- function() data.frame(
  tx_id = c("ENSMUST1", "ENSMUST2", "ENSMUST3"), gene_id = c("ENSMUSG1", "ENSMUSG1", "ENSMUSG2"),
  gene_name = c("Abc", "Abc", "Xyz"), gene_biotype = c("protein_coding", "protein_coding", "lncRNA"),
  stringsAsFactors = FALSE)

test_that("ensdb_tx2gene and ensdb_gene_table build the tables from an EnsDb", {
  testthat::local_mocked_bindings(.ensdb_transcripts = function(edb) fake_tx(), load_ensdb = function(spec) "edb",
                                  .package = "sashimi")
  out <- tempfile(fileext = ".tsv")
  t2g <- ensdb_tx2gene("EnsDb.Mmusculus.v110", out)
  expect_equal(names(t2g), c("TXNAME", "GENEID", "GENENAME", "GENEBIOTYPE"))
  expect_equal(read_tx2gene(out)$GENEID, c("ENSMUSG1", "ENSMUSG1", "ENSMUSG2"))
  g <- ensdb_gene_table("EnsDb.Mmusculus.v110")
  expect_equal(g$GENENAME, c("Abc", "Xyz"))
})

test_that("load_ensdb rejects names it cannot resolve", {
  testthat::local_mocked_bindings(.ensure_r_pkg = function(...) invisible(TRUE), .package = "sashimi")
  skip_if_not_installed("AnnotationHub")
  expect_error(load_ensdb("nonsense"), "Cannot resolve")
})

test_that("tx2gene coverage check warns when releases do not match", {
  q <- tempfile(); dir.create(q)
  writeLines(c("Name\tLength", paste0("ENSMUST", 1:10, "\t100")), file.path(q, "quant.sf"))
  good <- data.frame(TXNAME = paste0("ENSMUST", 1:10), GENEID = "g")
  bad <- data.frame(TXNAME = paste0("ENSMUST", 1:5), GENEID = "g")
  expect_equal(suppressMessages(sashimi:::.check_tx2gene_coverage(good, c(s = q))), 1)
  expect_warning(sashimi:::.check_tx2gene_coverage(bad, c(s = q)), "same Ensembl release")
})

test_that("download_reference is resumable-style, skips existing files, and validates URLs", {
  skip_on_os("windows"); skip_if(Sys.which("curl") == "" && Sys.which("wget") == "")
  withr::local_options(sashimi.log_dir = tempfile())
  src <- tempfile(fileext = ".txt"); writeLines("hello", src)
  dest <- file.path(tempfile(), "sub", "f.txt")
  p <- suppressMessages(download_reference(paste0("file://", src), dest))
  expect_equal(readLines(p), "hello")
  writeLines("changed", src)
  suppressMessages(download_reference(paste0("file://", src), dest))   # exists -> untouched
  expect_equal(readLines(p), "hello")
  expect_error(download_reference("http://x; rm -rf /", dest), "valid download URL")
})

test_that("alevin() downloads missing genome/GTF, builds the reference, and writes gene_annotation.tsv", {
  skip_on_os("windows"); skip_if_not_installed("yaml"); skip_if_not_installed("Matrix")
  skip_if(Sys.which("xargs") == "" || Sys.which("zcat") == "" || (Sys.which("curl") == "" && Sys.which("wget") == ""))
  d <- tempfile(); make_fake_tools(file.path(d, "bin")); flog <- use_fake_tools(file.path(d, "bin"))
  w <- file.path(d, "w"); dir.create(file.path(w, "data"), recursive = TRUE)
  srcg <- file.path(w, "remote_genome.fa"); writeLines(">1\nACGTACGT", srcg)
  srct <- file.path(w, "remote.gtf"); writeLines('1\tx\ttranscript\t1\t8\t.\t+\t.\tgene_id "g"; transcript_id "t";', srct)
  make_fastqs(file.path(w, "data"), "CRMR31", paired = TRUE)
  file.rename(file.path(w, "data", "CRMR31_R1.fastq.gz"), file.path(w, "data", "CRMR31.R1.fastq.gz"))
  file.rename(file.path(w, "data", "CRMR31_R2.fastq.gz"), file.path(w, "data", "CRMR31.R2.fastq.gz"))
  writeLines(c("general:", "  data_dir: data", "annotation:", "  ensdb: EnsDb.Mmusculus.v110",
    "alevin:", "  reference:", "    genome_fa: refs/genome.fa", paste0("    genome_url: file://", srcg),
    "    gtf: refs/genes.gtf", paste0("    gtf_url: file://", srct), "    index_prefix: refs/piscem/index",
    "  quant:", "    out_dir: res", "  qc:", "    run: false"), file.path(w, "c.yaml"))
  testthat::local_mocked_bindings(.ensdb_transcripts = function(edb) fake_tx(), load_ensdb = function(spec) "edb", .package = "sashimi")
  withr::local_options(sashimi.threads = 4, sashimi.log_dir = tempfile())
  res <- suppressMessages(alevin(file.path(w, "c.yaml")))
  expect_true(file.exists(file.path(w, "refs", "genome.fa")))
  expect_true(file.exists(file.path(w, "res", "gene_annotation.tsv")))
  expect_equal(names(res$quant_dirs), "CRMR31")
  calls <- readLines(flog)
  expect_true(any(grepl("^pyroe make-splici", calls)))
  expect_match(grep("^piscem map-sc", calls, value = TRUE), "CRMR31.R1.fastq.gz")
})
