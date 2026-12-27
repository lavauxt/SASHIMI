test_that("make_tx2gene parses plain and gzipped GTF, keeps versions, de-duplicates", {
  gtf <- tempfile(fileext = ".gtf")
  writeLines(c("#comment",
    'chr1\tHAVANA\tgene\t1\t100\t.\t+\t.\tgene_id "G1.1"; gene_name "A";',
    'chr1\tHAVANA\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1.1"; transcript_id "T1.2"; gene_name "A";',
    'chr1\tHAVANA\ttranscript\t1\t100\t.\t+\t.\tgene_id "G1.1"; transcript_id "T2.1"; gene_name "A";',
    'chr1\tHAVANA\texon\t1\t50\t.\t+\t.\tgene_id "G1.1"; transcript_id "T1.2";',
    'chr2\tHAVANA\ttranscript\t1\t100\t.\t-\t.\tgene_id "G2.1"; transcript_id "T3.1"; gene_name "B";'), gtf)
  out <- tempfile(fileext = ".tsv")
  df <- make_tx2gene(gtf, out)
  expect_equal(df$TXNAME, c("T1.2", "T2.1", "T3.1"))
  expect_equal(df$GENEID, c("G1.1", "G1.1", "G2.1"))
  expect_equal(df$GENENAME, c("A", "A", "B"))
  expect_equal(read_tx2gene(out)$TXNAME, df$TXNAME)
  gz <- tempfile(fileext = ".gtf.gz"); con <- gzfile(gz, "w"); writeLines(readLines(gtf), con); close(con)
  expect_equal(make_tx2gene(gz)$TXNAME, df$TXNAME)
})

test_that("make_tx2gene falls back to exons and errors on GFF3-like input", {
  gtf <- tempfile(fileext = ".gtf")
  writeLines('chr1\tx\texon\t1\t5\t.\t+\t.\tgene_id "G"; transcript_id "T";', gtf)
  expect_equal(make_tx2gene(gtf)$TXNAME, "T")
  gff <- tempfile(); writeLines("chr1\tx\tgene\t1\t5\t.\t+\t.\tID=gene1", gff)
  expect_error(make_tx2gene(gff), "GFF3")
})

test_that("ensure_tools installs once when something is missing, never when all present", {
  skip_on_os("windows")
  d <- tempfile(); make_fake_tools(d); use_fake_tools(d)
  calls <- 0
  testthat::local_mocked_bindings(install_salmon_tools = function(...) { calls <<- calls + 1; invisible(NULL) }, .package = "sashimi")
  ensure_tools(); expect_equal(calls, 0)
  withr::local_path(c("/usr/bin", "/bin"), action = "replace")
  withr::local_options(sashimi.auto_install = TRUE)
  suppressMessages(ensure_tools()); expect_equal(calls, 1)
  withr::local_options(sashimi.auto_install = FALSE)
  expect_error(suppressMessages(ensure_tools()), "Missing tool")
})
