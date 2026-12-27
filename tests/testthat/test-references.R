skip_on_os("windows")

test_that("prepare_references builds transcriptome, Salmon index, splici and piscem index; reruns skip", {
  skip_if(Sys.which("zcat") == "")
  d <- tempfile(); make_fake_tools(d); flog <- use_fake_tools(d)
  base <- tempfile(); dir.create(base)
  gn <- file.path(base, "genome.fa.gz"); con <- gzfile(gn, "w"); writeLines(">chr1\nACGTACGT", con); close(con)
  gtf <- file.path(base, "genes.gtf"); writeLines("chr1\tx\ttranscript\t1\t8\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";", gtf)
  out <- file.path(base, "refs")
  r <- suppressMessages(prepare_references(gn, gtf, out, threads = 2))
  expect_true(file.exists(r$transcriptome_fa))
  expect_true(file.exists(r$tx2gene))
  expect_true(file.exists(file.path(r$salmon_index, "salmon_meta.dcf")))
  expect_match(r$t2g, "t2g_3col\\.tsv$")
  expect_true(file.exists(paste0(r$piscem_index, "_salmon_meta.dcf")))
  tools_called <- vapply(strsplit(readLines(flog), " "), `[`, "", 1)
  expect_equal(tools_called, c("gffread", "salmon", "pyroe", "piscem"))
  n <- length(readLines(flog))
  suppressMessages(prepare_references(gn, gtf, out, threads = 2))
  expect_equal(length(readLines(flog)), n)  # everything skipped
})

test_that("missing tool + auto_install = FALSE gives an actionable error", {
  withr::local_path(c("/usr/bin", "/bin"), action = "replace")
  withr::local_options(sashimi.auto_install = FALSE, sashimi.log_dir = tempfile())
  rm(list = ls(envir = sashimi:::.cache, all.names = TRUE), envir = sashimi:::.cache)
  expect_error(find_tool("gffread"), "auto_install")
})

test_that("auto_install = TRUE runs the installer once and then finds the tool", {
  d <- tempfile(); make_fake_tools(d)
  withr::local_path(c("/usr/bin", "/bin"), action = "replace")
  withr::local_options(sashimi.auto_install = TRUE, sashimi.log_dir = tempfile())
  rm(list = ls(envir = sashimi:::.cache, all.names = TRUE), envir = sashimi:::.cache)
  calls <- 0
  testthat::local_mocked_bindings(
    install_salmon_tools = function(...) { calls <<- calls + 1; Sys.setenv(PATH = paste(d, Sys.getenv("PATH"), sep = ":")); invisible(NULL) },
    .package = "sashimi")
  withr::defer(Sys.setenv(PATH = Sys.getenv("PATH")))
  expect_equal(find_tool("pyroe")$mode, "native")
  expect_equal(calls, 1)
})

test_that("install script is built with a persistent timestamped log", {
  withr::local_options(sashimi.log_dir = tempfile())
  d <- sashimi:::.log_dir()
  expect_true(dir.exists(d))
})
