skip_on_os("windows")

test_that("find_tool / tool_version resolve the fake binaries on PATH", {
  d <- tempfile(); make_fake_tools(d); use_fake_tools(d)
  expect_equal(find_tool("salmon")$mode, "native")
  expect_equal(tool_version("salmon"), "2.7.0")
  expect_equal(tool_version("alevin-fry"), "0.18.3")
  expect_equal(tool_version("piscem"), "0.12.0")
})

test_that("find_tool errors helpfully when the tool is missing", {
  withr::local_path(c("/usr/bin", "/bin"), action = "replace")
  withr::local_options(sashimi.auto_install = FALSE)
  rm(list = ls(envir = sashimi:::.cache, all.names = TRUE), envir = sashimi:::.cache)
  expect_error(find_tool("salmon"), "install_salmon_tools")
})

test_that("build_salmon_index logs, records the version and passes threads", {
  d <- tempfile(); make_fake_tools(d); flog <- use_fake_tools(d)
  tx <- tempfile(fileext = ".fa"); writeLines(">tx1\nACGT", tx)
  idx <- tempfile("idx")
  suppressMessages(build_salmon_index(tx, idx, threads = 3))
  log <- readLines(file.path(idx, "salmon_index.log"))
  expect_true(any(grepl("^# tool: salmon 2.7.0", log)))
  expect_true(any(grepl("exit status: 0", log)))
  expect_match(readLines(flog), "salmon index .* -p 3", all = FALSE)
  meta <- sashimi:::.read_meta(file.path(idx, "salmon_meta.dcf"))
  expect_equal(meta$salmon_version, "2.7.0")
})

test_that("decoy-aware index handles plain and gzipped FASTA and spaces in paths", {
  skip_if(Sys.which("zcat") == "")
  d <- tempfile(); make_fake_tools(d); flog <- use_fake_tools(d)
  base <- file.path(tempfile(), "with space"); dir.create(base, recursive = TRUE)
  tx <- file.path(base, "tx.fa"); gn <- file.path(base, "genome.fa.gz")
  writeLines(">tx1 desc\nACGT", tx)
  con <- gzfile(gn, "w"); writeLines(">chr1 x\nACGTACGT", con); close(con)
  idx <- file.path(base, "idx")
  suppressMessages(build_decoy_aware_index(tx, gn, idx, threads = 2))
  expect_equal(readLines(file.path(idx, "gentrome", "decoys.txt")), "chr1")
  expect_match(readLines(flog), "-d .*decoys.txt", all = FALSE)
})

test_that("quant refuses an index built by another Salmon major version", {
  d <- tempfile(); make_fake_tools(d, salmon_version = "2.7.0"); use_fake_tools(d)
  idx <- tempfile("idx"); dir.create(idx)
  sashimi:::.write_meta(file.path(idx, "salmon_meta.dcf"), tool = "salmon", salmon_version = "1.10.1")
  fq <- make_fastqs(tempfile(), "s1")
  expect_error(run_salmon_quant(idx, fq$fastq_1, fq$fastq_2, tempfile(), threads = 2), "rebuild")
})

test_that("run_salmon_quant builds the expected command and drops unsupported flags", {
  d <- tempfile(); make_fake_tools(d, salmon_help = "  -p  --gcBias  --numBootstraps"); flog <- use_fake_tools(d)
  idx <- tempfile("idx"); dir.create(idx)
  fq <- make_fastqs(tempfile(), "s1"); out <- tempfile("out")
  expect_warning(
    suppressMessages(run_salmon_quant(idx, fq$fastq_1, fq$fastq_2, out, threads = 4, num_bootstraps = 20)),
    "--seqBias"
  )
  cmd <- tail(readLines(flog), 1)
  expect_match(cmd, "quant -i .* -l A -1 .* -2 .* -p 4")
  expect_match(cmd, "--gcBias")
  expect_match(cmd, "--numBootstraps 20")
  expect_false(grepl("--seqBias", cmd))
  expect_true(file.exists(file.path(out, "quant.sf")))
})

test_that("single-end samples use -r", {
  d <- tempfile(); make_fake_tools(d); flog <- use_fake_tools(d)
  idx <- tempfile("idx"); dir.create(idx)
  fq <- make_fastqs(tempfile(), "s1", paired = FALSE)
  suppressMessages(run_salmon_quant(idx, fq$fastq_1, NULL, tempfile(), threads = 2))
  expect_match(tail(readLines(flog), 1), " -r ")
})

test_that("a failing tool raises an error that points at the log", {
  d <- tempfile(); make_fake_tools(d, salmon_exit = 3, salmon_exit_for = "quant"); use_fake_tools(d)
  idx <- tempfile("idx"); dir.create(idx)
  fq <- make_fastqs(tempfile(), "s1"); out <- tempfile("out")
  expect_error(suppressMessages(run_salmon_quant(idx, fq$fastq_1, fq$fastq_2, out, threads = 2)),
               "exit status 3")
  expect_true(any(grepl("exit status: 3", readLines(file.path(out, "salmon_quant.log")))))
})

test_that("batch runs samples concurrently with split threads and per-sample logs", {
  skip_if(Sys.which("xargs") == "")
  d <- tempfile(); make_fake_tools(d); flog <- use_fake_tools(d)
  idx <- tempfile("idx"); dir.create(idx)
  sheet <- make_fastqs(tempfile(), c("a", "b", "c", "d"))
  out <- tempfile("out")
  withr::local_options(sashimi.threads = 8)
  res <- suppressMessages(run_salmon_quant_batch(sheet, idx, out, workers = 2))
  expect_equal(names(res), c("a", "b", "c", "d"))
  for (s in sheet$sample) {
    expect_true(file.exists(file.path(out, s, "quant.sf")))
    expect_true(any(grepl("exit status: 0", readLines(file.path(out, s, "salmon_quant.log")))))
  }
  # 8 threads / 2 workers = 4 per job
  expect_true(all(grepl("-p 4", grep("quant", readLines(flog), value = TRUE))))
})

test_that("batch reports every failed sample without aborting the others", {
  skip_if(Sys.which("xargs") == "")
  d <- tempfile(); make_fake_tools(d, salmon_exit = 2, salmon_exit_for = "bad"); use_fake_tools(d)
  idx <- tempfile("idx"); dir.create(idx)
  sheet <- make_fastqs(tempfile(), c("ok1", "bad1", "ok2"))
  out <- tempfile("out")
  withr::local_options(sashimi.threads = 4)
  expect_error(suppressMessages(run_salmon_quant_batch(sheet, idx, out, workers = 3)), "1 of 3 job.*bad1")
  expect_true(file.exists(file.path(out, "ok1", "quant.sf")))
  expect_true(file.exists(file.path(out, "ok2", "quant.sf")))
})

test_that("salmon_mapping_rates reads meta_info.json and tolerates missing files", {
  d <- tempfile(); dir.create(file.path(d, "a", "aux_info"), recursive = TRUE); dir.create(file.path(d, "b"))
  writeLines('{"percent_mapped": 91.25}', file.path(d, "a", "aux_info", "meta_info.json"))
  r <- salmon_mapping_rates(c(a = file.path(d, "a"), b = file.path(d, "b")))
  expect_equal(r$percent_mapped, c(91.25, NA))
})

test_that("alevin-fry pipeline runs map -> permit-list -> collate -> quant and imports counts", {
  skip_if_not_installed("Matrix")
  d <- tempfile(); make_fake_tools(d); flog <- use_fake_tools(d)
  ref <- tempfile(fileext = ".fa"); writeLines(">t\nACGT", ref)
  pref <- file.path(tempfile(), "index")
  suppressMessages(build_sc_index(ref, pref, threads = 2))
  fq <- make_fastqs(tempfile(), "cell1")
  t2g <- tempfile(fileext = ".tsv"); writeLines("t\tg", t2g)
  wl <- tempfile(); writeLines("AAAC", wl)
  out <- tempfile("sc")
  q <- suppressMessages(run_alevin_fry_pipeline(pref, t2g, fq$fastq_1, fq$fastq_2, out,
                                                 unfiltered_pl = wl, threads = 4))
  calls <- readLines(flog)
  steps <- vapply(strsplit(calls, " "), function(x) paste(x[1:2], collapse = " "), "")
  expect_equal(steps, c("piscem build", "piscem map-sc", "alevin-fry generate-permit-list",
                        "alevin-fry collate", "alevin-fry quant"))
  expect_match(calls[2], "-g chromium_v3 .* -t 4")
  expect_match(calls[3], "--expected-ori fw --unfiltered-pl")
  expect_match(calls[4], "collate -i .* -r .* -t 4")
  expect_match(calls[5], "-r cr-like -m ")
  m <- import_alevin_fry_counts(q)
  expect_equal(dim(m), c(3L, 2L))
  expect_equal(rownames(m), c("g1", "g2", "g3"))
  expect_equal(colnames(m), c("AAAC", "AAAG"))
  expect_equal(m["g1", "AAAC"], 5)
})

test_that("alevin-fry cell-filter options are mutually exclusive; default is knee-distance", {
  expect_error(sashimi:::.fry_filter_args(NULL, 100, 200, NULL, "native"), "at most one")
  expect_equal(sashimi:::.fry_filter_args(NULL, NULL, NULL, NULL, "native"), "--knee-distance")
  expect_equal(sashimi:::.fry_filter_args(NULL, 5000, NULL, NULL, "native"), c("--expect-cells", "5000"))
})

test_that("alevin-fry batch runs samples in parallel with multi-lane input", {
  skip_if(Sys.which("xargs") == "")
  d <- tempfile(); make_fake_tools(d); flog <- use_fake_tools(d)
  pref <- file.path(tempfile(), "index"); dir.create(dirname(pref))
  t2g <- tempfile(fileext = ".tsv"); writeLines("t\tg", t2g)
  s <- make_fastqs(tempfile(), c("x", "y"))
  lane2 <- file.path(dirname(s$fastq_1[1]), c("x_L2_R1.fastq.gz", "x_L2_R2.fastq.gz")); file.create(lane2)
  s$fastq_1[1] <- paste(s$fastq_1[1], lane2[1], sep = ";")
  s$fastq_2[1] <- paste(s$fastq_2[1], lane2[2], sep = ";")
  out <- tempfile("scb")
  withr::local_options(sashimi.threads = 6)
  res <- suppressMessages(run_alevin_fry_batch(s, pref, t2g, out, workers = 2))
  expect_equal(names(res), c("x", "y"))
  expect_true(file.exists(file.path(out, "x", "salmon_pipeline.log")))
  expect_match(grep("^piscem map-sc.*x_R1", readLines(flog), value = TRUE)[1], "-1 [^ ]*x_R1[^ ]*,[^ ]*x_L2_R1")
  expect_true(all(grepl("-t 3", grep("^piscem map-sc|^alevin-fry quant", readLines(flog), value = TRUE))))
})

test_that("check_salmon reports environment and tools (offline)", {
  d <- tempfile(); make_fake_tools(d); use_fake_tools(d)
  res <- check_salmon(latest = FALSE, quiet = TRUE)
  expect_s3_class(res, "salmon_check")
  expect_true(res$ok)
  expect_true(all(c("salmon", "alevin-fry", "piscem") %in% res$checks$item))
  expect_output(print(res), "salmon environment check")
})

test_that("thread planning splits cores and warns on over-subscription", {
  p <- sashimi:::.plan_parallel(10, workers = 4, threads = NULL, total = 16)
  expect_equal(p, list(workers = 4L, threads = 4L))
  expect_equal(sashimi:::.plan_parallel(2, workers = 8, threads = NULL, total = 16)$workers, 2L)
  expect_warning(sashimi:::.plan_parallel(4, 4, 8, total = 16), "exceeds")
  withr::local_options(sashimi.threads = 5)
  expect_equal(sashimi:::.available_threads("native"), 5L)
})

test_that("sample sheet supports multi-lane cells and required fastq_2", {
  s <- make_fastqs(tempfile(), c("a", "b"))
  expect_silent(read_sample_sheet(s, multi_lane = TRUE, require_fastq_2 = TRUE))
  s$fastq_2[2] <- NA
  expect_error(read_sample_sheet(s, require_fastq_2 = TRUE), "fastq_2 is empty")
  s$fastq_1[1] <- paste(s$fastq_1[1], "/nope/x.fq", sep = ";")
  expect_error(read_sample_sheet(s, multi_lane = TRUE), "fastq_1 not found")
})
