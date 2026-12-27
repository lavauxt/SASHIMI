test_that("win_to_wsl_path understands WSL's own filesystem seen from Windows", {
  expect_equal(win_to_wsl_path("//wsl.localhost/Ubuntu/home/me/data"), "/home/me/data")
  expect_equal(win_to_wsl_path("\\\\wsl.localhost\\Ubuntu-24.04\\home\\me\\x y"), "/home/me/x y")
  expect_equal(win_to_wsl_path("//wsl$/Ubuntu/home/me"), "/home/me")
  expect_equal(win_to_wsl_path("//wsl.localhost/Ubuntu"), "/")
  expect_equal(win_to_wsl_path("C:/a"), "/mnt/c/a")
})

test_that("make_sample_sheet pairs files, joins lanes, skips index reads, handles single-end", {
  d <- tempfile(); dir.create(d)
  mk <- function(x) file.create(file.path(d, x))
  mk(c("ctrlA_S1_L001_R1_001.fastq.gz", "ctrlA_S1_L001_R2_001.fastq.gz",
       "ctrlA_S1_L002_R1_001.fastq.gz", "ctrlA_S1_L002_R2_001.fastq.gz",
       "ctrlA_S1_L001_I1_001.fastq.gz",
       "treat_1_R1.fq.gz", "treat_1_R2.fq.gz",
       "other_1.fastq.gz", "other_2.fastq.gz"))
  out <- file.path(d, "sheet.csv")
  sh <- suppressMessages(make_sample_sheet(d, out))
  expect_equal(sh$sample, c("ctrlA", "other", "treat_1"))
  expect_equal(length(strsplit(sh$fastq_1[1], ";")[[1]]), 2)
  expect_match(sh$fastq_2[2], "other_2.fastq.gz$")
  expect_false(any(grepl("_I1_", c(sh$fastq_1, sh$fastq_2))))
  # round trip through read_sample_sheet (multi-lane)
  expect_silent(read_sample_sheet(out, multi_lane = TRUE, require_fastq_2 = TRUE))
  se <- tempfile(); dir.create(se); file.create(file.path(se, "solo.fastq.gz"))
  s1 <- suppressMessages(make_sample_sheet(se))
  expect_equal(s1$sample, "solo"); expect_true(is.na(s1$fastq_2))
  expect_error(make_sample_sheet(tempfile()), "")
  empty <- tempfile(); dir.create(empty)
  expect_error(make_sample_sheet(empty), "No FASTQ")
})

test_that("read_sample_sheet resolves relative paths against data_dir", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, c("a_R1.fq", "a_R2.fq", "b_R1.fq", "b_R2.fq")))
  sh <- data.frame(sample = c("a", "b"), fastq_1 = c("a_R1.fq", "b_R1.fq"), fastq_2 = c("a_R2.fq", "b_R2.fq"))
  out <- read_sample_sheet(sh, data_dir = d)
  expect_equal(out$fastq_1[1], file.path(d, "a_R1.fq"))
  expect_error(read_sample_sheet(sh), "not found")
})

test_that("stage_data copies into the destination and is incremental (native mode)", {
  skip_on_os("windows")
  src <- tempfile(); dir.create(file.path(src, "sub"), recursive = TRUE)
  writeLines("x", file.path(src, "a.fq")); writeLines("y", file.path(src, "sub", "b.fq"))
  dest <- file.path(tempfile(), "staged")
  withr::local_options(sashimi.log_dir = tempfile())
  p <- suppressMessages(stage_data(src, dest))
  expect_equal(readLines(file.path(p, "sub", "b.fq")), "y")
  expect_error(stage_data(src, "relative/path;rm"), "plain Linux path")
})

test_that("salmon() accepts multi-lane cells and a generated sample sheet from data_dir", {
  skip_on_os("windows"); skip_if_not_installed("yaml")
  skip_if(Sys.which("xargs") == "")
  d <- tempfile(); make_fake_tools(file.path(d, "bin")); flog <- use_fake_tools(file.path(d, "bin"))
  w <- file.path(d, "w"); fq <- file.path(w, "data"); dir.create(fq, recursive = TRUE)
  file.create(file.path(fq, c("s1_L001_R1_001.fastq.gz", "s1_L001_R2_001.fastq.gz",
                              "s1_L002_R1_001.fastq.gz", "s1_L002_R2_001.fastq.gz",
                              "s2_L001_R1_001.fastq.gz", "s2_L001_R2_001.fastq.gz")))
  tx <- file.path(w, "tx.fa"); writeLines(">t\nACGT", tx)
  writeLines(c("general:", "  data_dir: data", "salmon:", "  reference:", "    transcriptome_fa: tx.fa",
               "    decoy_aware: false", "    index_dir: idx",
               "  quant:", "    out_dir: out"), file.path(w, "c.yaml"))
  withr::local_options(sashimi.threads = 4)
  res <- suppressMessages(salmon(file.path(w, "c.yaml")))
  expect_true(file.exists(file.path(w, "out", "sample_sheet.csv")))
  expect_equal(names(res$quant_dirs), c("s1", "s2"))
  q1 <- grep("^salmon quant.*s1_", readLines(flog), value = TRUE)
  expect_match(q1, "-1 \\S+L001_R1_001.fastq.gz \\S+L002_R1_001.fastq.gz -2 \\S+L001_R2_001.fastq.gz \\S+L002_R2_001.fastq.gz")
  # neither sheet nor data_dir -> clear error
  writeLines(c("salmon:", "  reference:", "    transcriptome_fa: tx.fa", "    decoy_aware: false", "    index_dir: idx2",
               "  quant:", "    out_dir: out3"), file.path(w, "c3.yaml"))
  expect_error(suppressMessages(salmon(file.path(w, "c3.yaml"))), "data_dir")
})

test_that("make_sample_sheet handles dot-separated read tags (CRMR31.R1.fastq.gz)", {
  d <- tempfile(); dir.create(d)
  file.create(file.path(d, c("CRMR31.R1.fastq.gz", "CRMR31.R2.fastq.gz", "CRMR32.R1.fastq.gz", "CRMR32.R2.fastq.gz")))
  sh <- suppressMessages(make_sample_sheet(d))
  expect_equal(sh$sample, c("CRMR31", "CRMR32"))
  expect_match(sh$fastq_1, "CRMR3[12]\\.R1\\.fastq\\.gz$")
  expect_match(sh$fastq_2, "CRMR3[12]\\.R2\\.fastq\\.gz$")
})
