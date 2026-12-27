test_that("read_sample_sheet requires sample and fastq_1 columns", {
  df <- data.frame(sample = "s1", stringsAsFactors = FALSE)
  expect_error(read_sample_sheet(df), "fastq_1")
})

test_that("read_sample_sheet rejects duplicate sample names", {
  f1 <- tempfile(fileext = ".fastq")
  file.create(f1)
  on.exit(unlink(f1))
  df <- data.frame(sample = c("s1", "s1"), fastq_1 = c(f1, f1), stringsAsFactors = FALSE)
  expect_error(read_sample_sheet(df), "duplicate")
})

test_that("read_sample_sheet errors when fastq_1 is missing on disk", {
  df <- data.frame(sample = "s1", fastq_1 = "does_not_exist.fastq", stringsAsFactors = FALSE)
  expect_error(read_sample_sheet(df), "not found")
})

test_that("read_sample_sheet errors when fastq_2 is missing on disk", {
  f1 <- tempfile(fileext = "_R1.fastq")
  file.create(f1)
  on.exit(unlink(f1))
  df <- data.frame(sample = "s1", fastq_1 = f1, fastq_2 = "nope.fastq", stringsAsFactors = FALSE)
  expect_error(read_sample_sheet(df), "fastq_2 not found")
})

test_that("read_sample_sheet passes a valid paired-end sheet through", {
  f1 <- tempfile(fileext = "_R1.fastq")
  f2 <- tempfile(fileext = "_R2.fastq")
  file.create(f1); file.create(f2)
  on.exit(unlink(c(f1, f2)))
  df <- data.frame(sample = "s1", fastq_1 = f1, fastq_2 = f2, stringsAsFactors = FALSE)
  res <- read_sample_sheet(df)
  expect_equal(res$sample, "s1")
  expect_equal(res$fastq_2, f2)
})

test_that("read_sample_sheet allows a blank fastq_2 for a single-end sample", {
  f1 <- tempfile(fileext = ".fastq")
  file.create(f1)
  on.exit(unlink(f1))
  df <- data.frame(sample = "s1", fastq_1 = f1, fastq_2 = NA_character_, stringsAsFactors = FALSE)
  expect_silent(read_sample_sheet(df))
})

test_that("read_sample_sheet rejects a blank sample name", {
  f1 <- tempfile(fileext = ".fastq")
  file.create(f1)
  on.exit(unlink(f1))
  df <- data.frame(sample = "", fastq_1 = f1, stringsAsFactors = FALSE)
  expect_error(read_sample_sheet(df), "blank/NA")
})
