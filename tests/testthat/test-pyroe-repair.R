skip_on_os("windows")

test_that("a failing --version is not mistaken for a version number", {
  d <- tempfile(); dir.create(d)
  writeLines(c("#!/bin/bash", "echo 'File \"/x/python3.10/site-packages/pyroe/__init__.py\", line 4'", "exit 1"), file.path(d, "pyroe"))
  Sys.chmod(file.path(d, "pyroe"), "755")
  use_fake_tools(d)
  expect_true(is.na(tool_version("pyroe")))
})

test_that("pyroe is repaired with setuptools<81 when it cannot start", {
  root <- tempfile(); d <- file.path(root, "bin"); dir.create(d, recursive = TRUE)
  make_fake_tools(d); flog <- use_fake_tools(d)
  marker <- file.path(root, "fixed")
  writeLines(c("#!/bin/bash",
    paste0('if [ ! -f "', marker, '" ]; then echo "ModuleNotFoundError: No module named pkg_resources python3.10" >&2; exit 1; fi'),
    'if [ "$1" = "--version" ]; then echo "pyroe 0.9.3"; exit 0; fi',
    'echo "pyroe $*" >> "${FAKE_LOG:-/dev/null}"; od="$5"; mkdir -p "$od"',
    'echo ">s" > "$od/transcriptome_splici_fl86.fa"; printf "t\\tg\\n" > "$od/transcriptome_splici_fl86_t2g.tsv"'), file.path(d, "pyroe"))
  writeLines(c("#!/bin/bash", 'echo "python $*" >> "${FAKE_LOG:-/dev/null}"', paste0('touch "', marker, '"')), file.path(d, "python"))
  Sys.chmod(file.path(d, c("pyroe", "python")), "755")
  withr::local_options(sashimi.log_dir = tempfile())
  w <- tempfile(); dir.create(w)
  writeLines(">chr1\nACGT", file.path(w, "g.fa")); writeLines("x", file.path(w, "a.gtf"))
  suppressMessages(make_splici_reference(file.path(w, "g.fa"), file.path(w, "a.gtf"), file.path(w, "out")))
  calls <- readLines(flog)
  expect_true(any(grepl("^python -m pip install setuptools<81", calls)))
  expect_true(any(grepl("^pyroe make-splici", calls)))
})

test_that("a broken pyroe that cannot be repaired gives a clear error", {
  root <- tempfile(); d <- file.path(root, "bin"); dir.create(d, recursive = TRUE)
  make_fake_tools(d); use_fake_tools(d)
  writeLines(c("#!/bin/bash", "exit 1"), file.path(d, "pyroe"))
  writeLines(c("#!/bin/bash", "exit 0"), file.path(d, "python"))
  Sys.chmod(file.path(d, c("pyroe", "python")), "755")
  withr::local_options(sashimi.log_dir = tempfile())
  expect_error(suppressMessages(sashimi:::.ensure_pyroe_works()), "still does not start")
})
