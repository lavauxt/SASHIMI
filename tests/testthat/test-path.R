skip_on_os("windows")

test_that("a tool runs with its own bin directory first on PATH (so pyroe finds bedtools)", {
  d <- tempfile(); dir.create(d); make_fake_tools(d); use_fake_tools(d)
  out <- tempfile()
  writeLines(c("#!/bin/bash", 'if [ "$1" = "--version" ]; then echo "pyroe 0.9.3"; exit 0; fi',
               paste0('command -v bedtools > ', shQuote(out))), file.path(d, "pyroe"))
  Sys.chmod(file.path(d, "pyroe"), "755")
  sashimi:::.run_tool("pyroe", "go", quiet = TRUE)
  expect_equal(normalizePath(readLines(out)), normalizePath(file.path(d, "bedtools")))
})
