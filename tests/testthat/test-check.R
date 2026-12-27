skip_on_os("windows")

test_that("check_salmon with the GitHub lookup covers every tool, including pyroe and gffread", {
  d <- tempfile(); make_fake_tools(d); use_fake_tools(d)
  seen <- character(0)
  testthat::local_mocked_bindings(
    .latest_release = function(repo) { seen <<- c(seen, repo); "99.0.0" }, .package = "sashimi")
  res <- check_salmon(latest = TRUE, quiet = TRUE)
  expect_true(all(c("COMBINE-lab/salmon", "COMBINE-lab/pyroe", "gpertea/gffread") %in% seen))
  expect_true(all(c("salmon", "alevin-fry", "piscem", "pyroe", "gffread", "bedtools") %in% res$checks$item))
  expect_match(res$checks$detail[res$checks$item == "pyroe"], "newer release available")
})

test_that("check_salmon falls back to known versions when offline and tolerates unknown tools", {
  d <- tempfile(); make_fake_tools(d); use_fake_tools(d)
  testthat::local_mocked_bindings(.latest_release = function(repo) NA_character_, .package = "sashimi")
  res <- check_salmon(latest = TRUE, quiet = TRUE)
  expect_true(res$ok)
})
