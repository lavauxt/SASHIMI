test_that("win_to_wsl_path converts drive letters (forward slashes)", {
  expect_equal(win_to_wsl_path("C:/Users/me/data.fa"), "/mnt/c/Users/me/data.fa")
})

test_that("win_to_wsl_path converts drive letters (backslashes)", {
  expect_equal(
    win_to_wsl_path("D:\\projects\\rnaseq\\sample_R1.fastq.gz"),
    "/mnt/d/projects/rnaseq/sample_R1.fastq.gz"
  )
})

test_that("win_to_wsl_path lowercases the drive letter", {
  expect_equal(win_to_wsl_path("E:/data"), "/mnt/e/data")
})

test_that("win_to_wsl_path leaves POSIX paths untouched", {
  expect_equal(win_to_wsl_path("/mnt/c/Users/me/data.fa"), "/mnt/c/Users/me/data.fa")
})

test_that("win_to_wsl_path is vectorised", {
  expect_equal(win_to_wsl_path(c("C:/a", "D:/b")), c("/mnt/c/a", "/mnt/d/b"))
})

test_that("win_to_wsl_path errors on unparseable input", {
  expect_error(win_to_wsl_path("not-a-path"), "recognised Windows path")
})

test_that("wsl_distro_args is empty with no distro set", {
  old <- getOption("sashimi.distro")
  on.exit(options(sashimi.distro = old), add = TRUE)
  options(sashimi.distro = NULL)
  expect_equal(wsl_distro_args(), character(0))
})

test_that("wsl_distro_args uses the explicit distro over the option", {
  expect_equal(wsl_distro_args("Ubuntu-22.04"), c("-d", "Ubuntu-22.04"))
})

test_that("wsl_distro_args falls back to getOption when distro is NULL", {
  old <- getOption("sashimi.distro")
  on.exit(options(sashimi.distro = old), add = TRUE)
  options(sashimi.distro = "Ubuntu-24.04")
  expect_equal(wsl_distro_args(NULL), c("-d", "Ubuntu-24.04"))
})
