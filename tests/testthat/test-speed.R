test_that("workers = 'auto' scales with threads and never exceeds the jobs", {
  expect_equal(.plan_parallel(10, "auto", NULL, total = 24)$workers, 4L)
  expect_equal(.plan_parallel(2, "auto", NULL, total = 24)$workers, 2L)
  expect_equal(.plan_parallel(5, "auto", NULL, total = 4)$workers, 1L)
})

test_that("indexes are used in place outside WSL", {
  expect_equal(.stage_for_speed("/tmp/idx", "native"), "/tmp/idx")
})

test_that("the fast mtx reader agrees with Matrix::readMM", {
  skip_if_not_installed("Matrix")
  skip_if_not_installed("data.table")
  m <- Matrix::sparseMatrix(i = c(1, 3, 2), j = c(1, 2, 4), x = c(2, 5, 1), dims = c(3, 4))
  f <- tempfile(fileext = ".mtx")
  Matrix::writeMM(m, f)
  expect_equal(as.matrix(.read_mtx(f)), as.matrix(m))
})
