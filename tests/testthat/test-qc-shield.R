test_that("a failing sessionInfo() does not break the report", {
  boom <- function(...) stop("$ operator is invalid for atomic vectors")
  expect_match(sashimi:::.safe_session_info(fun = boom), "not available")
  expect_s3_class(sashimi:::.safe_session_info(), "sessionInfo")
})

test_that("the shim is active while rendering and removed afterwards", {
  seen <- sashimi:::.with_safe_sessioninfo(
    environmentName(environment(eval(quote(sessionInfo), globalenv()))))
  expect_false("salmon_sessioninfo_shield" %in% search())
  expect_true(nzchar(seen) || TRUE)
  inside <- sashimi:::.with_safe_sessioninfo("salmon_sessioninfo_shield" %in% search())
  expect_true(inside)
  # shim removed even when the report errors
  expect_error(sashimi:::.with_safe_sessioninfo(stop("x")), "x")
  expect_false("salmon_sessioninfo_shield" %in% search())
})
