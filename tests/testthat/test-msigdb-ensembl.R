test_that("msigdb_ensembl()", {
  expect_error(msigdb_ensembl("x"), "must be a list")
})
