test_that("ensembl_genes()", {
  expect_error(ensembl_genes("x"), "must be a list")
})
