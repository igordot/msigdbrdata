test_that("gene_set_members()", {
  expect_error(gene_set_members("x"), "must be a list")
})
