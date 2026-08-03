test_that("coeffTable matches identity coefficients by ID pair", {
  x = relabel(nuclearPed(2), new = c("Z", "A", "B", "C"))
  tab = coeffTable(x, coeff = c("kappa", "identity"))

  coeffsAB = tab[tab$id1 == "A" & tab$id2 == "B", paste0("D", 1:9)]

  expect_equal(as.integer(coeffsAB), c(0, 0, 0, 0, 0, 0, 0, 1, 0))
})
