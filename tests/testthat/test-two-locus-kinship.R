
test_that("two-loc kinship is correct in selfing ped", {
  x = selfingPed(1)
  r = c(0, 0.25, 0.5)
  expect_identical(twoLocusKinship(x, ids = 1:2, rho = r),
                   .5*(1-r)*(r^2 + (1-r)^2) + .25*r)
})

test_that("two-loc kinship is correct in inbred example", {
  x = addChildren(nuclearPed(1, 2), 1, 3)
  phi11 = twoLocusKinship(x, ids = c(1,4), rho = 0.25)
  expect_identical(round(phi11, 5), 0.19238)
})

test_that("twoLocusKinship selects correct pairs", {
  x = nuclearPed(3)
  ids = 3:5
  res = twoLocusKinship(x, ids, rho = 0.25)

  self = res$id1 == res$id2
  expect_equal(res$id1[self], as.character(ids))

  expect_equal(res$phi2, rep(c(49/512, 5/16), each = 3))
})
