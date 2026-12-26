test_that("showInTriangle() extracts perSimulation from realisedKappa-like lists", {
  per_sim = data.frame(
    k0 = c(0.23, 0.31, 0.26),
    k1 = c(0.55, 0.45, 0.50),
    k2 = c(0.22, 0.24, 0.24),
    nSeg0 = c(42L, 35L, 38L),
    nSeg1 = c(82L, 64L, 71L),
    nSeg2 = c(40L, 35L, 36L)
  )
  kap = list(
    perSimulation = per_sim,
    meanCoef = colMeans(per_sim[, 1:3]),
    stDev = apply(per_sim[, 1:3], 2, sd)
  )

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_silent(showInTriangle(kap, labels = c("s1", "s2", "s3")))
  expect_error(showInTriangle(list(perSimulation = c(0.25, 0.25))), "perSimulation")

  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")

  p = showInTriangle(kap, plotType = "ggplot2", labels = FALSE)
  pts = ggplot2::layer_data(p, 5)
  expect_equal(nrow(pts), nrow(per_sim))
  expect_equal(pts$x, per_sim$k0)
  expect_equal(pts$y, per_sim$k2)
})

test_that("showInTriangle() handles lists of named vectors and data frames", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  kap_vecs = list(
    c(k0 = 0.25, k1 = 0.5, k2 = 0.25),
    c(k2 = 0, k0 = 0.5, k1 = 0.5)
  )
  expect_silent(showInTriangle(kap_vecs, labels = c("a", "b")))

  kap_dfs = list(
    data.frame(k0 = 0.25, k2 = 0.25),
    data.frame(k0 = 0.5, k2 = 0)
  )
  expect_silent(showInTriangle(kap_dfs, labels = c("a", "b")))

  expect_error(
    showInTriangle(list(c(k0 = 0.25, k1 = 0.5, k2 = 0.25), c(k0 = 0.5, k2 = 0)))
  )
  expect_error(
    showInTriangle(list(c(0.25, 0.5, 0.25), c(0.5, 0.5, 0)))
  )

  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrepel")

  p = showInTriangle(kap_vecs, plotType = "ggplot2", labels = FALSE)
  pts = ggplot2::layer_data(p, 5)
  expect_equal(pts$x, c(0.25, 0.5))
  expect_equal(pts$y, c(0.25, 0))
})
