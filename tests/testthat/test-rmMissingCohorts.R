test_that("rmMissingCohorts() empties (0), not removes (NA), a pixel whose pixelGroup has no cohorts left", {
  pgm <- terra::rast(nrows = 2, ncols = 3, vals = c(1L, 1L, 2L, 3L, 0L, NA))
  cd <- data.table::data.table(pixelGroup = c(1L, 3L, 4L), speciesCode = factor("Pice_mar"),
                               ecoregionGroup = factor("1_1"), age = 10L, B = 100L)
  out <- rmMissingCohorts(cd, pgm, doAssertion = FALSE)
  expect_identical(as.integer(terra::values(out$pixelGroupMap, mat = FALSE)), c(1L, 1L, 0L, 3L, 0L, NA))
  expect_identical(out$cohortData$pixelGroup, c(1L, 3L))   # pixelGroup 4 is on no pixel
})
