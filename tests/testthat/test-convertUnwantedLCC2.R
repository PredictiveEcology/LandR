test_that("convertUnwantedLCC2() works when every unwanted pixel finds a replacement", {
  ## a 5 x 5 land cover of class 1, with one unwanted pixel (34) in the middle: its neighbours
  ## replace it in the first iteration, so the give-up branch never runs
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5, crs = "EPSG:3978")
  terra::values(r) <- 1L
  r[13] <- 34L
  out <- convertUnwantedLCC2(classesToReplace = 34, rstLCC = r)
  expect_equal(unique(as.vector(out[])), 1)
})

test_that("convertUnwantedLCC2() gives defaultNewValue to pixels with no replacement", {
  ## pixel 1 (34) is replaced by its neighbour (1); pixel 7 (34) is surrounded by an invalid class (99),
  ## so with nIterations = 1 it gets defaultNewValue
  r <- terra::rast(nrows = 1, ncols = 11, xmin = 0, xmax = 11, ymin = 0, ymax = 1, crs = "EPSG:3978")
  terra::values(r) <- c(34L, 1L, 1L, 99L, 99L, 99L, 34L, 99L, 99L, 99L, 99L)
  out <- suppressMessages(convertUnwantedLCC2(classesToReplace = 34, rstLCC = r, nIterations = 1,
                                              defaultNewValue = NA, invalidClasses = 99))
  v <- as.vector(out[])
  expect_equal(v[1], 1)
  expect_true(is.na(v[7]))
})
