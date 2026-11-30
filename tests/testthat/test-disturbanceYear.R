## The last stand-replacing disturbance year that sets stand age (prepInputsDisturbanceYear()): CanLaD decides
## from 1985 (dated by an NFDB/NBAC polygon of that year or the one before), NFDB and NBAC must agree 1972-1984,
## NFDB alone before 1972.

test_that("lastDisturbanceYear applies each source to its own period", {
  byYr <- disturbancesByYear(
    latestYear = 2020L,
    nfdb = list(`1960` = 1L, `1975` = c(2L, 3L), `1990` = 4L, `2000` = 6L),
    nbac = list(`1975` = 2L, `1990` = 4L, `2000` = 6L),
    canladFire = list(`1991` = c(4L, 5L), `2001` = 7L),
    canladHarvest = list(`2010` = 8L))
  y <- lastDisturbanceYear(8, 2020L, byYr)
  expect_identical(y[1], 1960L)          # before 1972: NFDB alone
  expect_identical(y[2], 1975L)          # 1972-1984: NFDB and NBAC agree
  expect_identical(y[3], NA_integer_)    # 1972-1984: NFDB alone does not count
  expect_identical(y[4], 1990L)          # CanLaD a year late; dated by the 1990 polygons
  expect_identical(y[5], 1991L)          # CanLaD only: its own year
  expect_identical(y[6], NA_integer_)    # 1985 on: polygons without CanLaD do not count
  expect_identical(y[7], 2001L)
  expect_identical(y[8], 2010L)          # CanLaD harvest
})

test_that("disturbancesByYear keeps every disturbance at or before latestYear; lastDisturbanceYear the last", {
  args <- list(nfdb = list(`1960` = 1:2), canladFire = list(`1990` = 1L, `2015` = 1L),
               canladHarvest = list(`2005` = 2L))
  by2020 <- do.call(disturbancesByYear, c(args, latestYear = 2020L))
  expect_identical(by2020, list(`1960` = 1:2, `1990` = 1L, `2005` = 2L, `2015` = 1L))
  expect_identical(lastDisturbanceYear(2, 2020L, by2020), c(2015L, 2005L))
  expect_identical(lastDisturbanceYear(2, 2000L, by2020), c(1990L, 1960L))
  by2000 <- do.call(disturbancesByYear, c(args, latestYear = 2000L))
  expect_identical(lastDisturbanceYear(2, 2000L, by2000), c(1990L, 1960L))
  ## a CanLaD fire seen the year after latestYear, dated by a polygon in latestYear, counts
  expect_identical(disturbancesByYear(2000L, nbac = list(`2000` = 1L), canladFire = list(`2001` = 1L)), list(`2000` = 1L))
  expect_identical(disturbancesByYear(2000L, canladFire = list(`2001` = 1L)), list())
  expect_identical(disturbancesByYear(2020L, nfdb = list(`1940` = 1L)), list()) # before earliestYear
})

test_that("prepInputsDisturbanceYear counts a pixel when enough of its CanLaD cells are disturbed", {
  td <- withr::local_tempdir()
  rtm <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 480, ymin = 0, ymax = 480, crs = "EPSG:3978", vals = 1) # 240 m pixels
  fine <- terra::rast(terra::ext(rtm), resolution = 30, crs = terra::crs(rtm))
  ## 8 x 8 cells per pixel; pixel 1 (top left) 50% fire in 1990, pixel 2 25% fire, pixel 4 all harvest in 1995
  v <- matrix(0L, 16, 16)
  v[1:8, 1:4] <- 1L
  v[1:8, 9:10] <- 1L
  for (y in 1985:1996) {
    vy <- if (y == 1990L) v else matrix(0L, 16, 16)
    if (y == 1995L) vy[9:16, 9:16] <- 2L
    terra::writeRaster(terra::rast(fine, vals = as.vector(t(vy))), file.path(td, sprintf("canlad_%d.tif", y)))
  }
  out <- prepInputsDisturbanceYear(rtm, latestYear = 1995L, destinationPath = td, nfdbURL = NULL, nbacURL = NULL,
                                   canladURL = NULL, canladFile = "canlad_%d.tif")
  expect_identical(as.integer(terra::values(out, mat = FALSE)), c(1990L, NA, NA, 1995L))
  byYr <- prepInputsDisturbanceYear(rtm, latestYear = 1995L, destinationPath = td, nfdbURL = NULL, nbacURL = NULL,
                                    canladURL = NULL, canladFile = "canlad_%d.tif", byYear = TRUE)
  expect_identical(byYr, list(`1990` = 1L, `1995` = 4L))
})

test_that("prescribed burns are recognised in NFDB and NBAC spellings", {
  expect_identical(.isPrescribed(c("yes", "true", NA, "", "no")), c(TRUE, TRUE, FALSE, FALSE, FALSE))
})
