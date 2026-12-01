## The last stand-replacing disturbance year that sets stand age (prepInputsDisturbanceYear()): CanLaD decides
## from 1985 (dated by an NFDB/NBAC polygon of that year or the one before), Pre-CanLaD before 1985. Without
## Pre-CanLaD: NFDB and NBAC must agree 1972-1984, NFDB alone before 1972.
noPre <- c("NFDB", "NBAC", "CanLaD")

test_that("lastDisturbanceYear applies each source to its own period", {
  byYr <- disturbancesByYear(
    latestYear = 2020L,
    nfdb = list(`1960` = 1L, `1975` = c(2L, 3L), `1990` = 4L, `2000` = 6L),
    nbac = list(`1975` = 2L, `1990` = 4L, `2000` = 6L),
    canladFire = list(`1991` = c(4L, 5L), `2001` = 7L),
    canladHarvest = list(`2010` = 8L), sources = noPre, polygonAgreement = FALSE)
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
               canladHarvest = list(`2005` = 2L), sources = noPre)
  by2020 <- do.call(disturbancesByYear, c(args, latestYear = 2020L))
  expect_identical(by2020, list(`1960` = 1:2, `1990` = 1L, `2005` = 2L, `2015` = 1L))
  expect_identical(lastDisturbanceYear(2, 2020L, by2020), c(2015L, 2005L))
  expect_identical(lastDisturbanceYear(2, 2000L, by2020), c(1990L, 1960L))
  by2000 <- do.call(disturbancesByYear, c(args, latestYear = 2000L))
  expect_identical(lastDisturbanceYear(2, 2000L, by2000), c(1990L, 1960L))
  ## a CanLaD fire seen the year after latestYear, dated by a polygon in latestYear, counts
  expect_identical(disturbancesByYear(2000L, nbac = list(`2000` = 1L), canladFire = list(`2001` = 1L)), list(`2000` = 1L))
  expect_identical(disturbancesByYear(2000L, canladFire = list(`2001` = 1L)), list())
  expect_identical(disturbancesByYear(2020L, nfdb = list(`1940` = 1L), sources = noPre), list()) # before earliestYear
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
                                   canladURL = NULL, canladFile = "canlad_%d.tif", sources = "CanLaD")
  expect_identical(as.integer(terra::values(out, mat = FALSE)), c(1990L, NA, NA, 1995L))
  byYr <- prepInputsDisturbanceYear(rtm, latestYear = 1995L, destinationPath = td, nfdbURL = NULL, nbacURL = NULL,
                                    canladURL = NULL, canladFile = "canlad_%d.tif", byYear = TRUE,
                                    sources = "CanLaD")
  expect_identical(byYr, list(`1990` = 1L, `1995` = 4L))
})

test_that("with Pre-CanLaD (\"all\"), Pre-CanLaD decides before 1985 and polygons alone do not count", {
  byYr <- disturbancesByYear(
    latestYear = 2020L,
    nfdb = list(`1960` = 1:2, `1975` = 3:4, `1990` = 6L), nbac = list(`1975` = 3:4, `1990` = 6L),
    canladFire = list(`1991` = 6L),
    preCanladFire = list(`1960` = 2L, `1975` = 4L, `1970` = 5L), preCanladHarvest = list(`1980` = 7L))
  y <- lastDisturbanceYear(7, 2020L, byYr)
  expect_identical(y[1], 1960L)        # before 1972, NFDB counts as well as Pre-CanLaD
  expect_identical(y[2], 1960L)        # NFDB and Pre-CanLaD: one event
  expect_identical(byYr[["1960"]], 1:2)
  expect_identical(y[3], NA_integer_)  # NFDB and NBAC agree, Pre-CanLaD did not see it
  expect_identical(y[4], 1975L)
  expect_identical(y[5], 1970L)        # Pre-CanLaD alone
  expect_identical(y[6], 1990L)        # from 1985 unchanged: CanLaD, dated by the polygons
  expect_identical(y[7], 1980L)        # Pre-CanLaD harvest
  ## Pre-CanLaD only: nothing from 1985
  expect_identical(disturbancesByYear(2020L, canladFire = list(`1991` = 6L), preCanladFire = list(`1970` = 5L),
                                      sources = "PreCanLaD"), list(`1970` = 5L))
})

test_that("sources picks the records; without a raster source the polygons decide its period", {
  args <- list(latestYear = 2020L, nfdb = list(`1960` = 1L, `1975` = 2:3, `1990` = 4:5), nbac = list(`1975` = 2L, `1990` = 4L),
               canladFire = list(`1991` = 6L), preCanladFire = list(`1975` = 7L))
  ## polygons only: NFDB alone before 1972, then NFDB and NBAC agreeing, also after 1985
  expect_identical(do.call(disturbancesByYear, c(args, list(sources = c("NFDB", "NBAC")))),
                   list(`1960` = 1L, `1975` = 2L, `1990` = 4L))
  ## NFDB alone: every NFDB polygon
  expect_identical(do.call(disturbancesByYear, c(args, list(sources = "NFDB"))),
                   list(`1960` = 1L, `1975` = 2:3, `1990` = 4:5))
  expect_identical(.disturbanceSources("all"), c("NFDB", "NBAC", "CanLaD", "NTEMS", "PreCanLaD"))
  expect_error(.disturbanceSources(c("NFDB", "canlad")), "\"canlad\"")
})

test_that("prepInputsDisturbanceYear counts a pixel when enough of its Pre-CanLaD cells are disturbed", {
  td <- withr::local_tempdir()
  rtm <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 480, ymin = 0, ymax = 480, crs = "EPSG:3978", vals = 1)
  fine <- terra::rast(terra::ext(rtm), resolution = 30, crs = terra::crs(rtm))
  ## pixel 1 (top left) half fire in 1970; pixel 2 a quarter fire in 1975; pixel 3 all fire of unknown year (999);
  ## pixel 4 all harvest in 1980
  yr <- matrix(NA_integer_, 16, 16); ty <- yr
  yr[1:8, 1:4] <- 1970L; ty[1:8, 1:4] <- 2L
  yr[1:8, 9:10] <- 1975L; ty[1:8, 9:10] <- 2L
  yr[9:16, 1:8] <- 999L; ty[9:16, 1:8] <- 2L
  yr[9:16, 9:16] <- 1980L; ty[9:16, 9:16] <- 3L
  terra::writeRaster(terra::rast(fine, vals = as.vector(t(yr))), file.path(td, "pre_year.tif"))
  terra::writeRaster(terra::rast(fine, vals = as.vector(t(ty))), file.path(td, "pre_type.tif"))
  run <- function(...) prepInputsDisturbanceYear(rtm, destinationPath = td, sources = "PreCanLaD", preCanladURL = NULL,
                                                 preCanladFiles = c(year = "pre_year.tif", type = "pre_type.tif"), ...)
  expect_identical(as.integer(terra::values(run(latestYear = 2000L), mat = FALSE)), c(1970L, NA, 1955L, 1980L))
  expect_identical(as.integer(terra::values(run(latestYear = 1975L), mat = FALSE)), c(1970L, NA, 1955L, NA))
  expect_identical(run(latestYear = 2000L, byYear = TRUE), list(`1955` = 3L, `1970` = 1L, `1980` = 4L))
})

test_that("from 1985, CanLaD or NTEMS counts; an NTEMS event within a year of a CanLaD one is the same event", {
  byYr <- disturbancesByYear(
    latestYear = 2020L,
    nfdb = list(`1990` = 1L, `1992` = 6L), nbac = list(`1990` = 1L),
    canladFire = list(`1991` = 1L, `2001` = 2L), canladHarvest = list(`2010` = 4L),
    ntemsFire = list(`2000` = 2L, `1995` = 3L), ntemsHarvest = list(`2010` = 4L, `2012` = 5L))
  y <- lastDisturbanceYear(6, 2020L, byYr)
  expect_identical(y[1], 1990L)        # CanLaD, dated by the polygons
  expect_identical(y[2], 2000L)        # CanLaD seen in 2001, no polygon: NTEMS's year
  expect_identical(y[3], 1995L)        # NTEMS alone
  expect_identical(y[4], 2010L)        # harvest in both: one event
  expect_identical(y[5], 2012L)        # NTEMS harvest alone
  expect_identical(y[6], NA_integer_)  # NFDB alone does not count
  expect_false(2L %in% byYr[["2001"]]) # not counted twice
  ## NTEMS without CanLaD
  expect_identical(disturbancesByYear(2020L, canladFire = list(`2001` = 2L), ntemsFire = list(`1995` = 3L),
                                      sources = "NTEMS"), list(`1995` = 3L))
  expect_true("NTEMS" %in% .disturbanceSources("all"))
})

test_that("prepInputsDisturbanceYear counts a pixel when enough of its NTEMS cells are disturbed", {
  td <- withr::local_tempdir()
  rtm <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 480, ymin = 0, ymax = 480, crs = "EPSG:3978", vals = 1)
  fine <- terra::rast(terra::ext(rtm), resolution = 30, crs = terra::crs(rtm))
  ## NTEMS: 0 = none, NA outside its forested area. Pixel 1 half fire in 1990; pixel 2 a quarter fire in 1995,
  ## the rest NA (NA must count as undisturbed); pixel 4 all harvest in 2000 (harvest file)
  fy <- matrix(0L, 16, 16); fy[1:8, 1:4] <- 1990L; fy[1:8, 9:10] <- 1995L; fy[1:8, 11:16] <- NA
  hy <- matrix(0L, 16, 16); hy[9:16, 9:16] <- 2000L
  terra::writeRaster(terra::rast(fine, vals = as.vector(t(fy))), file.path(td, "nt_fire.tif"))
  terra::writeRaster(terra::rast(fine, vals = as.vector(t(hy))), file.path(td, "nt_harv.tif"))
  out <- prepInputsDisturbanceYear(rtm, latestYear = 2005L, destinationPath = td, sources = "NTEMS", ntemsURL = NULL,
                                   ntemsFiles = c(fire = "nt_fire", harvest = "nt_harv"))
  expect_identical(as.integer(terra::values(out, mat = FALSE)), c(1990L, NA, NA, 2000L))
})

test_that("from 1985, NFDB and NBAC agreeing count where no Landsat record saw a disturbance (polygonAgreement)", {
  args <- list(latestYear = 2020L, nfdb = list(`1990` = 1:3, `2005` = 4L), nbac = list(`1990` = 1:2, `2005` = 4L),
               canladFire = list(`1991` = 2L))
  byYr <- do.call(disturbancesByYear, args)
  y <- lastDisturbanceYear(4, 2020L, byYr)
  expect_identical(y, c(1990L, 1990L, NA, 2005L))        # 1 and 4 by agreement; 3 is NFDB alone
  expect_identical(byYr[["1990"]], 1:2)                  # 2 once: CanLaD's fire, dated by the polygons
  expect_identical(lastDisturbanceYear(4, 2020L, do.call(disturbancesByYear, c(args, polygonAgreement = FALSE))),
                   c(NA, 1990L, NA, NA))
  ## needs both polygon sets and a Landsat record
  expect_identical(lastDisturbanceYear(4, 2020L, do.call(disturbancesByYear, c(args, list(sources = c("NFDB", "CanLaD"))))),
                   c(NA, 1990L, NA, NA))
})

test_that("prescribed burns are recognised in NFDB and NBAC spellings", {
  expect_identical(.isPrescribed(c("yes", "true", NA, "", "no")), c(TRUE, TRUE, FALSE, FALSE, FALSE))
})
