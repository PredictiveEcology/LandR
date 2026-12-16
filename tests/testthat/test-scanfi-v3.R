## SCANFI v3 land cover in LandR: forest-land handling of burn scars and the path through
## forestInputs. The crosswalk, URL and access messages live in forestInputs (tested there). The
## windowed read itself is network-dependent and skipped offline/non-interactively.

test_that("burn scars (code 60) are not a treed class", {
  ## 60 is not already a treed class, so a burn scar off forest land stays non-forest
  expect_false(60 %in% LandR:::.treedLCCClasses)
  expect_identical(scanfiV3ToCanadaLCC$lcc[scanfiV3ToCanadaLCC$scanfiV3 == 4], 60)
})

test_that("burn scars become the disturbed code on forest land but stay 60 off it", {
  r <- terra::rast(nrows = 1, ncols = 2, xmin = 0, xmax = 2000, ymin = 0, ymax = 1000,
                   crs = "EPSG:3979")
  ## a burn scar that is forest land (grew trees in another scanned year), and one that
  ## is not (e.g. a bog margin the record never shows as treed)
  lcc <- r
  terra::values(lcc) <- c(60, 60)
  mask <- r
  terra::values(mask) <- c(1, 0)

  out <- LandR:::.applyForestLand(lcc, mask, disturbedCode = 240)

  expect_identical(as.vector(terra::values(out)), c(240, 60))
})

test_that("prepInputs_SCANFI_LCC_FAO() rejects a year V3 does not publish", {
  expect_error(
    prepInputs_SCANFI_LCC_FAO(year = 1900, dataVersion = "V3"),
    "does not exist"
  )
})

test_that("prepInputs_SCANFI_LCC_FAO(dataVersion = 'V3') reads a windowed study area", {
  testthat::skip_if_not(interactive(), "network-dependent, run interactively")
  testthat::skip_if_offline()

  ## a small window near Kenora, ON, in the SCANFI v3 CRS (EPSG:3979)
  to <- terra::rast(
    xmin = -1200000, xmax = -1195000, ymin = 700000, ymax = 705000,
    resolution = 30, crs = "EPSG:3979"
  )

  t0 <- Sys.time()
  out <- prepInputs_SCANFI_LCC_FAO(
    year = 2020, dataVersion = "V3", to = to, forestLandFrom = "lccYears",
    forestLandYears = 2020
  )
  elapsed <- as.numeric(Sys.time() - t0, units = "secs")
  message("prepInputs_SCANFI_LCC_FAO(dataVersion = 'V3') windowed read took ", elapsed, "s")

  expect_s4_class(out, "SpatRaster")
  expect_true(all(terra::values(out) %in% c(scanfiV3ToCanadaLCC$lcc, 240, NA)))
})

test_that("prepInputs_SCANFI_LCC_FAO(dataVersion = 'V3') reads through prepInputs with the study area", {
  ## The first V3 version bypassed prepInputs() with its own reader that only honoured `to`;
  ## makeFireSenseLCC() passes cropTo + maskTo, so every FireSense run failed. V3 must take
  ## the same prepInputs() path, and arguments, as V1/V2.
  withr::local_options(reproducible.cachePath = withr::local_tempdir(), reproducible.useCache = FALSE)
  got <- NULL
  local_mocked_bindings(prepInputs = function(...) {
    got <<- list(...)
    stop("stop after capture")
  }, .package = "forestInputs")
  cropTo <- terra::rast(xmin = 0, xmax = 90, ymin = 0, ymax = 90, resolution = 30, crs = "EPSG:3979")
  maskTo <- terra::as.polygons(terra::ext(0, 60, 0, 60), crs = "EPSG:3979")
  expect_error(prepInputs_SCANFI_LCC_FAO(year = 2020, dataVersion = "V3", cropTo = cropTo,
                                         maskTo = maskTo, destinationPath = withr::local_tempdir()),
               "stop after capture")
  expect_identical(got$url, forestInputs:::.scanfiV3Url(2020))
  expect_identical(got$targetFile, "cog_SCANFI_landcover_2020_v3_20260528.tif")
  expect_true(all(c("cropTo", "maskTo") %in% names(got)))
})

test_that("prepInputs_SCANFI_LCC_FAO(dataVersion = 'V3') recodes what prepInputs returns", {
  withr::local_options(reproducible.cachePath = withr::local_tempdir(), reproducible.useCache = FALSE)
  v3 <- terra::rast(nrows = 2, ncols = 3, xmin = 0, xmax = 90, ymin = 0, ymax = 60,
                    crs = "EPSG:3979", vals = c(1L, 2L, 4L, 8L, 9L, 17L))
  local_mocked_bindings(
    prepInputs = function(...) v3,
    .package = "forestInputs"
  )
  local_mocked_bindings(.forestLandFor = function(lcc, ...) terra::setValues(lcc, 0L)) ## no forest land
  out <- prepInputs_SCANFI_LCC_FAO(year = 2020, dataVersion = "V3", cropTo = v3,
                                   destinationPath = withr::local_tempdir())
  expect_identical(as.vector(terra::values(out, mat = FALSE)), c(20, 30, 60, 50, 220, 0))
})

test_that("scanfiYears() returns the years each SCANFI version publishes", {
  expect_identical(scanfiYears("V2"), seq(1985L, 2025L, 5L))
  expect_identical(scanfiYears("V3"), 1985L:2025L)
  expect_identical(scanfiYears(), scanfiYears("V2"))
  expect_error(scanfiYears("V1"))
})

test_that("no R file or help page of LandR names NRCan's old FTP host, which stopped answering in 2026-12", {
  files <- c(list.files(test_path("..", "..", "R"), full.names = TRUE),
             list.files(test_path("..", "..", "man"), full.names = TRUE))
  skip_if(length(files) == 0L, "source files are not installed")
  expect_false(any(vapply(files, function(f) any(grepl("ftp.maps.canada.ca", readLines(f, warn = FALSE), fixed = TRUE)),
                          logical(1))))
})

test_that("the kNN and Canada land cover sources are forestInputs', on the new host", {
  expect_match(forestInputs::inputsUrl("knn_species", year = 2011), "^https://download-telecharger.services.geo.ca/")
  expect_match(forestInputs::inputsUrl("knn_biomass", year = 2001), "^https://download-telecharger.services.geo.ca/")
  expect_identical(LandR::prepInputsLCC, forestInputs::prepInputsLCC)
})

test_that("prepRawBiomassMap(dataSource = 'KNN') downloads with the browser user agent from forestInputs' url", {
  withr::local_options(reproducible.cachePath = withr::local_tempdir(), reproducible.useCache = FALSE,
                       reproducible.useragent = NULL)
  got <- NULL
  local_mocked_bindings(prepInputs = function(...) {
    got <<- c(list(...), ua = getOption("reproducible.useragent"))
    terra::rast(nrows = 2, ncols = 2, vals = 1:4)
  })
  prepRawBiomassMap(dataSource = "KNN", dataYear = "2011", destinationPath = withr::local_tempdir())
  expect_identical(got$url, forestInputs::inputsUrl("knn_biomass", year = 2011))
  expect_match(got$ua, "Mozilla/5.0")
})

test_that("SCANFI dataVersion is case-insensitive and unknown versions stop", {
  expect_identical(LandR:::.checkSCANFIVersion("v2"), "V2")
  expect_identical(LandR:::.checkSCANFIVersion("v3"), "V3")
  expect_error(LandR:::.checkSCANFIVersion("V4"), "dataVersion must be one of")
  expect_error(LandR:::.checkSCANFIVersion("foo"), "dataVersion must be one of")
  expect_error(LandR:::.checkSCANFIVersion(c("V2", "V3")), "dataVersion must be one of")

  ## the year check follows the normalised version, so "v2"/"v3" are no longer skipped
  expect_error(prepInputs_SCANFI_LCC_FAO(year = 1900, dataVersion = "v2"), "V2 Landcover")
  expect_error(prepInputs_SCANFI_LCC_FAO(year = 1900, dataVersion = "v3"), "V3 Landcover")
  expect_error(prepInputs_SCANFI_LCC_FAO(year = 2020, dataVersion = "V4"), "dataVersion must")
  expect_error(prepInputs_SCANFI_LCC_FAO(year = 2020, dataVersion = "foo"), "dataVersion must")

  expect_error(convert_SCANFI_LCC_codes(year = 1900, dataVersion = "v2"), "V2 Landcover")
  expect_error(convert_SCANFI_LCC_codes(dataVersion = "V3"), "dataVersion must")

  expect_identical(LandR:::.scanfiLCCFAOSource(2020, "v1")$targetFile,
                   LandR:::.scanfiLCCFAOSource(2020, "V1")$targetFile)
  expect_identical(LandR:::.scanfiLCCFAOSource(2020, "v2")$targetFile,
                   LandR:::.scanfiLCCFAOSource(2020, "V2")$targetFile)
  expect_error(LandR:::.scanfiLCCFAOSource(2020, "V3"), "dataVersion must")
  expect_error(LandR:::.scanfiLCCFAOSource(2020, "foo"), "dataVersion must")
})

test_that("the other SCANFI readers check dataVersion before any download", {
  expect_error(prepRawBiomassMap("SCANFI", "2020", dataVersion = "foo"), "dataVersion must")
  expect_error(prepRawBiomassMap("SCANFI", "2020", dataVersion = "V3"), "dataVersion must")
  expect_error(prepSpeciesLayers_SCANFI(dataVersion = "V4"), "dataVersion must")
  expect_error(speciesPresentFromSCANFI(dataVersion = "foo"), "dataVersion must")
  expect_error(prepInputs_SCANFI_structure("height", dataVersion = "v1"), "dataVersion must")
  ## lower case V2 passes the version check and reaches the year check
  expect_error(prepInputs_SCANFI_structure("height", year = 1900, dataVersion = "v2"),
               "available for 1985")
})

test_that("loadSCANFISpeciesLayers() checks dataVersion; loadkNNSpeciesLayers() has none", {
  expect_error(
    loadSCANFISpeciesLayers(dPath = tempdir(), sppEquiv = LandR::sppEquivalencies_CA,
                            dataVersion = "V3"),
    "dataVersion must"
  )
  expect_false("dataVersion" %in% all.names(body(LandR:::loadkNNSpeciesLayers)))
})
