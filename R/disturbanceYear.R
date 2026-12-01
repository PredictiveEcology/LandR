#' Year of the last stand-replacing disturbance, from NFDB, NBAC, CanLaD and Pre-CanLaD
#'
#' For [prepInputsStandAgeMap()] (its `firePerimeters`) and `Biomass_borealDataPrep`, which set stand age to
#' `dataYear` minus this year. Each source decides a different period, the one where it agrees best with
#' later SCANFI stand ages and biomass (an ELF 4.3 check of every forest pixel, 1950-2024). With all four
#' `sources` (the default, `"all"`):
#'
#' * from `canladStart` (1985): CanLaD (Canada Landsat Disturbance, 30 m). A pixel burned when at least
#'   `minFraction` of its CanLaD cells are wildfire (class 1, which CanLaD confirms with NBAC) in a year or
#'   the next (a late fire shows in the next summer's image); the year is that of an NFDB or NBAC polygon
#'   over the pixel in those two years, else CanLaD's. A pixel was cut when at least `minFraction` of its
#'   cells are harvest (`harvestClasses`). NFDB or NBAC polygons alone do not count: where CanLaD saw no fire,
#'   SCANFI showed a young stand after only 6-14% of them;
#' * before `canladStart`: Pre-CanLaD (Landsat disturbance 1950-1984, 30 m, part of SCANFI v2), the same way:
#'   at least `minFraction` of the pixel's cells are fire (`preCanladFireTypes`) or harvest
#'   (`preCanladHarvestTypes`) of one year. Its fire years are already corrected to NFDB or NBAC. Polygons
#'   alone do not count: 3-10 years after a 1972-1984 fire that NFDB and NBAC both mapped but Pre-CanLaD did
#'   not, SCANFI biomass was 38 t/ha, against 17 t/ha where Pre-CanLaD agreed (58 t/ha in unburned forest).
#'   Pre-CanLaD keeps one disturbance per cell, the last before 1985.
#'
#' Without `"PreCanLaD"`, the polygons decide before `canladStart`: before `agreeFrom` (1972) an NFDB
#' polygon, then NFDB and NBAC polygons of the same year (or the one polygon source given). Without
#' `"CanLaD"`, the polygons decide from `canladStart` the same way.
#'
#' Prescribed burns are not stand-replacing and are dropped from NFDB and NBAC.
#'
#' @template rasterToMatch
#' @param latestYear the year ages are for (`dataYear`): later disturbances are ignored.
#' @param destinationPath where the downloads go.
#' @param earliestYear disturbances before this year are ignored.
#' @param sources the records to use: any of `"NFDB"`, `"NBAC"`, `"CanLaD"` and `"PreCanLaD"`, or `"all"`
#'   for all four.
#' @param nfdbURL,nbacURL the NFDB and NBAC polygon archives (`NULL`: that source is not used).
#' @param canladURL folder of CanLaD's annual rasters, or `NULL` for files already in `destinationPath`.
#' @param canladFile one year's CanLaD file name, with `%d` for the year.
#' @param canladStart,agreeFrom see above.
#' @param fireClasses,harvestClasses CanLaD classes counted as stand-replacing fire and harvest.
#' @param preCanladURL folder of the Pre-CanLaD rasters, or `NULL` for files already in `destinationPath`.
#' @param preCanladFiles the Pre-CanLaD disturbance year and type rasters, named `year` and `type`.
#' @param preCanladFireTypes,preCanladHarvestTypes Pre-CanLaD types counted as stand-replacing fire and
#'   harvest (2 fire, 3 harvest, 4 insect).
#' @param minFraction share of a pixel's CanLaD or Pre-CanLaD cells that must be disturbed.
#' @param byYear `TRUE` returns every disturbance, not only the last (for a time since disturbance that ages
#'   between data years, e.g. fireSense's `youngAge`).
#'
#' @return A `SpatRaster` on `rasterToMatch` of the year of each pixel's last stand-replacing disturbance at
#'   or before `latestYear`, `NA` where there was none. With `byYear = TRUE`, a list named by year of the
#'   disturbed pixels (cell numbers of `rasterToMatch`), as [disturbancesByYear()] gives.
#'
#' @export
prepInputsDisturbanceYear <- function(
    rasterToMatch, latestYear, destinationPath, earliestYear = 1950L, sources = "all",
    nfdbURL = "https://cwfis.cfs.nrcan.gc.ca/downloads/nfdb/fire_poly/current_version/NFDB_poly.zip",
    nbacURL = "https://cwfis.cfs.nrcan.gc.ca/downloads/nbac/NBAC_1972to2025_20260513_shp.zip",
    canladURL = paste0("https://ftp.maps.canada.ca/pub/nrcan_rncan/Forests_Foret/",
                       "canlad_including_insect_defoliation/v1.1/TS_FinalFilter_20260508"),
    canladFile = "canlad_annual_%d_v1_1_20260508.tif",
    canladStart = 1985L, agreeFrom = 1972L, fireClasses = 1L, harvestClasses = c(2L, 5L),
    preCanladURL = "https://ftp.maps.canada.ca/pub/nrcan_rncan/Forests_Foret/canada_disturbances_1965to1984/v2",
    preCanladFiles = c(year = "preCanlad_disturbanceYear_v2_20251126.tif",
                       type = "preCanlad_disturbanceType_v2_20251126.tif"),
    preCanladFireTypes = 2L, preCanladHarvestTypes = 3L,
    minFraction = 0.5, byYear = FALSE) {
  latestYear <- as.integer(latestYear)
  sources <- .disturbanceSources(sources)
  polyYears <- function(url, src) {
    if (is.null(url) || !src %in% sources) return(list())
    fires <- .readFirePolys(url = url, destinationPath = destinationPath, rasterToMatch = rasterToMatch,
                            latestYear = latestYear, urlPre1972 = .nfdbPre1972URL(url, earliestYear))$fires
    d <- as.data.frame(fires)
    keep <- d$YEAR >= earliestYear
    if ("PRESCRIBED" %in% names(d)) keep <- keep & !.isPrescribed(d$PRESCRIBED)
    fires <- fires[which(keep), ]
    if (!identical(terra::crs(fires), terra::crs(rasterToMatch))) fires <- terra::project(fires, rasterToMatch)
    yrs <- sort(unique(as.integer(fires$YEAR)))
    stats::setNames(lapply(yrs, function(y)
      which(!is.na(terra::values(terra::rasterize(fires[fires$YEAR == y, ], rasterToMatch, field = 1),
                                 mat = FALSE)))), yrs)
  }
  ## pixels with at least minFraction of their fine cells TRUE in a logical raster
  frac <- function(x) {
    v <- terra::values(terra::project(x, rasterToMatch, method = "average"), mat = FALSE)
    which(!is.na(v) & v >= minFraction)
  }
  canladYears <- if ("CanLaD" %in% sources && latestYear >= canladStart) seq(canladStart, latestYear + 1L) else integer(0)
  canlad <- lapply(canladYears, function(y) {
    f <- sprintf(canladFile, y)
    r <- tryCatch(reproducible::prepInputs(
      targetFile = f, url = if (is.null(canladURL)) NULL else paste(canladURL, f, sep = "/"),
      destinationPath = destinationPath, cropTo = rasterToMatch, projectTo = NA, maskTo = NA, writeTo = NULL),
      error = function(e) if (y > latestYear) NULL else stop(e)) # next year's file may not exist yet
    if (is.null(r)) return(list(fire = integer(0), harvest = integer(0)))
    cls <- function(k) terra::classify(r, cbind(as.integer(k), 1L), others = 0L)
    list(fire = frac(cls(fireClasses)), harvest = frac(cls(harvestClasses)))
  })
  names(canlad) <- canladYears
  preCanlad <- list(fire = list(), harvest = list())
  if ("PreCanLaD" %in% sources && earliestYear < canladStart) {
    rd <- function(f) reproducible::prepInputs(
      targetFile = f, url = if (is.null(preCanladURL)) NULL else paste(preCanladURL, f, sep = "/"),
      destinationPath = destinationPath, cropTo = rasterToMatch, projectTo = NA, maskTo = NA, writeTo = NULL)
    yr <- rd(preCanladFiles[["year"]])
    ty <- rd(preCanladFiles[["type"]])
    yr <- terra::subst(yr, 999L, 1955L) # Pre-CanLaD's "unknown" year; its readme says to use 1955
    ## undisturbed cells are NA: make them 0 so they count in each pixel's share
    yr <- terra::subst(yr, NA, 0L)
    ty <- terra::subst(ty, NA, 0L)
    yrs <- sort(unique(terra::values(yr, mat = FALSE)))
    yrs <- yrs[yrs > 0L]
    yrs <- yrs[yrs >= earliestYear & yrs < canladStart & yrs <= latestYear]
    for (k in c("fire", "harvest")) {
      types <- if (k == "fire") preCanladFireTypes else preCanladHarvestTypes
      isType <- terra::classify(ty, cbind(as.integer(types), 1L), others = 0L)
      preCanlad[[k]] <- stats::setNames(lapply(yrs, function(y) frac((yr == y) * isType)), yrs)
    }
  }
  byYr <- disturbancesByYear(
    latestYear = latestYear, nfdb = polyYears(nfdbURL, "NFDB"), nbac = polyYears(nbacURL, "NBAC"),
    canladFire = lapply(canlad, `[[`, "fire"), canladHarvest = lapply(canlad, `[[`, "harvest"),
    preCanladFire = preCanlad$fire, preCanladHarvest = preCanlad$harvest, sources = sources,
    canladStart = canladStart, agreeFrom = agreeFrom, earliestYear = earliestYear)
  if (isTRUE(byYear)) {
    inRTM <- which(!is.na(terra::values(rasterToMatch, mat = FALSE)))
    return(lapply(byYr, intersect, inRTM))
  }
  out <- lastDisturbanceYear(terra::ncell(rasterToMatch), latestYear, byYr)
  terra::mask(terra::rast(rasterToMatch, vals = out), rasterToMatch)
}

#' @describeIn prepInputsDisturbanceYear the rule, on pixel indices: `nfdb`, `nbac`, `canladFire`,
#'   `canladHarvest`, `preCanladFire` and `preCanladHarvest` are lists named by year of the pixels each source
#'   flags that year. Returns a list named by year of the pixels the rule counts as disturbed that year (at or
#'   before `latestYear`).
#' @param nfdb,nbac,canladFire,canladHarvest,preCanladFire,preCanladHarvest see the description of
#'   `disturbancesByYear()`.
#' @export
disturbancesByYear <- function(latestYear, nfdb = list(), nbac = list(), canladFire = list(),
                               canladHarvest = list(), preCanladFire = list(), preCanladHarvest = list(),
                               sources = "all", canladStart = 1985L, agreeFrom = 1972L, earliestYear = 1950L) {
  sources <- .disturbanceSources(sources)
  out <- list()
  add <- function(pix, y) {
    y <- rep_len(as.integer(y), length(pix))
    keep <- y <= latestYear & y >= earliestYear
    for (yy in unique(y[keep])) {
      k <- as.character(yy)
      out[[k]] <<- sort(union(out[[k]], pix[keep & y == yy]))
    }
  }
  get <- function(l, y) { x <- l[[as.character(y)]]; if (is.null(x)) integer(0) else x }
  bothPolys <- all(c("NFDB", "NBAC") %in% sources)
  polyPix <- function(y) {
    n <- if ("NFDB" %in% sources) get(nfdb, y) else integer(0)
    b <- if ("NBAC" %in% sources) get(nbac, y) else integer(0)
    if (y < agreeFrom) n else if (bothPolys) intersect(n, b) else union(n, b)
  }
  ## polygons decide a period when the raster source for it is not used
  polyYrs <- as.integer(union(names(nfdb), names(nbac)))
  polyYrs <- polyYrs[ifelse(polyYrs < canladStart, !"PreCanLaD" %in% sources, !"CanLaD" %in% sources)]
  for (y in polyYrs) {
    pix <- polyPix(y)
    if (length(pix)) add(pix, y)
  }
  if ("PreCanLaD" %in% sources) {
    for (l in list(preCanladFire, preCanladHarvest))
      for (t in as.integer(names(l))) if (t < canladStart) add(get(l, t), t)
  }
  if ("CanLaD" %in% sources) {
    for (t in as.integer(names(canladFire))) {
      pix <- get(canladFire, t)
      if (!length(pix)) next
      ## the fire's year: a polygon over the pixel that year, else the year before, else CanLaD's
      polyNow <- union(get(nfdb, t), get(nbac, t))
      polyBefore <- union(get(nfdb, t - 1L), get(nbac, t - 1L))
      add(pix, ifelse(pix %in% polyNow, t, ifelse(pix %in% polyBefore, t - 1L, t)))
    }
    for (t in as.integer(names(canladHarvest))) {
      pix <- get(canladHarvest, t)
      if (length(pix)) add(pix, t)
    }
  }
  out[order(as.integer(names(out)))]
}

#' @describeIn prepInputsDisturbanceYear each pixel's last year in `byYear` (from `disturbancesByYear()`) at or
#'   before `latestYear`: an integer vector of length `n` (the number of pixels), `NA` where none.
#' @param n number of pixels.
#' @param byYear for `lastDisturbanceYear()`: a list named by year of pixels.
#' @export
lastDisturbanceYear <- function(n, latestYear, byYear) {
  out <- rep(NA_integer_, n)
  for (y in sort(as.integer(names(byYear)))) if (y <= latestYear) out[byYear[[as.character(y)]]] <- y
  out
}

## the records prepInputsDisturbanceYear() can use; "all" is every one
.disturbanceSourcesAll <- c("NFDB", "NBAC", "CanLaD", "PreCanLaD")
.disturbanceSources <- function(sources) {
  if (identical(sources, "all")) return(.disturbanceSourcesAll)
  bad <- setdiff(sources, .disturbanceSourcesAll)
  if (length(bad) || !length(sources))
    stop("sources must be \"all\" or any of ", paste0("\"", .disturbanceSourcesAll, "\"", collapse = ", "),
         "; got ", paste0("\"", bad, "\"", collapse = ", "))
  unique(sources)
}

## NFDB and NBAC mark prescribed burns differently (NFDB "PB"/"Y"/"TRUE", NBAC "true"); empty means not prescribed
.isPrescribed <- function(x) {
  x <- toupper(trimws(as.character(x)))
  !is.na(x) & x %in% c("TRUE", "T", "Y", "YES", "1", "PB")
}
