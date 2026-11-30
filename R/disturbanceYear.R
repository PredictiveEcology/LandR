#' Year of the last stand-replacing disturbance, from NFDB, NBAC and CanLaD
#'
#' For [prepInputsStandAgeMap()] (its `firePerimeters`) and `Biomass_borealDataPrep`, which set stand age to
#' `dataYear` minus this year. Each source decides a different period, the one where it agrees best with
#' later SCANFI stand ages (an ELF 4.3 check of every forest pixel, 1972-2024):
#'
#' * from `canladStart` (1985): CanLaD (Canada Landsat Disturbance, 30 m). A pixel burned when at least
#'   `minFraction` of its CanLaD cells are wildfire (class 1, which CanLaD confirms with NBAC) in a year or
#'   the next (a late fire shows in the next summer's image); the year is that of an NFDB or NBAC polygon
#'   over the pixel in those two years, else CanLaD's. A pixel was cut when at least `minFraction` of its
#'   cells are harvest (`harvestClasses`). NFDB or NBAC polygons alone do not count: where CanLaD saw no fire,
#'   SCANFI showed a young stand after only 6-14% of them;
#' * `agreeFrom` (1972) to `canladStart - 1`: NFDB and NBAC polygons of the same year both over the pixel;
#' * before `agreeFrom`: an NFDB polygon (the only source).
#'
#' Prescribed burns are not stand-replacing and are dropped from NFDB and NBAC.
#'
#' @template rasterToMatch
#' @param latestYear the year ages are for (`dataYear`): later disturbances are ignored.
#' @param destinationPath where the downloads go.
#' @param earliestYear disturbances before this year are ignored.
#' @param nfdbURL,nbacURL the NFDB and NBAC polygon archives (`NULL`: that source is not used).
#' @param canladURL folder of CanLaD's annual rasters, or `NULL` for files already in `destinationPath`.
#' @param canladFile one year's CanLaD file name, with `%d` for the year.
#' @param canladStart,agreeFrom see above.
#' @param fireClasses,harvestClasses CanLaD classes counted as stand-replacing fire and harvest.
#' @param minFraction share of a pixel's CanLaD cells that must be disturbed.
#' @param byYear `TRUE` returns every disturbance, not only the last (for a time since disturbance that ages
#'   between data years, e.g. fireSense's `youngAge`).
#'
#' @return A `SpatRaster` on `rasterToMatch` of the year of each pixel's last stand-replacing disturbance at
#'   or before `latestYear`, `NA` where there was none. With `byYear = TRUE`, a list named by year of the
#'   disturbed pixels (cell numbers of `rasterToMatch`), as [disturbancesByYear()] gives.
#'
#' @export
prepInputsDisturbanceYear <- function(
    rasterToMatch, latestYear, destinationPath, earliestYear = 1950L,
    nfdbURL = "https://cwfis.cfs.nrcan.gc.ca/downloads/nfdb/fire_poly/current_version/NFDB_poly.zip",
    nbacURL = "https://cwfis.cfs.nrcan.gc.ca/downloads/nbac/NBAC_1972to2025_20260513_shp.zip",
    canladURL = paste0("https://ftp.maps.canada.ca/pub/nrcan_rncan/Forests_Foret/",
                       "canlad_including_insect_defoliation/v1.1/TS_FinalFilter_20260508"),
    canladFile = "canlad_annual_%d_v1_1_20260508.tif",
    canladStart = 1985L, agreeFrom = 1972L, fireClasses = 1L, harvestClasses = c(2L, 5L),
    minFraction = 0.5, byYear = FALSE) {
  latestYear <- as.integer(latestYear)
  polyYears <- function(url) {
    if (is.null(url)) return(list())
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
  canladYears <- if (latestYear >= canladStart) seq(canladStart, latestYear + 1L) else integer(0)
  canlad <- lapply(canladYears, function(y) {
    f <- sprintf(canladFile, y)
    r <- tryCatch(reproducible::prepInputs(
      targetFile = f, url = if (is.null(canladURL)) NULL else paste(canladURL, f, sep = "/"),
      destinationPath = destinationPath, cropTo = rasterToMatch, projectTo = NA, maskTo = NA, writeTo = NULL),
      error = function(e) if (y > latestYear) NULL else stop(e)) # next year's file may not exist yet
    if (is.null(r)) return(list(fire = integer(0), harvest = integer(0)))
    frac <- function(cls) {
      x <- terra::project(terra::classify(r, cbind(as.integer(cls), 1L), others = 0L), rasterToMatch,
                          method = "average")
      v <- terra::values(x, mat = FALSE)
      which(!is.na(v) & v >= minFraction)
    }
    list(fire = frac(fireClasses), harvest = frac(harvestClasses))
  })
  names(canlad) <- canladYears
  byYr <- disturbancesByYear(
    latestYear = latestYear, nfdb = polyYears(nfdbURL), nbac = polyYears(nbacURL),
    canladFire = lapply(canlad, `[[`, "fire"), canladHarvest = lapply(canlad, `[[`, "harvest"),
    canladStart = canladStart, agreeFrom = agreeFrom, earliestYear = earliestYear)
  if (isTRUE(byYear)) {
    inRTM <- which(!is.na(terra::values(rasterToMatch, mat = FALSE)))
    return(lapply(byYr, intersect, inRTM))
  }
  out <- lastDisturbanceYear(terra::ncell(rasterToMatch), latestYear, byYr)
  terra::mask(terra::rast(rasterToMatch, vals = out), rasterToMatch)
}

#' @describeIn prepInputsDisturbanceYear the rule, on pixel indices: `nfdb`, `nbac`, `canladFire` and
#'   `canladHarvest` are lists named by year of the pixels each source flags that year. Returns a list named by
#'   year of the pixels the rule counts as disturbed that year (at or before `latestYear`).
#' @param nfdb,nbac,canladFire,canladHarvest see the description of `disturbancesByYear()`.
#' @export
disturbancesByYear <- function(latestYear, nfdb = list(), nbac = list(), canladFire = list(),
                               canladHarvest = list(), canladStart = 1985L, agreeFrom = 1972L,
                               earliestYear = 1950L) {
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
  polyYrs <- as.integer(union(names(nfdb), names(nbac)))
  for (y in polyYrs[polyYrs < canladStart]) {
    pix <- if (y < agreeFrom) get(nfdb, y) else intersect(get(nfdb, y), get(nbac, y))
    if (length(pix)) add(pix, y)
  }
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

## NFDB and NBAC mark prescribed burns differently (NFDB "PB"/"Y"/"TRUE", NBAC "true"); empty means not prescribed
.isPrescribed <- function(x) {
  x <- toupper(trimws(as.character(x)))
  !is.na(x) & x %in% c("TRUE", "T", "Y", "YES", "1", "PB")
}
