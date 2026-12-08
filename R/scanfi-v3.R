## ---------------------------------------------------------------------------
## SCANFI v3 land cover
##
## Unlike V1/V2, which are distributed pre-converted to Canada LCC codes through
## Google Drive, V3 is published by NRCan as one Cloud-Optimized GeoTIFF per year,
## with its own 20-class legend. prepInputs_SCANFI_LCC_FAO() reads it with prepInputs()
## like V1/V2 (prepInputs() reads only the study-area window of a COG), and this file
## holds its URL and the crosswalk to Canada LCC codes.
## ---------------------------------------------------------------------------

## SCANFI v3 publishes one landcover layer per year, 1985-2025
.scanfi_v3_years <- 1985:2025

## The COGs come from ftp.maps.canada.ca over https (the host LandR uses for other NRCan
## layers), which serves byte ranges to any client. The other NRCan endpoint,
## download-telecharger.services.geo.ca, needs a browser-like User-Agent and returned 403 to
## every request once many workers read from it at once (2026-09-28).

#' Crosswalk from SCANFI v3 land-cover codes to Canada LCC codes
#'
#' SCANFI v3's landcover legend (see the Open Canada record
#' <https://open.canada.ca/data/en/dataset/50f132f9-f312-4951-bb9f-9ea99580f29f>) has 20
#' classes and no wetland class. This table maps each to the Canada LCC code `LandR` and
#' `fireSenseUtils` use elsewhere (the same codes NTEMS and SCANFI V2 use). Code 4, burn
#' scars, has no Canada LCC equivalent -- it is not shrubland, and collapsing it into 50
#' would blur a recent burn with land that has always been shrubby -- so it keeps its own
#' code, 60, which [.applyForestLand()] always relabels to `disturbedCode` (240), whether or
#' not the pixel is forest land. Cropland, urban and road (17-19) have no analogue in the
#' 20-230 Canada LCC scheme used here and are mapped to 0 (no data), matching how V2 and
#' NTEMS handle land uses outside that scheme. Code 255 (the source's NoData value) maps
#' to `NA`.
#'
#' @format A `data.frame` with one row per SCANFI v3 code (1-20, plus 255 for NoData) and
#'   columns `scanfiV3` (the source code), `lcc` (the Canada LCC code, or `NA`), and
#'   `description`.
#'
#' @export
scanfiV3ToCanadaLCC <- data.frame(
  scanfiV3 = c(1:20, 255L),
  lcc = c(
    20, 30, 33, 60, 40, 100, 50, 50, 220, 230,
    210, 210, 210, 210, 210, 210, 0, 0, 0, 31,
    NA
  ),
  description = c(
    "Water", "Rock", "Soil", "Burn scars (SCANFI v3 only; not a Canada LCC code)",
    "Lichen", "Herbaceous", "Low shrubs", "Tall shrubs", "Treed broadleaf",
    "Treed mixed", "Treed coniferous", "Treed coniferous with lichen",
    "Treed coniferous with rock/soil", "Treed coniferous with herbs",
    "Treed coniferous with low shrub", "Treed coniferous with tall shrub",
    "Cropland", "Urban", "Road", "Snow/Ice",
    "No data"
  ),
  stringsAsFactors = FALSE
)

#' Where one year of SCANFI v3 land cover comes from
#'
#' @param year A year SCANFI v3 publishes, `r min(.scanfi_v3_years)`-`r max(.scanfi_v3_years)`.
#'
#' @return The https URL of that year's national Cloud-Optimized GeoTIFF.
#'
#' @keywords internal
.scanfiV3Url <- function(year) {
  if (!(year %in% .scanfi_v3_years)) {
    stop("SCANFI V3 Landcover does not exist for this year")
  }
  paste0(
    "https://ftp.maps.canada.ca/pub/nrcan_rncan/Forests_Foret/",
    "SCANFI/v3/cog_SCANFI_landcover_", year, "_v3_20260528.tif"
  )
}

#' Recode a SCANFI v3 land-cover raster to Canada LCC codes
#'
#' @param lcc A `SpatRaster` of SCANFI v3 codes (1-20, `NA` for NoData).
#'
#' @return A `SpatRaster` of Canada LCC codes, per [scanfiV3ToCanadaLCC].
#'
#' @keywords internal
.applySCANFIv3Crosswalk <- function(lcc) {
  terra::subst(
    lcc,
    from = scanfiV3ToCanadaLCC$scanfiV3,
    to = scanfiV3ToCanadaLCC$lcc,
    datatype = "INT1U",
    NAflag = 255
  )
}

#' The years SCANFI publishes
#'
#' @param version `"V2"` (every 5 years, 1985-2025; species, biomass, age) or `"V3"` (every
#'   year, 1985-2025; land cover).
#'
#' @return Integer vector of years.
#'
#' @export
scanfiYears <- function(version = c("V2", "V3")) {
  version <- match.arg(version)
  as.integer(switch(version, V2 = .scanfi_v2_years, V3 = .scanfi_v3_years))
}
