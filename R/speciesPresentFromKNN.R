utils::globalVariables(c(
  "allPres", "allPresFac", "KNN", "LANDIS_traits", "NTEMS_Species_Code", "pixel", "variable"
))

####kNN ####

maskTo <- utils::getFromNamespace("maskTo", "reproducible")
projectTo <- utils::getFromNamespace("projectTo", "reproducible")

#' Make a species factor raster from KNN
#'
#' This will download all KNN layers in Forests of Canada, and make
#' a factor raster at resolution provided by `res` (larger is faster).
#'
#' @param year Default (and only implemented) is 2011. This will download the 2011 KNN data layers
#'
#' @param dPath A character string indicating where to download all the KNN layers
#'
#' @param res The resolution (one dimension, in m) for the resulting raster
#'
#' @param minPctCover An integer indicating what percent cover a species must have
#'   in a pixel to be considered present in that pixel.
#'
#' @return A `SpatRaster` object with 2 layers: `"speciesPresent"` is a factor, with
#' a legend (i.e., it is numbers on a map, that correspond to a legend) and
#' `"numberSpecies"` which represents the number of species in each pixel.
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("googledrive", quietly = TRUE)) {
#'   ## Make the dataset
#'   speciesPresent <- speciesPresentFromKNN(dPath = file.path(tempdir(), "data_KNN"))
#'
#'   ## To upload this:
#'   speciesPresentRas <- terra::rast(speciesPresent)[[1]]
#'   fn <- "SpeciesPresentInCanadianForests.tif"
#'   writeRaster(speciesPresentRas, file = fn)
#'   zipFn <- gsub(".tif", ".zip", fn)
#'   zip(files = dir(pattern = fn), zipFn)
#'   out <- googledrive::drive_put(zipFn)
#'
#'   ## Note: previous file (cropped to boreal forest)
#'   ## available at "1Oj78jJBeha5L6XDBBdWDAfimgNjYc9UD"
#'   driveID <- "1J8fN7clZeqjd7yhiDWi13uoCBL8OensF"
#'
#'   ## Get species list
#'   sa <- LandR::randomStudyArea(size = 1e11)
#'   species <- LandR::speciesInStudyArea(sa, dataSOurce = "KNN")
#' }
#' }
#'
#' @export
speciesPresentFromKNN <- function(year = 2011, dPath = asPath("."), res = 2000, minPctCover = 10) {
  studyAreaED <- Cache(
    prepInputs,
    url = "https://sis.agr.gc.ca/cansis/nsdb/ecostrat/district/ecodistrict_shp.zip",
    destinationPath = dPath,
    # fun = quote(SA_ERIntersect(x = targetFilePath, studyArea)),
    overwrite = FALSE
  )

  opts <- options("reproducible.useTerra" = TRUE)
  on.exit(options(opts), add = TRUE)
  studyAreaER <- Cache(
    prepInputs,
    url = "https://sis.agr.gc.ca/cansis/nsdb/ecostrat/region/ecodistrict_shp.zip",
    destinationPath = dPath,
    fun = "terra::vect",
    overwrite = TRUE
  )

  templateCRS <- reproducible::prepInputs(
    url = paste0(
      "https://www12.statcan.gc.ca/census-recensement/2021/",
      "geo/sip-pis/boundary-limites/files-fichiers/lpr_000a21a_e.zip"
    ),
    destinationPath = dPath
  )
  sa <- projectTo(studyAreaER, terra::crs(templateCRS))

  allForestedStk <- Cache(loadAndAggregateKNN, dPath, res, sa)
  allForestedStk <- round(allForestedStk, 0)
  allForestedStk[allForestedStk <= minPctCover] <- 0

  numSp <- sum(allForestedStk > 0)

  mat <- terra::values(allForestedStk)
  dt <- as.data.table(mat)
  dt[, pixel := seq_len(.N)]
  dt2 <- melt(dt, measure.vars = setdiff(colnames(dt), "pixel"), na.rm = TRUE, id.vars = "pixel")
  dt2 <- dt2[value != 0]
  setorderv(dt2, c("pixel", "variable"))
  dt3 <- dt2[, list(allPres = paste(variable, collapse = "__")), by = "pixel"]
  dt3[, allPresFac := factor(allPres)]

  ## Create a new empty rast
  speciesPres <- terra::rast(allForestedStk[[1]])
  ## fill it with the integer values
  speciesPres[dt3$pixel] <- as.integer(dt3$allPresFac)
  names <- unique(dt3$allPresFac)
  numerics <- as.integer(names)
  ## assign the levels
  levels(speciesPres) <- data.frame(ID = numerics, category = names)

  return(c(speciesPres, numSp))
}

#' Make a species factor raster based on NTEMS Data
#'
#' This will download NTEMS dominant species layer for 2011 for forests of Canada, and make
#' a factor raster at resolution provided by `res` (larger is faster).
#'
#' @param dPath A character string indicating where to download all the NTEMS layers
#'
#' @param res The resolution (one dimension, in m) for the resulting raster
#'
#' @param year Default (and only implemented) is 2011. This will download the 2011 NTEMS species layer
#'
#' @template rasterToMatch
#'
#' @template studyArea
#'
#' @param ... Additional arguments passed to [reproducible::Cache()]
#'            and [equivalentName()]. Also valid: `outputPath`, and `studyAreaName`.
#'
#' @return A `SpatRaster` object with 2 layers: `"speciesPresent"` is a factor, with
#' a legend (i.e., it is numbers on a map, that correspond to a legend) and
#' `"numberSpecies"` which represents the number of species in each pixel.
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("googledrive", quietly = TRUE)) {
#'   # Make the dataset
#'   speciesPresent <- speciesPresentFromNTEMS(dPath = "~/data/NTEMS")
#'
#'   # To upload this:
#'   speciesPresentRas <- terra::rast(speciesPresent)[[1]]
#'   fn <- "SpeciesPresentInCanadianForests_NTEMS.tif"
#'   writeRaster(speciesPresentRas, file = fn)
#'   zipFn <- gsub(".tif", ".zip", fn)
#'   zip(files = dir(pattern = fn), zipFn)
#'   out <- googledrive::drive_put(zipFn)
#'
#'   ## Get species list
#'   sa <- LandR::randomStudyArea(size = 1e11)
#'   species <- LandR::speciesInStudyArea(sa, dataSource = "NTEMS")
#' }
#' }
#'
#' @export
speciesPresentFromNTEMS <- function(
  dPath = asPath("."),
  res = 2400,
  year = 2011,
  rasterToMatch = NULL,
  studyArea = NULL,
  ...
) {
  dots <- list(...)

  if (!requireNamespace("terra", quietly = TRUE)) {
    ## since terra is dependency of raster, it should already be installed, but just in case...
    stop(
      "Suggested package 'terra' not installed.\n",
      "Install it using `install.packages('terra')`."
    )
  }
  oPath <- if (!is.null(dots$outputPath)) dots$outputPath else dPath

  if ("cachePath" %in% names(dots)) {
    cachePath <- dots$cachePath
  } else {
    cachePath <- getOption("reproducible.cachePath")
  }

  sppEquiv <- get(
    data("sppEquivalencies_CA", package = "LandR", envir = environment()),
    inherits = FALSE
  )

  opts <- options("reproducible.useTerra" = TRUE)
  on.exit(options(opts), add = TRUE)

  SppURL <- paste0(
    "https://opendata.nfis.org/downloads/forest_change/CA_Tree_Species_Classification_",
    year,
    ".zip"
  )
  SppRast <- prepInputs(url = SppURL, destinationPath = dPath)
  ## For some reason the raster is not trimmed - this reduces the pixel count by 30%
  SppRast <- terra::trim(SppRast)
  NAflag(SppRast) <- 0 #so we don't make an NA raster when we use aggregate/segregate

  aggName <- file.path(dPath, paste0("CA_Tree_Species_NTEMS_", year, "_120m.tif"))

  NAflag(SppRast) <- 0

  SppRast <- terra::aggregate(
    SppRast,
    fact = 4,
    fun = "modal",
    na.rm = TRUE,
    filename = aggName,
    overwrite = TRUE
  )
  uniqueVals <- as.data.table(terra::unique(SppRast)) #for later

  segFile <- file.path(dPath, paste0("CA_Tree_Species", year, "_120m_seg.tif"))

  SppRast <- terra::segregate(
    SppRast,
    classes = uniqueVals$NTEMS_Species_Code,
    keep = TRUE,
    other = 0,
    filename = segFile,
    overwrite = TRUE
  )

  newAggName <- file.path(dPath, paste0("CA_Tree_Species", year, "_", res, ".tif"))

  SppRast <- terra::aggregate(
    SppRast,
    ceiling(res / 120),
    fun = "max",
    overwrite = TRUE,
    na.rm = TRUE,
    filename = newAggName
  )

  sppEquiv <- sppEquiv[, .SD, .SDcol = c("NTEMS_Species_Code", "LandR")] ## matching NTEMS spp code to sppEquivCol

  setnames(uniqueVals, new = "NTEMS_Species_Code")

  uniqueVals <- sppEquiv[uniqueVals, on = c("NTEMS_Species_Code")] ## pulling all species from NTEMS layer
  uniqueVals <- unique(uniqueVals[, .(NTEMS_Species_Code, LandR)])

  ## note that Pinu_alb and Pice_abi both dropped
  ActualNTEMS <- as.integer(names(SppRast))
  uniqueVals <- uniqueVals[NTEMS_Species_Code %in% ActualNTEMS, ]
  names(SppRast) <- c(uniqueVals$LandR)

  ## one last time because aggregate or segregate reintroduces zeroes
  NAflag(SppRast) <- 0

  numSp <- sum(SppRast > 0, na.rm = TRUE)

  mat <- terra::values(SppRast)
  dt <- as.data.table(mat)
  dt[, pixel := seq_len(.N)]
  dt2 <- melt(dt, measure.vars = setdiff(colnames(dt), "pixel"), na.rm = TRUE, id.vars = "pixel")
  dt2 <- dt2[value != 0]
  setorderv(dt2, c("pixel", "variable"))
  dt3 <- dt2[, list(allPres = paste(variable, collapse = "__")), by = "pixel"]
  dt3[, allPresFac := factor(allPres)]

  ## Create a new empty raster
  speciesPres <- terra::rast(SppRast[[1]])
  ## fill it with the integer values
  speciesPres[dt3$pixel] <- as.integer(dt3$allPresFac)
  names <- unique(dt3$allPresFac)
  numerics <- as.integer(names)
  ## assign the levels
  levels(speciesPres) <- data.frame(ID = numerics, category = names)

  return(c(speciesPres, numSp))
}

#' Make a species factor raster based on SCANFI Data
#'
#' This will download SCANFI species layer for forests of Canada, and make
#' a factor raster at resolution provided by `res` (larger is faster).
#'
#' @param dPath A character string indicating where to download all the SCANFI layers
#'
#' @param res The resolution (one dimension, in m) for the resulting raster
#'
#' @param year data year for SCANFI data. 2000, 2010, and 2020 possible for V1.
#'    1985, 1990, 1995, 2000, 2005, 2010, 2015, 2020 (default), 2025 possible for V2.
#'
#' @param dataVersion Character. SCANFI product version for data, case-insensitive (`"v2"` is
#'    `"V2"`). Default is currently V2. V1 also available. Any other value stops with an error.
#'
#' @param minPctCover An integer indicating what percent cover a species must have
#' in a pixel to be considered present in that pixel.
#'
#' @return A `SpatRaster` object with 2 layers: `"speciesPresent"` is a factor, with
#' a legend (i.e., it is numbers on a map, that correspond to a legend) and
#' `"numberSpecies"` which represents the number of species in each pixel.
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("googledrive", quietly = TRUE)) {
#'   # Make the dataset
#'   speciesPresent <- speciesPresentFromSCANFI(dPath = "~/data/SCANFI")
#'
#'   # To upload this:
#'   speciesPresentRas <- speciesPresent[[1]]
#'   fn <- "SpeciesPresentInCanadianForests_SCANFI.tif"
#'   writeRaster(speciesPresentRas, file = fn)
#'   zipFn <- gsub(".tif", ".zip", fn)
#'   zip(files = dir(pattern = fn), zipFn)
#'   out <- googledrive::drive_put(zipFn)
#'
#'   ## Get species list
#'   sa <- LandR::randomStudyArea(size = 1e11)
#'   species <- LandR::speciesInStudyArea(sa, dataSource = "SCANFI")
#' }
#' }
#'
#' @export
speciesPresentFromSCANFI <- function(
  year = 2020,
  dataVersion = "V2",
  dPath = asPath("."),
  res = 2400,
  minPctCover = 10
) {
  dataVersion <- .checkSCANFIVersion(dataVersion, c("V1", "V2"))
  studyAreaED <- Cache(
    prepInputs,
    url = "https://sis.agr.gc.ca/cansis/nsdb/ecostrat/district/ecodistrict_shp.zip",
    destinationPath = dPath,
    # fun = quote(SA_ERIntersect(x = targetFilePath, studyArea)),
    overwrite = FALSE
  )

  opts <- options("reproducible.useTerra" = TRUE)
  on.exit(options(opts), add = TRUE)
  studyAreaER <- Cache(
    prepInputs,
    url = "https://sis.agr.gc.ca/cansis/nsdb/ecostrat/region/ecodistrict_shp.zip",
    destinationPath = dPath,
    fun = "terra::vect",
    overwrite = TRUE
  )

  templateCRS <- reproducible::prepInputs(
    url = paste0(
      "https://www12.statcan.gc.ca/census-recensement/2021/",
      "geo/sip-pis/boundary-limites/files-fichiers/lpr_000a21a_e.zip"
    ),
    destinationPath = dPath
  )
  sa <- terra::project(studyAreaER, templateCRS)

  allForestedStk <- loadAndAggregateSCANFI(year = year, dataVersion, dPath, res, sa) |> Cache()
  allForestedStk <- round(allForestedStk, 0)
  allForestedStk[allForestedStk <= minPctCover] <- 0

  numSp <- sum(allForestedStk > 0)

  mat <- terra::values(allForestedStk)
  dt <- as.data.table(mat)
  dt[, pixel := seq_len(.N)]
  dt2 <- melt(dt, measure.vars = setdiff(colnames(dt), "pixel"), na.rm = TRUE, id.vars = "pixel")
  dt2 <- dt2[value != 0]
  setorderv(dt2, c("pixel", "variable"))
  dt3 <- dt2[, list(allPres = paste(variable, collapse = "__")), by = "pixel"]
  dt3[, allPresFac := factor(allPres)]

  ## Create a new empty rast
  speciesPres <- terra::rast(allForestedStk[[1]])
  ## fill it with the integer values
  speciesPres[dt3$pixel] <- as.integer(dt3$allPresFac)
  names <- unique(dt3$allPresFac)
  numerics <- as.integer(names)
  ## assign the levels
  levels(speciesPres) <- data.frame(ID = numerics, category = names)

  return(c(speciesPres, numSp))
}

#' Get species list in a given study area for a forest in Canada
#'
#' `speciesInStudyArea` defaults to use a URL of a dataset uploaded to Google Drive that is
#' from Canadian Forests,
#' but a different factor raster can be passed e.g., from `speciesPresentFromKNN`.
#'
#' @template studyArea
#'
#' @param url A url to get a `speciesPresence` raster e.g., from `peciesPresentFromKNN`
#'
#' @param speciesPresentRas A factor raster where the character string is a string of
#'   species names, separated by 2 underscores, sorted alphabetically. Can be produced
#'   with `speciesPresentFromKNN`
#'
#' @param sppEquivCol An optional column from `LandR::sppEquivalencies_CA`.
#'   If passed the KNN species will be returned according to this naming convention.
#'   It does not change which rows the returned `sppEquiv` has; a merged hybrid spruce row
#'   reports the target species' name in this column.
#'
#' @param dataSource Character. Either KNN, NTEMS, or SCANFI. Defaults to KNN to obtain species from layer
#'   created using species cover data from KNN. Also able to obtain species from SCANFI species cover layers
#'   and NTEMS Dominant Species Layer (though less species will be included from the latter).
#'
#' @param dataYear Numeric. Different source data years are available for different data sources.
#'   2011 for KNN, 2011 for NTEMS, and every 5 years from 1985-2025 for SCANFI V2.
#'
#' @param dPath Passed to `destinationPath` in `preProcess`.
#'
#' @param mergeHybridSpruce Which species the hybrid white x Engelmann spruce (`Pice_eng_gla`)
#'   is merged into in the returned `sppEquiv`: `"engelmann"` (`Pice_eng`), `"white"`
#'   (`Pice_gla`), or `NA` to keep `Pice_eng_gla` as its own species.
#'   Only the hybrid being on the raster triggers the merge. Its rows then take the target
#'   species' `LandR`, `LANDIS_traits` and `sppEquivCol` names, and the target's row is added
#'   if the target is not on the raster.
#'   Defaults to `getOption("LandR.mergeHybridSpruce", "engelmann")`.
#'
#' @return A named list of length 3: `speciesRas` is a factor `RasterLayer`,
#' `speciesList` is a character string containing the unique, sorted
#' species on the `speciesRas`, for convenience, and `sppEquiv` is a `data.table`:
#' the rows of `sppEquivalencies_CA` for those species, matched on the `LandR` column
#' whatever naming the raster uses (so the rows are the same for any `sppEquivCol`),
#' without `_Spp` genus entries, keeping only species with `LANDIS_traits`, and with
#' `Pice_eng_gla` merged as set by `mergeHybridSpruce`.
#'
#' @export
speciesInStudyArea <- function(
    studyArea,
    url = NULL,
    speciesPresentRas = NULL,
    sppEquivCol = NULL,
    dataSource = "SCANFI",
    dataYear = 2025,
    dPath = getOption("reproducible.destinationPath"),
    mergeHybridSpruce = getOption("LandR.mergeHybridSpruce", "engelmann")
) {
  if (!(dataSource %in% c("KNN", "NTEMS", "SCANFI"))) {
    stop("Data Source must be either KNN, NTEMS, or SCANFI")
  }
  if (length(mergeHybridSpruce) != 1 ||
      !(is.na(mergeHybridSpruce) || mergeHybridSpruce %in% c("engelmann", "white"))) {
    stop("mergeHybridSpruce (option 'LandR.mergeHybridSpruce') must be \"engelmann\", ",
         "\"white\" or NA; got ", deparse(mergeHybridSpruce))
  }
  if (dataSource == "NTEMS") {
    warning(
      "The NTEMS data includes only dominant species and thus using this dataset will likely result in fewer species returned.

      speciesInStudyArea data for NTEMS is currently available for 2011 only."
    )
    if (is.null(speciesPresentRas)) {
      if (is.null(url)) {
        url <- "https://drive.google.com/file/d/1AytH5-4FZ3XpOFOiVFqUCLrMtavNmHuj"
      }
      speciesPres <- preProcess(url = url, destinationPath = dPath)
      speciesPresRas <- rasterRead(speciesPres$targetFilePath)
    } else {
      speciesPresRas <- speciesPresentRas
    }

    bb <- postProcess(x = speciesPresRas, studyArea = studyArea)
    rasLevs <- as.data.table(levels(speciesPresRas[[1]]))

    speciesCommunities <- na.omit(rasLevs[rasLevs[["value"]] %in% as.vector(bb[[1]])]$category)

    sppNames <- speciesCommunities
    # else
    if (!is.null(sppEquivCol)) {
      sppEquiv <- LandR::sppEquivalencies_CA
      species <- unique(sppEquiv[LandR %in% speciesCommunities, ][[sppEquivCol]])
      species <- species[!species == ""]
    } else {
      species <- speciesCommunities
    }
  } else if (dataSource == "KNN" | dataSource == "SCANFI") {
    ## Only the download belongs under `is.null(speciesPresentRas)`. The postProcess and the
    ## species extraction used to be inside it too, so a supplied raster stopped with
    ## "object 'bb' not found", and a supplied `url` was never downloaded.
    if (is.null(speciesPresentRas)) {
      if (is.null(url)) {
        if (dataSource == "KNN") {
            url <- "https://drive.google.com/file/d/1J8fN7clZeqjd7yhiDWi13uoCBL8OensF"
        } else if (dataSource == "SCANFI") {
          if (dataYear == 2025) {
            url <- "https://drive.google.com/file/d/1dWL-iuZ7KQ2owRpDQ6VRHH0SgH2VuUYq"
          } else if (dataYear == 2020) {
            url <- "https://drive.google.com/file/d/1l9G1k9lOd53TeXP0rE8RNEzw4WUo9QOH"
          } else if (dataYear == 2015) {
            url <- "https://drive.google.com/file/d/1xU62QCQzQGpCRMD4AyfjOGXhjOOsx4Jx"
          } else if (dataYear == 2010) {
            url <- "https://drive.google.com/file/d/1Cr1QC8Ze-4k0vJQ7o-DB9eGrlz1X2y3X"
          } else if (dataYear == 2005) {
            url <- "https://drive.google.com/file/d/1kLQXLnBeeqHcFFVwmJ_GM12cnWEhtwl_"
          } else if (dataYear == 2000) {
            url <- "https://drive.google.com/file/d/1RC4iLL1ccP8cdm-tGAXPT3jwEVqk5dTK"
          } else if (dataYear == 1995) {
            url <- "https://drive.google.com/file/d/1uC0ZnsUITA_pOdbaVney4J_AoRIb6w_U"
          } else if (dataYear == 1990) {
            url <- "https://drive.google.com/file/d/1NQEyf4xvdjRRMlKxnWVpWXWqYZJ2Uw0w"
          } else if (dataYear == 1985) {
            url <- "https://drive.google.com/file/d/1sYou5hkdv3rIeB-frupz7K7ImykK_GQg"
          }
        }
      }
      speciesPres <- preProcess(url = url, destinationPath = dPath)
      speciesPresRas <- rasterRead(speciesPres$targetFilePath)
    } else {
      speciesPresRas <- speciesPresentRas
    }

    bb <- postProcess(x = speciesPresRas, studyArea = studyArea)

    rasLevs <- as.data.table(levels(bb))
    # if (is(speciesPresRas, "RasterLayer")) {
    #   bb <- raster::deratify(bb)
    # }
    IDcol <- names(rasLevs)[1]
    speciesCommunities <- na.omit(rasLevs[rasLevs[[IDcol]] %in% as.vector(bb[[1]])]$category)
    species <- as.character(speciesCommunities)
    species <- unique(unlist(strsplit(species, "__")))
    sppNames <- species

    if (!is.null(sppEquivCol) & is.null(speciesPresentRas)) {
      sppEquiv <- LandR::sppEquivalencies_CA
      species <- unique(sppEquiv[get(dataSource) %in% species, .SD, ][[sppEquivCol]])
      species <- species[!species == ""]
    }
  }

  ## The species table for the study area, built as fireSense_ELFs built it for itself: no
  ## `_Spp` genus entries, only species with LANDIS traits, and the hybrid white x Engelmann
  ## spruce (`Pice_eng_gla`) merged into the species `mergeHybridSpruce` names (Engelmann by
  ## default, added for ForSITE; NA for no merge). Built from the names on the raster, before
  ## any `sppEquivCol` renaming of `speciesList`. Rows are found and merged on the `LandR`
  ## column, whatever naming the raster uses, so `sppEquivCol` does not change which rows come
  ## back; it is only the name a merged hybrid row reports, with `LandR` and `LANDIS_traits`.
  spp <- grep("_Spp", as.character(sppNames), invert = TRUE, value = TRUE)
  sppLandR <- equivalentName(spp, LandR::sppEquivalencies_CA, column = "LandR",
                             searchColumn = equivalentNameColumn(spp, LandR::sppEquivalencies_CA))
  sppLandR <- sppLandR[!is.na(sppLandR) & nzchar(sppLandR)]
  mergeHybrid <- !is.na(mergeHybridSpruce) && "Pice_eng_gla" %in% sppLandR
  if (mergeHybrid) {
    mergeInto <- c(engelmann = "Pice_eng", white = "Pice_gla")[[mergeHybridSpruce]]
    sppLandR <- union(sppLandR, mergeInto)
  }
  sppEquiv <- LandR::sppEquivalencies_CA[LandR %in% sppLandR & LANDIS_traits != ""]
  if (mergeHybrid) {
    target <- LandR::sppEquivalencies_CA[LandR == mergeInto][1]
    hybridRows <- which(sppEquiv$LandR == "Pice_eng_gla")
    for (nameCol in unique(c("LandR", "LANDIS_traits", sppEquivCol))) {
      set(sppEquiv, hybridRows, nameCol, target[[nameCol]])
    }
  }

  return(list(speciesRas = bb, speciesList = species, sppEquiv = sppEquiv))
}


#' @keywords internal
forestOutline <- function(x) {
  x1 <- terra::vect(x)
  bf2 <- terra::simplifyGeom(x1, tolerance = 5000)
  bf3 <- terra::makeValid(bf2)
  bf4 <- terra::aggregate(bf3)
  bf5 <- terra::makeValid(bf4)
  bf6 <- terra::buffer(bf5, 6000)
  bf7 <- terra::aggregate(bf6)
  bf8 <- terra::buffer(bf7, -6000)
}

# ## TODO: randomized URL changes
# borealForestURL <- "https://d278fo2rk9arr5.cloudfront.net/downloads/boreal.zip"

#' @keywords internal
SA_ERIntersect <- function(x, studyArea) {
  x <- sf::st_read(x)
  sa_sf <- sf::st_as_sf(studyArea)
  ecoregions <- sf::st_transform(x, sf::st_crs(sa_sf))
  studyAreaER <- sf::st_intersects(ecoregions, sa_sf, sparse = FALSE)
  terra::vect(sf::as_Spatial(ecoregions[studyAreaER, ]))
}

#' @keywords internal
loadAndAggregateKNN <- function(dPath, res, sa) {
  ll <- loadkNNSpeciesLayers(dPath, sppEquiv = LandR::sppEquivalencies_CA, sppEquivCol = "KNN")
  llCoarse <- terra::aggregate(ll, res / 250)
  postProcess(llCoarse, cropTo = sa, maskTo = sa, method = "near")
}

#' @keywords internal
loadAndAggregateSCANFI <- function(year, dataVersion, dPath, res, sa) {
  ll <- loadSCANFISpeciesLayers(
    year = year,
    dataVersion = dataVersion,
    dPath = dPath,
    sppEquiv = LandR::sppEquivalencies_CA,
    sppEquivCol = "SCANFI"
  )
  llCoarse <- terra::aggregate(ll, res / 30)
  postProcess(llCoarse, cropTo = sa, maskTo = sa, method = "near")
}
