#' `LandR` options
#'
#' These provide top-level settings for `LandR` functions and the `LandR` `SpaDES` modules.
#' To see defaults, run `LandROptions()`. See Details below.
#'
#' @details
#' Below are options that can be set with `options("LandR.xxx" = newValue)`, where `xxx` is
#' one of the values below, and `newValue` is a new value to give the option. Sometimes these
#' options can be placed in the user's `.Rprofile` file so they persist between sessions.
#'
#' \describe{
#'   \item{`assertions`}{
#'     Default: `TRUE`. If `TRUE`, additional code checks are run during function calls;
#'     see [assertions].
#'   }
#'   \item{`forestLandUseCache`}{
#'     Default: unset, which means the forest-land inputs of [prepInputs_SCANFI_LCC_FAO()]
#'     and [prepInputs_NTEMS_LCC_FAO()] -- the FAO forest layer and each `forestLandYears`
#'     land cover -- are cached as `options("reproducible.useCache")` says, like any other
#'     `Cache()` call. Set it to `"always"` to cache them even when that option is `FALSE`,
#'     so a caller that prepares several years of one study area prepares each input once:
#'     `fireSense` runs under `spades.useCache = "eventsOnly"`, which sets
#'     `reproducible.useCache = FALSE`. Any other value is passed to `Cache(useCache = )`.
#'   }
#'   \item{`leadingSpeciesProp`}{
#'     Default: unset, which means it takes the value of `mixedwoodProp`. The share ONE
#'     species must hold for the stand to be called its own rather than mixed. A user who
#'     wants "just a majority" can set it to `0.51` without moving the mixedwood definition.
#'     Read with [leadingSpeciesProp()]; used by [vegTypeMapGenerator()] and
#'     [vegTypeGenerator()] for `mixedType` other than 2.
#'   }
#'   \item{`subsetDataSize`}{
#'     Default: `500L`. The maximum number of rows [subsetDT()] keeps per group when
#'     subsampling data for model fitting, and the default of the `LandR` modules'
#'     `subsetData*Model` parameters. Read with [subsetDataSize()]. It was 50 for years, set
#'     when these fits were expensive; at that size repeated runs of the same simulation gave
#'     visibly different `maxB`.
#'   }
#'   \item{`mergeHybridSpruce`}{
#'     Default: `"engelmann"`. Which species the hybrid white x Engelmann spruce
#'     (`Pice_eng_gla`) is merged into in the `sppEquiv` returned by [speciesInStudyArea()]:
#'     `"engelmann"` (`Pice_eng`), `"white"` (`Pice_gla`), or `NA` for no merging.
#'   }
#'   \item{`mixedwoodProp`}{
#'     Default: `0.75`. The share of a stand held by a GROUP -- all conifers, or all
#'     broadleaves -- at or above which the stand stops being mixedwood. This is the
#'     definition the national products use: NTEMS/EOSD (Wulder & Nelson 2003) and the NFI
#'     photo plot dictionary call a stand coniferous or broadleaf at 75% or more of total
#'     basal area (photo plots: total tree volume), mixed wood when neither group reaches it.
#'     Deciduous conifers count as conifers (`Larix` is `Type == "Conifer"` in
#'     [sppEquivalencies_CA]). Read with [mixedwoodProp()]; used by [vegTypeMapGenerator()]
#'     and [vegTypeGenerator()] with `mixedType = 2`, [lccMapGenerator()] and [plotVTM()].
#'   }
#'   \item{`scanfiMirror`}{
#'     Default: `TRUE`. When no `reproducible.urlRemap` is set, LandR fetches SCANFI from the
#'     PredictiveEcology arbutus mirror instead of Google Drive for the length of each SCANFI
#'     download, so the ids that 404 for anonymous users resolve and no login is needed; see
#'     [scanfiUrlRemap()]. `forestInputs.scanfiMirror`, when set, takes precedence; it switches
#'     the mirror for LandR and forestInputs alike.
#'   }
#'   \item{`verbose`}{
#'     Default: `1`. The default `verbose` argument of functions that report their progress,
#'     e.g., [updateCohortData()] and [LANDISDisp()]. Higher numbers give more messages.
#'   }
#' }
#'
#' @return
#' A named list of the `LandR` options and their default values, as set by `.onLoad()` when
#' the package is loaded. Options the user has already set are not overwritten.
#'
#' @aliases opts.LandR
#' @export
#' @rdname LandROptions
LandROptions <- function() {
  list(
    LandR.assertions = TRUE,
    ## NULL: the forest-land inputs follow reproducible.useCache; see .forestLandUseCache()
    LandR.forestLandUseCache = NULL,
    ## A NULL default documents the option without setting it: `options()` ignores a NULL, so
    ## leadingSpeciesProp() still falls through to LandR.mixedwoodProp. Setting it here would
    ## fix it at load, and moving LandR.mixedwoodProp afterwards would no longer move it.
    LandR.leadingSpeciesProp = NULL,
    LandR.mergeHybridSpruce = "engelmann",
    ## THE one place a leading/mixedwood threshold is written down. Everything reads it through
    ## mixedwoodProp() / leadingSpeciesProp(); no function carries its own default.
    LandR.mixedwoodProp = 0.75,
    ## fetch SCANFI from the arbutus mirror when no reproducible.urlRemap is set; see
    ## ?scanfiUrlRemap
    LandR.scanfiMirror = TRUE,
    ## THE one place the subsample size is written down; see subsetDataSize().
    LandR.subsetDataSize = 500L,
    LandR.verbose = 1
  )
}
