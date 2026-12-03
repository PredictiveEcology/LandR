## Stand age and disturbance-year functions now live in forestInputs, a package with few
## dependencies that other tools (e.g. hsaCEtool) share. LandR re-exports them under the same
## names, so `LandR::prepInputsStandAgeMap()` and the rest keep working.

#' @importFrom forestInputs disturbancesByYear lastDisturbanceYear prepInputsDisturbanceYear
#' @importFrom forestInputs prepInputsFireYear prepInputsStandAgeMap replaceAgeInFires scanfiUrlRemap
#' @export
forestInputs::disturbancesByYear

#' @export
forestInputs::lastDisturbanceYear

#' @export
forestInputs::prepInputsDisturbanceYear

#' @export
forestInputs::prepInputsFireYear

#' @export
forestInputs::prepInputsStandAgeMap

#' @export
forestInputs::replaceAgeInFires

#' @export
forestInputs::scanfiUrlRemap
