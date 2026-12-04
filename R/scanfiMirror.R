## The SCANFI mirror (scanfiUrlRemap() and its manifest) lives in forestInputs and is re-exported
## from R/forestInputs.R. LandR's SCANFI readers apply it with the same switch as forestInputs:
## `forestInputs.scanfiMirror`, else `LandR.scanfiMirror`, else TRUE.

## The manifest of SCANFI v2 files on the mirror (NULL if it is not installed).
.scanfiManifest <- function() {
  f <- system.file("extdata", "arbutus_manifest_SCANFI_v2.csv", package = "forestInputs")
  if (!nzchar(f)) {
    return(NULL)
  }
  utils::read.csv(f, stringsAsFactors = FALSE)
}

## Evaluate `expr` with the effective SCANFI remap as `reproducible.urlRemap`, for the duration of
## the call only: LandR never sets the option globally, and a remap of the user's always wins.
.withScanfiRemap <- function(expr) {
  if (is.null(getOption("reproducible.urlRemap")) && .scanfiMirrorOn()) {
    remap <- scanfiUrlRemap()
    if (!is.null(remap)) {
      old <- options(reproducible.urlRemap = remap)
      on.exit(options(old), add = TRUE)
    }
  }
  expr
}

## Will the default remap send these SCANFI V2 `url`s (Drive ids or folders) to the mirror?
.remapsToMirror <- function(url, dataVersion) {
  if (!identical(dataVersion, "V2") || !is.null(getOption("reproducible.urlRemap")) ||
      !.scanfiMirrorOn() || !length(url)) {
    return(FALSE)
  }
  known <- c(.scanfiManifest()$id, names(attr(scanfiUrlRemap(), "byDir")))
  all(sub(".*/", "", as.character(url)) %in% known |
        startsWith(as.character(url), "https://object-arbutus."))
}

## Is the SCANFI mirror switched on? The same rule as forestInputs, so one option covers both packages.
.scanfiMirrorOn <- function() {
  isTRUE(getOption("forestInputs.scanfiMirror", getOption("LandR.scanfiMirror", TRUE)))
}
