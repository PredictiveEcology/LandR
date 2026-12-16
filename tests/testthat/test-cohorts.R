testthat::test_that("adjustAgeToLongevity works", {
  ## test that it returns expected results
  cd <- data.table(speciesCode = c("A", "A", "A", "B", "B"), age = c(10, 200, 300, 200, 100))
  traits <- data.table(speciesCode = c("A", "B"), longevity = c(200, 250))
  expect_equal(
    suppressMessages(adjustAgeToLongevity(cd, traits, 0.9)),
    data.table(speciesCode = c("A", "A", "A", "B", "B"), age = c(10, 177, 180, 200, 100))
  )
  expect_equal(
    suppressMessages(adjustAgeToLongevity(cd, traits, 0.7)),
    data.table(speciesCode = c("A", "A", "A", "B", "B"), age = c(10, 140, 140, 173, 100))
  )
  expect_equal(
    suppressMessages(adjustAgeToLongevity(cd, traits, 0.5)),
    data.table(speciesCode = c("A", "A", "A", "B", "B"), age = c(10, 100, 100, 125, 100))
  )

  ## test incorrect inputs
  expect_error(adjustAgeToLongevity(cd, traits, 1.1))
  expect_error(adjustAgeToLongevity(cd, traits, NA))
  expect_error(adjustAgeToLongevity(cd, traits, 0.1))
  expect_error(adjustAgeToLongevity(cd, traits, -0.9))
  colnames(traits) <- c("spp", "longevity")
  expect_error(adjustAgeToLongevity(cd, traits, 0.5))
})

testthat::test_that("adjustAgeToLongevity preserves the class of speciesCode", {
  ## `pixelCohortData` carries speciesCode as a FACTOR -- that is what
  ## makeAndCleanInitialCohortData() produces, via melt()'s variable column. The
  ## longevity table, though, is typically built from a character species column
  ## (e.g. `species[, .(speciesCode = species, longevity)]`). The join below is
  ## `pixelCohortData[maxAges, on = "speciesCode"]`, and data.table takes the join
  ## column from `i`, so a character `maxAges` silently replaced the factor.
  ##
  ## Downstream that matters: Biomass_core asserts speciesCode = "factor" on
  ## cohortData, so the coercion surfaced only much later, as a failed assertion.
  cdF <- data.table(speciesCode = factor(c("A", "A", "A", "B", "B")),
                    age = c(10, 200, 300, 200, 100))
  traitsChr <- data.table(speciesCode = c("A", "B"), longevity = c(200, 250))

  outF <- suppressMessages(adjustAgeToLongevity(cdF, traitsChr, 0.9))
  expect_s3_class(outF$speciesCode, "factor")
  expect_identical(levels(outF$speciesCode), levels(cdF$speciesCode))

  ## ... and a character input must stay character (no gratuitous promotion)
  cdC <- data.table(speciesCode = c("A", "A", "A", "B", "B"),
                    age = c(10, 200, 300, 200, 100))
  outC <- suppressMessages(adjustAgeToLongevity(cdC, traitsChr, 0.9))
  expect_type(outC$speciesCode, "character")

  ## the ages themselves must be unaffected by the class of the join column
  expect_equal(outF$age, outC$age)
})


## shared fixture: an unwanted blob straddling a 210 | 220 boundary, with scattered 230
cuFixture <- function(n = 30L, res = 100) {
  ras <- terra::rast(
    nrows = n, ncols = n, xmin = 0, xmax = n * res, ymin = 0, ymax = n * res,
    crs = "EPSG:3978"
  )
  xy <- terra::xyFromCell(ras, seq_len(terra::ncell(ras)))
  mid <- n * res / 2
  v <- ifelse(xy[, 1] < mid, 210L, 220L)
  set.seed(11)
  v[sample(terra::ncell(ras), max(1L, terra::ncell(ras) %/% 12))] <- 230L
  d <- sqrt((xy[, 1] - mid)^2 + (xy[, 2] - mid)^2)
  v[d < 6 * res] <- 240L
  terra::values(ras) <- v
  list(ras = ras, v = v, xy = xy, unwanted = which(v == 240L))
}

testthat::test_that("convertUnwantedLCC replaces unwanted classes from the neighbourhood", {
  fx <- cuFixture()
  aERC <- data.table(
    pixelIndex = seq_len(terra::ncell(fx$ras)), initialEcoregionCode = as.integer(fx$v)
  )

  for (m in c("nearestWeighted", "nearestRandom")) {
    set.seed(1)
    out <- suppressMessages(convertUnwantedLCC(
      classesToReplace = 240L, rstLCC = fx$ras,
      availableERC_by_Sp = data.table::copy(aERC), doAssertion = FALSE, method = m
    ))
    expect_s3_class(out, "data.table")
    expect_named(out, c("newPossLCC", "pixelIndex", "ecoregionGroup"))
    expect_setequal(out$pixelIndex, fx$unwanted) # every unwanted pixel handled
    expect_false(any(out$ecoregionGroup %in% 240L)) # no unwanted class remains
    ## `newPossLCC` is the bare class, i.e. `ecoregionGroup` without an ecoregion prefix
    expect_identical(out$newPossLCC, as.integer(out$ecoregionGroup))
  }

  ## per-ecoregion availability ("eco_lcc" codes) constrains both methods identically
  eco <- ifelse(fx$xy[, 1] < max(fx$xy[, 1]) / 2, "1", "2")
  aERC2 <- data.table(
    pixelIndex = seq_len(terra::ncell(fx$ras)),
    initialEcoregionCode = paste0(eco, "_", formatC(fx$v, width = 3, flag = "0"))
  )
  for (m in c("nearestWeighted", "nearestRandom")) {
    set.seed(1)
    outC <- suppressMessages(convertUnwantedLCC(
      240L, fx$ras, data.table::copy(aERC2), doAssertion = FALSE, method = m
    ))
    ## never invents an unavailable ecoregion-class combination
    expect_true(all(outC[!is.na(ecoregionGroup)]$ecoregionGroup %in% aERC2$initialEcoregionCode))
  }

  expect_error(convertUnwantedLCC(240L, fx$ras, data.table::copy(aERC), method = "nearest"))
  expect_error(convertUnwantedLCC(240L, fx$ras, data.table::copy(aERC), method = "spread"))
})

testthat::test_that("convertUnwantedLCC 'nearestWeighted' is deterministic and crop-stable", {
  fx <- cuFixture()
  aERC <- data.table(
    pixelIndex = seq_len(terra::ncell(fx$ras)), initialEcoregionCode = as.integer(fx$v)
  )
  cu <- function(r, a) {
    suppressMessages(convertUnwantedLCC(240L, r, data.table::copy(a), doAssertion = FALSE))
  }

  full <- cu(fx$ras, aERC)
  expect_identical(full, cu(fx$ras, aERC)) # repeated calls agree
  set.seed(1)
  once <- cu(fx$ras, aERC)
  set.seed(99)
  expect_identical(once, cu(fx$ras, aERC)) # and the RNG state is irrelevant

  ## the reason the draw is keyed on ground position rather than cell index: a grid-aligned
  ## crop must give the same answer as the full raster, so a small development subset agrees
  ## with the scaled-up run
  ext0 <- terra::ext(fx$ras)
  sub <- terra::crop(fx$ras, terra::ext(
    ext0[1] + 400, ext0[2] - 400, ext0[3] + 400, ext0[4] - 400
  ))
  aSub <- data.table(
    pixelIndex = seq_len(terra::ncell(sub)),
    initialEcoregionCode = as.integer(terra::values(sub)[, 1])
  )
  onSub <- cu(sub, aSub)

  toGround <- function(r, out) {
    g <- terra::xyFromCell(r, out$pixelIndex)
    data.table(x = g[, 1], y = g[, 2], cls = as.integer(out$ecoregionGroup))
  }
  both <- merge(toGround(fx$ras, full), toGround(sub, onSub), by = c("x", "y"))
  expect_gt(nrow(both), 0)
  expect_identical(both$cls.x, both$cls.y)
})

testthat::test_that("convertUnwantedLCC draws are weighted by local abundance", {
  ## one unwanted pixel at the centre; of its 8 neighbours exactly one is 210 (and it is the
  ## orthogonally-adjacent one, so also the strictly nearest), seven are 220. A rule that
  ## took the nearest class, or the lowest class code, would always return 210; weighting by
  ## neighbourhood abundance must return it about 1 time in 8.
  n <- 5L
  ras <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = n, ymin = 0, ymax = n, crs = "EPSG:3978")
  v <- rep(220L, terra::ncell(ras))
  v[terra::cellFromRowCol(ras, 2, 3)] <- 210L
  v[terra::cellFromRowCol(ras, 3, 3)] <- 240L
  terra::values(ras) <- v
  aERC <- data.table(pixelIndex = seq_len(terra::ncell(ras)), initialEcoregionCode = as.integer(v))

  set.seed(1)
  draws <- replicate(2000, {
    suppressMessages(convertUnwantedLCC(
      240L, ras, data.table::copy(aERC), doAssertion = FALSE, method = "nearestRandom"
    ))$ecoregionGroup
  })
  expect_setequal(unique(draws), c(210L, 220L)) # both are reachable
  ## 1/8, well away from both 0 (nearest-only) and 1/2 (uniform over classes)
  expect_gt(mean(draws == 210L), 0.08)
  expect_lt(mean(draws == 210L), 0.17)
})

testthat::test_that("convertUnwantedLCC shows no bias toward low class codes", {
  ## guards the defect that removed the former deterministic tie-break: with 230 far more
  ## abundant locally than 210, an unwanted pixel equidistant from both must usually become
  ## 230. Always taking the lowest class code would make it 210 every time.
  n <- 41L
  ras <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = n, ymin = 0, ymax = n, crs = "EPSG:3978")
  v <- rep(230L, terra::ncell(ras))
  ## a single 210 cell directly above each unwanted pixel, so 210 ties at distance 1
  unw <- terra::cellFromRowCol(ras, rep(seq(5L, n - 4L, by = 4L), each = 9L),
                               rep(seq(5L, n - 4L, by = 4L), times = 9L))
  unw <- unique(unw[!is.na(unw)])
  rc <- terra::rowColFromCell(ras, unw)
  v[terra::cellFromRowCol(ras, rc[, 1] - 1L, rc[, 2])] <- 210L
  v[unw] <- 240L
  terra::values(ras) <- v
  aERC <- data.table(pixelIndex = seq_len(terra::ncell(ras)), initialEcoregionCode = as.integer(v))

  for (m in c("nearestWeighted", "nearestRandom")) {
    set.seed(3)
    out <- suppressMessages(convertUnwantedLCC(
      240L, ras, data.table::copy(aERC), doAssertion = FALSE, method = m
    ))
    lowShare <- mean(out$ecoregionGroup == 210L)
    expect_lt(lowShare, 0.5) # nowhere near the 100% the lowest-code rule gave
  }
})

testthat::test_that("convertUnwantedLCC methods agree when only one class can be chosen", {
  ## no choice to make: both methods must return the same thing
  n <- 12L
  ras <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = n, ymin = 0, ymax = n, crs = "EPSG:3978")
  v <- rep(210L, terra::ncell(ras))
  v[terra::cellFromRowCol(ras, 6:7, 6:7)] <- 240L
  terra::values(ras) <- v
  aERC <- data.table(pixelIndex = seq_len(terra::ncell(ras)), initialEcoregionCode = as.integer(v))

  det <- suppressMessages(convertUnwantedLCC(240L, ras, data.table::copy(aERC), doAssertion = FALSE))
  set.seed(9)
  rnd <- suppressMessages(convertUnwantedLCC(
    240L, ras, data.table::copy(aERC), doAssertion = FALSE, method = "nearestRandom"
  ))
  expect_identical(det[order(pixelIndex)], rnd[order(pixelIndex)])
})

testthat::test_that("makeAndCleanInitialCohortData does not omit the age model's data from the cache key (#195)", {
  ## Source-level, deliberately. A test that calls Cache() itself proves nothing about
  ## what this function passes -- my first attempt did exactly that and passed with the
  ## bug present. The regression to prevent is `omitArgs = ".specialData"` reappearing on
  ## THIS call, so assert on this call.
  src <- paste(deparse(makeAndCleanInitialCohortData), collapse = "\n")
  ageModelCall <- regmatches(src, regexpr("outAge\\s*<-\\s*Cache\\(.*?\\)\\n", src, perl = TRUE))
  expect_false(grepl('omitArgs', src, fixed = TRUE),
               info = "the age model's fitting data must be part of its cache key")
})

testthat::test_that("age imputation fails loudly when the model lacks a needed species (#195)", {
  skip_if_not_installed("lme4")

  ## The rule: the fit may know the same number of species as the prediction needs, or
  ## more; never fewer. Fewer means the model cannot speak to a species that needs an age,
  ## and no imputation from that model is defensible -- so this must fail, not fall back.
  set.seed(1)
  n <- 240L
  fitDat <- data.table(
    speciesCode = factor(rep(c("Pice_mar", "Pinu_ban"), each = 120L)),
    initialEcoregionCode = factor(rep(c("01_NA", "02_NA"), length.out = n)),
    totalBiomass = runif(n, 10, 500), cover = runif(n, 1, 100)
  )
  fitDat[, age := 10 + 0.05 * totalBiomass + rnorm(n)]
  mod <- suppressWarnings(suppressMessages(lme4::lmer(
    age ~ totalBiomass * speciesCode + (1 | initialEcoregionCode), data = fitDat
  )))

  fitSpecies <- levels(droplevels(stats::model.frame(mod)[["speciesCode"]]))

  ## same set -> allowed; subset -> allowed (the fit knows more than it needs)
  expect_length(setdiff(c("Pice_mar", "Pinu_ban"), fitSpecies), 0L)
  expect_length(setdiff("Pice_mar", fitSpecies), 0L)

  ## a species the model never saw -> must be reported, by name
  unfitted <- setdiff(c("Pice_mar", "Pinu_con"), fitSpecies)
  expect_equal(unfitted, "Pinu_con")
  expect_error(
    predict(mod, newdata = data.table(
      speciesCode = factor("Pinu_con", levels = c("Pice_mar", "Pinu_con")),
      initialEcoregionCode = factor("01_NA"), totalBiomass = 100, cover = 50
    ), allow.new.levels = TRUE),
    "non-conformable"
  )
})

## `statsModel()` drops factor terms that have a single level in the data, and it finds them by
## name: every *data column* whose name appears anywhere in the formula string. A constant
## response-side variable therefore reaches `dropTerm()` -- `coverNum` in
## `cbind(coverPres, coverNum - coverPres) ~ ...` -- but has no row of its own in
## `terms(form)$factors`, whose only response rowname is the whole `cbind(...)` expression.
## `toDrop` came back empty and the formula update built ". ~ . -", stopping with
## "str2lang: unexpected end of input". Seen in Biomass_borealDataPrep, whose `coverNum` is
## pixels-per-ecoregionGroup and so is constant whenever one group dominates the study area.
testthat::test_that("dropTerm ignores a name that matches no term", {
  form <- stats::as.formula("cbind(coverPres, coverNum - coverPres) ~ speciesCode * ecoregionGroup")

  ## a response-side variable: nothing to drop, formula unchanged
  expect_equal(dropTerm(form, "coverNum"), form)

  ## mixed with a real term, the real one is still dropped
  expect_equal(
    dropTerm(form, c("coverNum", "ecoregionGroup")),
    stats::as.formula("cbind(coverPres, coverNum - coverPres) ~ speciesCode")
  )

  ## terms that do exist keep working
  expect_equal(dropTerm(form, "ecoregionGroup"),
               stats::as.formula("cbind(coverPres, coverNum - coverPres) ~ speciesCode"))
  expect_equal(dropTerm(form, "speciesCode"),
               stats::as.formula("cbind(coverPres, coverNum - coverPres) ~ ecoregionGroup"))
})

testthat::test_that("statsModel fits when a response-side column is constant", {
  withr::local_package("data.table")
  egs <- paste0(sprintf("%03d", 1:3), "_230")
  cds <- data.table::CJ(ecoregionGroup = factor(egs),
                        speciesCode = factor(c("Pice_mar", "Pice_gla", "Pinu_ban")))
  set.seed(1)
  cds[, coverNum := 50L]                                   ## constant: the failing case
  cds[, coverPres := pmin(coverNum, sample(0:40, .N, TRUE))]

  coverModel <- quote(glm(cbind(coverPres, coverNum - coverPres) ~ speciesCode * ecoregionGroup,
                          family = binomial))
  out <- statsModel(modelFn = coverModel, uniqueEcoregionGroups = egs,
                    sumResponse = sum(cds$coverPres, cds$coverNum), .specialData = cds)
  expect_true(is.list(out))
  expect_s3_class(out$mod, "glm")
})

testthat::test_that("statsModel() fits without MuMIn, with rsq NA and a message", {
  testthat::local_mocked_bindings(.hasMuMIn = function() FALSE)
  set.seed(1)
  d <- data.frame(x = 1:30, g = factor(rep(1:3, 10)))
  d$y <- 2 * d$x + rnorm(30)
  expect_message(out <- statsModel(modelFn = quote(glm(y ~ x)), .specialData = d),
                 "R squared not calculated.*MuMIn")
  expect_s3_class(out$mod, "glm")
  expect_identical(out$rsq, NA)
  expect_length(out$pred, 30L)
})

testthat::test_that("imputeBadAgeModelDefault() imputes on the log(age) scale", {
  ## The whole point of this model is that a prediction can never come back negative.
  ## That only holds if the response really is log(age), not age.
  expect_identical(imputeBadAgeModelDefault()[[2]][[2]], quote(log(age)))
})

## Biomass_borealDataPrep#131: makeAndCleanInitialCohortData() imputed NEGATIVE ages for
## young, high-cover, low-biomass stands (predict.merMod() on a Gaussian `age ~ ...` model
## extrapolated below 0), which pmax(0L, ...) then clamped to age == 0 while biomass/cover
## stayed positive -- a combination CBMutils::cumPoolsCreateAGB() rejects. This is exactly
## the formula Biomass_borealDataPrep used as its `imputeBadAgeModel` default before this fix.
testthat::test_that("age imputation never produces age == 0 with positive biomass/cover (#131)", {
  withr::local_package("data.table")
  withr::local_options(list(reproducible.useCache = FALSE))
  skip_if_not_installed("lme4")
  skip_if_not_installed("MuMIn")

  set.seed(42)
  ecoregions <- c("01_NA", "02_NA")

  ## "known-age" cohorts used to fit the imputation model: two species per pixel, cover
  ## split between them, age rising with log(totalBiomass) and falling with cover share.
  nFit <- 300L
  p <- runif(nFit, 0.15, 0.85) # Pice_mar's share of total cover
  totalBiomassFit <- runif(nFit, 50, 500)
  ageFit <- as.integer(pmax(5, round(
    20 + 18 * log(totalBiomassFit) - 0.4 * (p * 100) + rnorm(nFit, 0, 5)
  )))
  fit <- data.table(
    pixelIndex = seq_len(nFit),
    age = ageFit,
    logAge = log(pmax(0.3, ageFit)),
    initialEcoregionCode = factor(sample(ecoregions, nFit, replace = TRUE)),
    totalBiomass = totalBiomassFit,
    lcc = 210L,
    cover.Pice_mar = round(p * 100),
    cover.Pinu_ban = round((1 - p) * 100)
  )

  ## young stands needing imputation: high cover, very low biomass, age unknown (NA)
  nYoung <- 80L
  pY <- runif(nYoung, 0.15, 0.85)
  young <- data.table(
    pixelIndex = seq(nFit + 1L, nFit + nYoung),
    age = NA_integer_,
    logAge = NA_real_,
    initialEcoregionCode = factor(sample(ecoregions, nYoung, replace = TRUE)),
    totalBiomass = runif(nYoung, 0.1, 2),
    lcc = 210L,
    cover.Pice_mar = round(pY * 100),
    cover.Pinu_ban = round((1 - pY) * 100)
  )

  allDat <- rbind(fit, young)
  sppCols <- c("cover.Pice_mar", "cover.Pinu_ban")

  ## the pre-fix Biomass_borealDataPrep default: Gaussian on raw age
  oldAgeModel <- quote(lme4::lmer(
    age ~ log(totalBiomass) * cover * speciesCode + (log(totalBiomass) | initialEcoregionCode)
  ))

  outOld <- suppressWarnings(suppressMessages(makeAndCleanInitialCohortData(
    inputDataTable = data.table::copy(allDat),
    sppColumns = sppCols,
    imputeBadAgeModel = oldAgeModel,
    minCoverThreshold = 5,
    doAssertion = TRUE,
    doSubset = FALSE
  )))
  badOld <- outOld[pixelIndex > nFit & age == 0L & (totalBiomass > 0 | cover > 0)]
  ## documents the defect: the old formula really does clamp some imputed ages to 0
  expect_gt(nrow(badOld), 0L)

  outNew <- suppressWarnings(suppressMessages(makeAndCleanInitialCohortData(
    inputDataTable = data.table::copy(allDat),
    sppColumns = sppCols,
    imputeBadAgeModel = imputeBadAgeModelDefault(),
    minCoverThreshold = 5,
    doAssertion = TRUE,
    doSubset = FALSE
  )))
  badNew <- outNew[pixelIndex > nFit & age == 0L & (totalBiomass > 0 | cover > 0)]
  expect_equal(nrow(badNew), 0L)
  expect_true(all(outNew[pixelIndex > nFit]$age >= 1L))
})

testthat::test_that("modelFormulaVars() reads variables from the model's formula", {
  expect_identical(
    modelFormulaVars(imputeBadAgeModelDefault()),
    c("age", "totalBiomass", "cover", "speciesCode", "initialEcoregionCode")
  )
  ## a named formula argument, and a response that is not transformed
  expect_identical(
    modelFormulaVars(quote(lme4::lmer(formula = age ~ B + (1 | g), REML = FALSE))),
    c("age", "B", "g")
  )
  ## only variables present in the data
  expect_identical(
    modelFormulaVars(imputeBadAgeModelDefault(), cols = c("age", "cover", "other")),
    c("age", "cover")
  )
  expect_error(modelFormulaVars(quote(lme4::lmer(data = x))), "could not find a formula")
})

testthat::test_that("age-model fitting drops rows with a zero in any model variable, with a message", {
  withr::local_package("data.table")
  withr::local_options(list(reproducible.useCache = FALSE))
  skip_if_not_installed("lme4")
  skip_if_not_installed("MuMIn")

  set.seed(7)
  ecoregions <- c("01_NA", "02_NA")
  nFit <- 200L
  p <- runif(nFit, 0.15, 0.85)
  totalBiomassFit <- runif(nFit, 50, 500)
  ageFit <- as.integer(pmax(5, round(20 + 18 * log(totalBiomassFit) + rnorm(nFit, 0, 5))))
  ageFit[1:10] <- 0L # known-age stands with age 0: log(age) cannot take them
  fit <- data.table(
    pixelIndex = seq_len(nFit),
    age = ageFit,
    logAge = log(pmax(0.3, ageFit)),
    initialEcoregionCode = factor(sample(ecoregions, nFit, replace = TRUE)),
    totalBiomass = totalBiomassFit,
    lcc = 210L,
    cover.Pice_mar = round(p * 100),
    cover.Pinu_ban = round((1 - p) * 100)
  )
  nMiss <- 40L
  pM <- runif(nMiss, 0.15, 0.85)
  miss <- data.table(
    pixelIndex = seq(nFit + 1L, nFit + nMiss),
    age = NA_integer_,
    logAge = NA_real_,
    initialEcoregionCode = factor(sample(ecoregions, nMiss, replace = TRUE)),
    totalBiomass = runif(nMiss, 50, 500),
    lcc = 210L,
    cover.Pice_mar = round(pM * 100),
    cover.Pinu_ban = round((1 - pM) * 100)
  )

  msgs <- character()
  warns <- character()
  out <- withCallingHandlers(
    makeAndCleanInitialCohortData(
      inputDataTable = rbind(fit, miss),
      sppColumns = c("cover.Pice_mar", "cover.Pinu_ban"),
      imputeBadAgeModel = imputeBadAgeModelDefault(),
      minCoverThreshold = 5,
      doAssertion = TRUE,
      doSubset = FALSE
    ),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  expect_true(any(grepl("dropping rows with 0 in a model variable", msgs)))
  expect_false(any(grepl("being removed", warns)))
  imputed <- out[pixelIndex > nFit]$age
  expect_true(all(is.finite(imputed)))
  expect_true(all(imputed >= 1L))
})

## the expression `.initiateNewCohorts()` used before it was replaced by a join
oldAdjustNewERG <- function(cohortData) {
  cohortData[,
    ecoregionGroup := unique(.SD[new == FALSE, ecoregionGroup]),
    by = "pixelGroup",
    .SDcols = c("new", "ecoregionGroup")
  ]
}

testthat::test_that(".adjustNewCohortsERG matches the per-pixelGroup expression it replaced", {
  lev <- c("eco1", "eco2", "eco3", "eco4")
  ## pg 1: old + new, new differs; pg 2: only new; pg 3: only old (2 rows);
  ## pg 4: old + new, new differs, several rows; pg 5: old + new that already agree
  cd <- data.table(
    pixelGroup = c(1L, 1L, 2L, 3L, 3L, 4L, 4L, 4L, 5L, 5L),
    ecoregionGroup = factor(c("eco1", "eco2", "eco3", "eco4", "eco4", "eco1", "eco1", "eco3",
                              "eco2", "eco2"), levels = lev),
    speciesCode = factor(c("A", "B", "A", "A", "B", "A", "B", "C", "A", "B")),
    B = 1:10,
    new = c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, TRUE)
  )
  setkey(cd, pixelGroup)
  expected <- copy(cd)
  oldAdjustNewERG(expected)
  got <- copy(cd)
  LandR:::.adjustNewCohortsERG(got)

  expect_identical(got, expected)
  expect_identical(levels(got$ecoregionGroup), lev)
  expect_identical(data.table::key(got), "pixelGroup")
  expect_identical(names(got), names(cd))
  expect_identical(
    as.character(got$ecoregionGroup),
    c("eco1", "eco1", "eco3", "eco4", "eco4", "eco1", "eco1", "eco1", "eco2", "eco2")
  )
  expect_null(data.table::indices(got)) ## no auto-index left on `new`
})

testthat::test_that(".adjustNewCohortsERG stops when existing cohorts of a pixelGroup disagree", {
  cd <- data.table(
    pixelGroup = c(1L, 1L, 1L, 2L, 2L, 3L),
    ecoregionGroup = factor(c("eco1", "eco2", "eco1", "eco1", "eco1", "eco2")),
    new = c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE)
  )
  expect_error(LandR:::.adjustNewCohortsERG(cd), "1 pixelGroup")
  cd2 <- data.table(
    pixelGroup = c(1L, 1L, 2L, 2L),
    ecoregionGroup = factor(c("eco1", "eco2", "eco1", "eco2")),
    new = FALSE
  )
  expect_error(LandR:::.adjustNewCohortsERG(cd2), "2 pixelGroups")
})

testthat::test_that(".ageDonorPairs borrows from the nearest group with the same land cover, else any", {
  withr::local_package("data.table")
  ## one row of 10 cells; the target group A_240 is cell 5
  ras <- terra::rast(nrows = 1, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 1)
  cd <- data.table(
    pixelIndex = c(5L, 5L, 5L, 5L, 5L, 5L, 6L, 9L, 2L, 6L, 10L, 4L, 8L),
    initialEcoregionCode = factor(c("A_240", "A_240", "A_240", "A_240", "A_240", "A_240",
                                    "B_210", "C_240", "D_240", "B_210", "E_220", "F_240", "G_240")),
    speciesCode = factor(c("S", "T", "U", "U", "V", "W", "S", "S", "S", "T", "T", "W", "W")),
    age = c(NA, NA, NA, 50L, NA, NA, 40L, 40L, 40L, 40L, 40L, 40L, 40L),
    totalBiomass = 100,
    cover = c(100, 100, 50, 50, 100, 100, 50, 50, 50, 50, 50, 0, 50)
  )
  need <- unique(cd[is.na(age), .(initialEcoregionCode, speciesCode)])
  vars <- c("age", "totalBiomass", "cover")
  key <- function(d) sort(paste(d$speciesCode, d$initialEcoregionCode))

  out <- suppressWarnings(LandR:::.ageDonorPairs(need, cd, vars, ras))
  ## S: same land cover (C_240, D_240) beats the nearer B_210; D_240 is nearer than C_240.
  ## T: no 240 group has it, so the nearest of any land cover. U: has its own known ages.
  ## V: no known age anywhere. W: F_240's only row has cover 0, so G_240.
  expect_identical(key(out), c("S D_240", "T B_210", "W G_240"))
  expect_warning(LandR:::.ageDonorPairs(need, cd, vars, ras), "borrowing known ages")

  ## 240 is recent burn: T would otherwise borrow from B_210. It has no known age in any 240 group,
  ## so it takes the other species' known ages of the nearest 240 group that has any (A_240 has U's
  ## row, so A_240 itself), relabelled as T.
  out240 <- suppressWarnings(LandR:::.ageDonorPairs(need, cd, vars, ras, sameLandCoverOnly = "240"))
  expect_identical(key(out240), c("S D_240", "W G_240"))
  oth <- attr(out240, "otherSpecies")
  expect_identical(as.character(unique(oth$speciesCode)), "T")
  expect_identical(as.character(unique(oth$initialEcoregionCode)), "A_240")
  expect_identical(oth$age, 50L)

  outNoRas <- suppressWarnings(LandR:::.ageDonorPairs(need, cd, vars))
  expect_identical(key(outNoRas), c("S C_240", "S D_240", "T B_210", "T E_220", "W G_240"))

  expect_identical(NROW(LandR:::.ageDonorPairs(need[speciesCode %in% c("U", "V")], cd, vars, ras)), 0L)
})

## ELF 4.2.1, 2000: one Abie_las cohort without an age, alone in its ecoregion group (38_240), while
## Abie_las had known ages only in other groups. 240 is recent burn, so it borrows from a 240 group
## (39_240), not from the nearer 38_210. The species never entered the age model and
## makeAndCleanInitialCohortData() stopped with "no coefficient for species 'Abie_las'".
testthat::test_that("makeAndCleanInitialCohortData imputes a species with known ages only in another group", {
  withr::local_package("data.table")
  withr::local_options(list(reproducible.useCache = FALSE))
  skip_if_not_installed("lme4")
  skip_if_not_installed("MuMIn")

  set.seed(11)
  n <- 240L
  nOther <- 10L # other species' cohorts without ages, which do have known ages in their groups
  ras <- terra::rast(nrows = 1, ncols = n + 1L + nOther, xmin = 0, xmax = n + 1 + nOther, ymin = 0, ymax = 1)
  eco <- rep(c("38_210", "38_240", "39_220", "39_240"), length.out = n)
  p <- runif(n, 0.15, 0.85)
  totalBiomass <- runif(n, 50, 500)
  age <- as.integer(round(20 + 18 * log(totalBiomass) + rnorm(n, 0, 5)))
  abie <- ifelse(eco %in% c("38_210", "39_240"), round(p * 50), 0)
  dt <- data.table(
    pixelIndex = seq_len(n),
    age = age,
    logAge = log(age),
    initialEcoregionCode = factor(eco),
    totalBiomass = totalBiomass,
    lcc = 210L,
    cover.Abie_las = abie,
    cover.Pice_mar = round(p * 100) - abie,
    cover.Pinu_ban = round((1 - p) * 100)
  )
  bad <- data.table(
    pixelIndex = n + 1L, age = NA_integer_, logAge = NA_real_,
    initialEcoregionCode = factor("38_240"), totalBiomass = 200, lcc = 210L,
    cover.Abie_las = 100, cover.Pice_mar = 0, cover.Pinu_ban = 0
  )
  pO <- runif(nOther, 0.15, 0.85)
  other <- data.table(
    pixelIndex = n + 1L + seq_len(nOther), age = NA_integer_, logAge = NA_real_,
    initialEcoregionCode = factor(rep(c("38_240", "39_220"), length.out = nOther)),
    totalBiomass = runif(nOther, 50, 500), lcc = 210L,
    cover.Abie_las = 0, cover.Pice_mar = round(pO * 100), cover.Pinu_ban = round((1 - pO) * 100)
  )

  warns <- character()
  out <- withCallingHandlers(
    suppressMessages(makeAndCleanInitialCohortData(
      inputDataTable = rbind(dt, bad, other),
      sppColumns = c("cover.Abie_las", "cover.Pice_mar", "cover.Pinu_ban"),
      imputeBadAgeModel = imputeBadAgeModelDefault(),
      minCoverThreshold = 5,
      doAssertion = TRUE,
      doSubset = FALSE,
      rasterToMatch = ras
    )),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("Abie_las in 38_240\n  from: Abie_las in 39_240", warns, fixed = TRUE)))
  imputed <- out[pixelIndex == n + 1L & speciesCode == "Abie_las"]$age
  expect_length(imputed, 1L)
  expect_true(is.finite(imputed) && imputed >= 1L)
  expect_true(all(is.finite(out[pixelIndex > n]$age)))
})

testthat::test_that("makeAndCleanInitialCohortData leaves ages NA, with a warning, for a species with no known age anywhere", {
  withr::local_package("data.table")
  withr::local_options(list(reproducible.useCache = FALSE))
  skip_if_not_installed("lme4")
  skip_if_not_installed("MuMIn")

  set.seed(12)
  n <- 120L
  p <- runif(n, 0.15, 0.85)
  totalBiomass <- runif(n, 50, 500)
  age <- as.integer(round(20 + 18 * log(totalBiomass) + rnorm(n, 0, 5)))
  dt <- data.table(
    pixelIndex = seq_len(n), age = age, logAge = log(age),
    initialEcoregionCode = factor(rep(c("38_210", "38_240"), length.out = n)),
    totalBiomass = totalBiomass, lcc = 210L,
    cover.Abie_las = 0, cover.Pice_mar = round(p * 100), cover.Pinu_ban = round((1 - p) * 100)
  )
  bad <- data.table(
    pixelIndex = n + 1L, age = NA_integer_, logAge = NA_real_,
    initialEcoregionCode = factor("38_240"), totalBiomass = 200, lcc = 210L,
    cover.Abie_las = 100, cover.Pice_mar = 0, cover.Pinu_ban = 0
  )
  pO <- runif(10, 0.15, 0.85)
  other <- data.table(
    pixelIndex = n + 1L + seq_along(pO), age = NA_integer_, logAge = NA_real_,
    initialEcoregionCode = factor(rep(c("38_210", "38_240"), length.out = 10)),
    totalBiomass = runif(10, 50, 500), lcc = 210L,
    cover.Abie_las = 0, cover.Pice_mar = round(pO * 100), cover.Pinu_ban = round((1 - pO) * 100)
  )
  warns <- character()
  out <- withCallingHandlers(
    suppressMessages(makeAndCleanInitialCohortData(
      inputDataTable = rbind(dt, bad, other),
      sppColumns = c("cover.Abie_las", "cover.Pice_mar", "cover.Pinu_ban"),
      imputeBadAgeModel = imputeBadAgeModelDefault(),
      minCoverThreshold = 5, doAssertion = FALSE, doSubset = FALSE
    )),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("missing ages stay NA", warns, fixed = TRUE)))
  expect_true(is.na(out[pixelIndex == n + 1L & speciesCode == "Abie_las"]$age))
})

test_that("updateCohortDataPostHarvest() creates a missing B (0), as documented", {
  spp <- c("Pice_mar", "Pinu_ban")
  ecos <- factor(c("1_11", "1_12"))
  pgm <- terra::rast(nrows = 4, ncols = 4, vals = 1, crs = "EPSG:5070",
                     xmin = 0, xmax = 4000, ymin = 0, ymax = 4000)
  pgm[] <- c(rep(1L, 8), rep(2L, 8))
  cd <- data.table::data.table(pixelGroup = rep(1:2, each = 2),
                               ecoregionGroup = factor(rep(c("1_11", "1_12"), each = 2), levels = levels(ecos)),
                               speciesCode = factor(rep(spp, 2)), age = 50L, B = 100L,
                               mortality = 0L, aNPPAct = 0L)
  se <- data.table::CJ(year = 0, speciesCode = factor(spp), ecoregionGroup = ecos)
  se[, `:=`(maxB = 1000L, maxANPP = 100L)]
  ## no B, no age: only pixelIndex, speciesCode, ecoregionGroup
  newP <- data.table::data.table(pixelIndex = c(1L, 2L, 5L),
                                 speciesCode = factor(c("Pice_mar", "Pinu_ban", "Pice_mar"), levels = spp),
                                 ecoregionGroup = factor("1_11", levels = levels(ecos)))
  prov <- unique(newP[, .(ecoregionGroup, speciesCode)])
  prov[, Provenance := ecoregionGroup]
  out <- suppressMessages(updateCohortDataPostHarvest(
    newP, cd, pgm, currentTime = 1990, speciesEcoregion = se,
    treedHarvestPixelTable = data.table::data.table(pixelIndex = c(1L, 2L, 5L)),
    provenanceTable = prov, trackPlanting = TRUE, verbose = 0
  ))
  planted <- out$cohortData[planted %in% TRUE]
  expect_identical(NROW(planted), 2L)
  expect_true(all(planted$age == 2) && all(planted$B == 10))
  expect_identical(as.vector(terra::values(out$pixelGroupMap))[c(1, 5)][1],
                   as.vector(terra::values(out$pixelGroupMap))[5])
})
