# Toy spatial inputs and the standClassifier contract for the site-layer, classifier and
# module tests (as yieldCurves_FEMIC's tests/testthat/helper-femic.R; code is not shared
# across repositories).

# The toy ecodistrict polygons (fixtures/ecostrat_toy.gpkg, built by
# fixtures/make-ecostrat.R): layer "ecodistricts", column ecodistrict_id, EPSG:3978;
# 962 west half, 981 south-east quarter, 1000 the third column's two northern cells, and
# cells 4 and 8 (column 4, rows 1-2) in no polygon.
toyEcostratFile <- function() normalizePath(testthat::test_path("fixtures", "ecostrat_toy.gpkg"), mustWork = TRUE)
toyEcodistricts <- function() terra::vect(toyEcostratFile(), layer = "ecodistricts")

# A 4 x 4 raster over the fixture's square, 100 m cells, in the fixture's CRS.
toyRaster <- function(vals = 1:16, crs = "EPSG:3978") {
  terra::rast(nrows = 4, ncols = 4, xmin = 1e6, xmax = 1e6 + 400, ymin = 1e6, ymax = 1e6 + 400,
              crs = crs, vals = vals, names = "pixelGroup")
}

# The ecodistrict of each toy cell (by cell number, row by row from the north-west) when
# every cell is in the study area: cells 4 and 8 (no polygon) take the most common, 962.
toyCellIDs <- c(962L, 962L, 1000L, 962L,
                962L, 962L, 1000L, 962L,
                962L, 962L, 981L, 981L,
                962L, 962L, 981L, 981L)

# The standClassifier contract checks of standInventory_LandR's applyStandClassifier()
# (standInventory_LandR #11), restated here as yieldCurves_FEMIC's helper-femic.R does: the
# result is a valid stand inventory with the same rows, order and other columns, character
# stratum and curveID, and a non-blank curveID on every pixel with age and leadingSpecies; the
# classifier leaves cohortData and pixelGroupMap unchanged.
expectMeetsClassifierContract <- function(classifier, inv, cohortData, pixelGroupMap) {
  cdBefore <- data.table::copy(cohortData)
  pgBefore <- terra::values(pixelGroupMap, mat = FALSE)
  res <- classifier(data.table::copy(inv), cohortData, pixelGroupMap)
  testthat::expect_true(data.table::is.data.table(res))
  testthat::expect_silent(integrationSchemas::validateStandInventory(res))
  testthat::expect_identical(res$pixelIndex, inv$pixelIndex)
  testthat::expect_type(res$stratum, "character")
  testthat::expect_type(res$curveID, "character")
  others <- setdiff(names(integrationSchemas::standInventoryColumns()), c("stratum", "curveID"))
  for (nm in others) testthat::expect_identical(res[[nm]], inv[[nm]], info = nm)
  plannable <- !is.na(res$age) & !is.na(res$leadingSpecies)
  testthat::expect_false(any(plannable & (is.na(res$curveID) | !nzchar(trimws(res$curveID)))))
  testthat::expect_identical(cohortData, cdBefore)
  testthat::expect_identical(terra::values(pixelGroupMap, mat = FALSE), pgBefore)
  invisible(res)
}

# A stand inventory for the pixels of `pixelGroupMap` whose group is in cohortData, as
# standInventory_LandR builds it (standID = pixel group; leading species by summed B, ties to
# the first code in C-locale order; B-weighted age). Copied from yieldCurves_FEMIC's helper.
toyInventory <- function(cohortData, pixelGroupMap, year = 1L) {
  cd <- data.table::as.data.table(cohortData)[, list(pixelGroup, speciesCode = as.character(speciesCode), age, B = as.numeric(B))]
  sp <- cd[, list(B = sum(B)), by = list(pixelGroup, speciesCode)]
  data.table::setorderv(sp, c("pixelGroup", "B", "speciesCode"), c(1L, -1L, 1L))
  lead <- sp[, list(leadingSpecies = speciesCode[1L]), by = pixelGroup]
  grp <- cd[, list(totB = sum(B), wAge = sum(B * age)), by = pixelGroup][lead, on = "pixelGroup"]
  grp[, age := ifelse(totB > 0, wAge / totB, NA_real_)]
  grp[totB <= 0, leadingSpecies := NA_character_]
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  pix <- data.table::data.table(pixelIndex = seq_along(pg), pixelGroup = as.integer(pg))[!is.na(pixelGroup)]
  out <- grp[pix, on = "pixelGroup", nomatch = NULL][, list(
    pixelIndex = as.integer(pixelIndex), standID = as.integer(pixelGroup), year = as.integer(year),
    age = as.numeric(age), leadingSpecies = as.character(leadingSpecies))]
  out[, yearsSinceDisturbance := NA_integer_]
  out <- data.table::rbindlist(list(integrationSchemas::newStandInventory(), out), use.names = TRUE, fill = TRUE)
  data.table::setorderv(out, "pixelIndex")
  integrationSchemas::validateStandInventory(out, pixelGroupMap)
}
