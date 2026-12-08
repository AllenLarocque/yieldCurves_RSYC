# Make the module's helpers available to unit tests (SpaDES sources R/ itself in a run).
local({
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  for (f in list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE))
    source(f, local = FALSE)
})

moduleRoot <- function() normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
moduleParent <- function() {
  root <- moduleRoot()
  stopifnot(file.exists(file.path(root, "yieldCurves_RSYC.R")))
  dirname(root)
}

# The module's species crosswalk.
moduleCrosswalk <- function() readRsycCrosswalk(file.path(moduleRoot(), "data", "speciesCrosswalk.csv"))

# RSYC's national models (data.table).
nationalModels <- function() {
  m <- data.table::as.data.table(RSYC::RSYC_models)
  m[m$scale == "national"]
}

# Real BC ecodistricts of RSYC_models (national rows), used in the tests:
#   962  Montane Cordillera / Northern Montane Cordillera / Skeena Mountains /
#        Southern Skeena Mountains (ecozone 14): Pinu_con has ecodistrict curves, Pice_mar
#        none at ecodistrict but one at ecoregion, LARI.LAR no national curve at all.
#   981  Montane Cordillera / Northern Montane Cordillera / Fraser Basin / McGregor Plateau
#        (ecozone 14): Pice_mar has ecodistrict curves.
edBC <- c(962L, 981L)
