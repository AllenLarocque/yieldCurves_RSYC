test_that("metadata: parameters and outputs", {
  md <- SpaDES.core::moduleMetadata(module = "yieldCurves_RSYC", path = moduleParent())
  p <- md$parameters
  expect_identical(p$default[p$paramName == "jurisdiction"][[1]], "BC")
  expect_identical(p$default[p$paramName == "maxCurveAge"][[1]], 300L)
  expect_identical(p$default[p$paramName == "holdAfterAge"][[1]], 150L)
  oo <- md$outputObjects
  expect_setequal(oo$objectName, c("yieldCurves", "curveFallbacks", "standClassifier", "rsycCurveProvenance"))
  expect_identical(oo$objectClass[oo$objectName == "curveFallbacks"], "function")
  pk <- unlist(md$reqdPkgs)
  expect_true("RSYC (== 0.2.0)" %in% pk)
  expect_true("ptompalski/CanadaForestAllometry@953d980d94a61789e693d28b183cdd84bfd001d6" %in% pk)
})

test_that("metadata: inputs, .useCache FALSE, version", {
  md <- SpaDES.core::moduleMetadata(module = "yieldCurves_RSYC", path = moduleParent())
  expect_setequal(md$inputObjects$objectName, c("pixelGroupMap", "species", "rsycEcodistricts"))
  p <- md$parameters
  expect_identical(p$default[p$paramName == ".useCache"][[1]], FALSE)
  expect_identical(md$version, numeric_version("0.2.1"))
  expect_identical(md$inputObjects$sourceURL[md$inputObjects$objectName == "rsycEcodistricts"],
                   rsycEcostratUrl())
})

# A simulation on the toy inputs: the fixture ecodistricts passed as rsycEcodistricts (no
# download), temporary input, output and cache paths (helper-isolation.R).
toySim <- function(objects, params = list()) {
  suppressPackageStartupMessages(library(SpaDES.core))
  simInit(times = list(start = 1, end = 1), modules = "yieldCurves_RSYC",
          params = list(yieldCurves_RSYC = params, .globals = list(verbose = FALSE)),
          paths = list(modulePath = moduleParent(), inputPath = tempfile("in_"),
                       outputPath = tempfile("out_"), cachePath = tempfile("cache_")),
          objects = objects)
}

test_that("init publishes yieldCurves, curveFallbacks, standClassifier and rsycCurveProvenance (offline)", {
  withr::local_options(list(reproducible.verbose = -1))
  r <- toyRaster(c(rep(1L, 8), rep(2L, 8)))
  sp <- data.table::data.table(speciesCode = factor(c("Pice_mar", "Pinu_con", "Popu_tre")))
  sim <- toySim(list(pixelGroupMap = r, species = sp, rsycEcodistricts = toyEcodistricts()))
  sim <- suppressMessages(SpaDES.core::spades(sim, debug = FALSE))
  ## curves: 3 ecodistricts x 3 species, ages 0..300
  yc <- sim$yieldCurves
  expect_silent(integrationSchemas::validateYieldCurves(yc))
  ids <- as.vector(outer(c("962", "981", "1000"), c("Pice_mar", "Pinu_con", "Popu_tre"),
                         function(e, s) paste0("RSYC|", e, "|", s)))
  expect_setequal(unique(yc$curveID), ids)
  expect_identical(nrow(yc), 9L * 301L)
  ## provenance, also written to outputs
  prov <- sim$rsycCurveProvenance
  expect_identical(names(prov), c("curveID", "response", "model_id", "strata_level", "step",
                                  "conversionGenus"))
  expect_setequal(unique(prov$curveID), ids)
  f <- file.path(SpaDES.core::outputPath(sim), "rsycCurveProvenance.csv")
  expect_true(file.exists(f))
  expect_equal(data.table::fread(f), prov, ignore_attr = TRUE)
  ## fallbacks: the module's crosswalk
  expect_true(is.function(sim$curveFallbacks))
  expect_identical(environment(sim$curveFallbacks), globalenv())
  expect_identical(as.character(sim$curveFallbacks("RSYC|962|Abie_las", ids)),
                   c("RSYC|962|Pice_mar", "RSYC|962|Pinu_con"))
  ## classifier: every curveID it gives is published
  expect_true(is.function(sim$standClassifier))
  expect_identical(parent.env(environment(sim$standClassifier)), globalenv())
  cd <- data.table::data.table(pixelGroup = 1:2, speciesCode = factor(c("Pice_mar", "Popu_tre")),
                               age = 40L, B = 5000L)
  res <- suppressMessages(expectMeetsClassifierContract(sim$standClassifier, toyInventory(cd, r), cd, r))
  expect_identical(res$curveID, paste0("RSYC|", toyCellIDs, "|", rep(c("Pice_mar", "Popu_tre"), each = 8)))
  expect_true(all(res$curveID %in% yc$curveID))
})

test_that("init: only the ecodistricts of the study area's cells; stops without its inputs", {
  withr::local_options(list(reproducible.verbose = -1))
  r <- toyRaster(c(rep(NA, 8), 9:16))  # the south half: 962 and 981
  sp <- data.table::data.table(speciesCode = c("Pinu_con"))
  sim <- suppressMessages(SpaDES.core::spades(
    toySim(list(pixelGroupMap = r, species = sp, rsycEcodistricts = toyEcodistricts()),
           params = list(maxCurveAge = 10L)), debug = FALSE))
  expect_setequal(unique(sim$yieldCurves$curveID), c("RSYC|962|Pinu_con", "RSYC|981|Pinu_con"))
  expect_identical(max(sim$yieldCurves$age), 10L)
  expect_error(suppressMessages(SpaDES.core::spades(
    toySim(list(species = sp, rsycEcodistricts = toyEcodistricts())), debug = FALSE)), "pixelGroupMap")
  expect_error(suppressMessages(SpaDES.core::spades(
    toySim(list(pixelGroupMap = r, rsycEcodistricts = toyEcodistricts())), debug = FALSE)), "species")
})

test_that("rsycPrepEcodistricts(): prepInputs() of the gpkg, SHA-256 checked, layer ecodistricts (offline)", {
  ## the release URL is served from the fixture by file:// (as yieldCurves_FEMIC's
  ## helper-isolation.R serves its bundle), so prepInputs() runs end to end offline
  srv <- tempfile("srv_")
  dir.create(srv)
  fixture <- file.path(srv, "RSYC_ecostrat.gpkg")
  file.copy(toyEcostratFile(), fixture)
  remap <- function(url, filename = NULL) {
    if (identical(url, rsycEcostratUrl())) return(paste0("file://", fixture))
    if (is.character(url) && length(url) == 1L && grepl("^https?://", url))
      return(paste0("http://127.0.0.1:9/blocked/", basename(url)))
    url
  }
  withr::local_options(list(reproducible.verbose = -1, reproducible.urlRemap = remap))
  dp <- tempfile("in_")
  sha <- digest::digest(file = toyEcostratFile(), algo = "sha256")
  v <- suppressMessages(suppressWarnings(rsycPrepEcodistricts(dp, sha256 = sha)))
  expect_s4_class(v, "SpatVector")
  expect_identical(sort(v$ecodistrict_id), c(962L, 981L, 1000L))
  expect_true(file.exists(file.path(dp, "RSYC_ecostrat.gpkg")))
  expect_error(suppressMessages(suppressWarnings(rsycPrepEcodistricts(dp))),
               "SHA-256.*shared copy\\s+must be replaced, by the owner")
  ## the pinned values
  expect_identical(rsycEcostratSha256(), "e425818f3c1db682f21a6eec6bebf4397761db46b08b13b8c4d3c780dc0d87a4")
  expect_identical(rsycEcostratUrl(),
                   "https://github.com/ptompalski/RSYC/releases/download/ecostrat-v2/RSYC_ecostrat.gpkg")
})
