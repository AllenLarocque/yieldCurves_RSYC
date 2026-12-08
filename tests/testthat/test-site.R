test_that("site layer: each cell takes its ecodistrict; cells in none take the most common, counted", {
  r <- toyRaster()
  expect_message(s <- rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE),
                 "2 cell\\(s\\) of pixelGroupMap lie in no RSYC ecodistrict.*962")
  expect_type(s, "integer")
  expect_identical(as.vector(s), toyCellIDs)
  expect_identical(attr(s, "default"), 962L)
  expect_identical(rsycSiteIDs(s, r), c(962L, 981L, 1000L))
})

test_that("site layer: cells without data (NA pixel group) are not filled or counted", {
  r <- toyRaster(c(1:3, NA, 5:16))  # cell 4 (no polygon) is not in the study area
  expect_message(s <- rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE),
                 "1 cell\\(s\\) of pixelGroupMap lie in no RSYC ecodistrict")
  expect_identical(s[4L], 962L)  # without data: the default, not counted
  expect_identical(s[8L], 962L)
  expect_false(anyNA(s))
  ## a study area entirely in polygons: no message, and only its ecodistricts are listed
  r2 <- toyRaster(c(rep(NA, 8), 9:16))
  expect_silent(s2 <- rsycSiteLayer(r2, toyEcodistricts(), useCache = FALSE))
  expect_identical(rsycSiteIDs(s2, r2), c(962L, 981L))
  ## the north half (no data) takes the default, 962, even in 1000 (cells 3, 7)
  expect_identical(as.vector(s2[1:8]), rep(962L, 8))
  expect_identical(attr(s2, "grid"), rsycGrid(r2))
})

test_that("site layer: a cell takes the ecodistrict with the largest overlap, not the one at its centre", {
  ## one 100 m cell: 981 is a strip from x = 25 to 65 through the centre (40 %), 962 the rest (60 %)
  r <- terra::rast(nrows = 1, ncols = 1, xmin = 0, xmax = 100, ymin = 0, ymax = 100,
                   crs = "EPSG:3978", vals = 1L)
  a <- "MULTIPOLYGON (((0 0, 25 0, 25 100, 0 100, 0 0)), ((65 0, 100 0, 100 100, 65 100, 65 0)))"
  b <- "POLYGON ((25 0, 65 0, 65 100, 25 100, 25 0))"
  v <- terra::vect(c(a, b), crs = "EPSG:3978")
  v$ecodistrict_id <- c(962L, 981L)
  expect_identical(as.vector(rsycSiteLayer(r, v, useCache = FALSE)), 962L)
  ## the cell centre alone would give 981
  expect_identical(terra::extract(v, terra::vect(cbind(50, 50), crs = "EPSG:3978"))$ecodistrict_id, 981L)
  ## a polygon covering only part of the cell (not its centre) still gives it its ecodistrict
  part <- terra::vect("POLYGON ((0 0, 30 0, 30 100, 0 100, 0 0))", crs = "EPSG:3978")
  part$ecodistrict_id <- 1000L
  expect_identical(as.vector(rsycSiteLayer(r, part, useCache = FALSE)), 1000L)
})

test_that("site layer: polygons in another CRS or as sf; national polygons outside the area are dropped", {
  r <- toyRaster()
  v <- terra::project(toyEcodistricts(), "EPSG:3005")
  s <- suppressMessages(rsycSiteLayer(r, v, useCache = FALSE))
  expect_identical(as.vector(s), toyCellIDs)
  s2 <- suppressMessages(rsycSiteLayer(r, sf::st_as_sf(toyEcodistricts()), useCache = FALSE))
  expect_identical(as.vector(s2), toyCellIDs)
  far <- terra::vect("POLYGON ((0 0, 100 0, 100 100, 0 100, 0 0))", crs = "EPSG:3978")
  far$ecodistrict_id <- 191L
  v3 <- rbind(toyEcodistricts()[, "ecodistrict_id"], far)
  expect_identical(as.vector(suppressMessages(rsycSiteLayer(r, v3, useCache = FALSE))), toyCellIDs)
})

test_that("site layer: stops without the ID column or when no cell is in any ecodistrict", {
  v <- toyEcodistricts()
  v$ecodistrict_id <- NULL
  expect_error(rsycSiteLayer(toyRaster(), v, useCache = FALSE), "ecodistrict_id")
  v2 <- toyEcodistricts()
  v2$ecodistrict_id <- c(962.5, 981, 1000)
  expect_error(rsycSiteLayer(toyRaster(), v2, useCache = FALSE), "non-whole-number ecodistrict_id")
  v2$ecodistrict_id <- c(962 + 2^-43, 981, 1000)  # as.character() would print "962"
  expect_error(rsycSiteLayer(toyRaster(), v2, useCache = FALSE), "non-whole-number ecodistrict_id")
  v2$ecodistrict_id <- c("962", "981", "1000")  # text IDs are parsed
  expect_identical(as.vector(suppressMessages(rsycSiteLayer(toyRaster(), v2, useCache = FALSE))), toyCellIDs)
  v3 <- toyEcodistricts()
  v3$ecodistrict_id <- c(962L, 981L, 962L)
  expect_error(rsycSiteLayer(toyRaster(), v3, useCache = FALSE), "more than one row.*962")
  far <- terra::vect("POLYGON ((0 0, 100 0, 100 100, 0 100, 0 0))", crs = "EPSG:3978")
  far$ecodistrict_id <- 191L
  expect_error(rsycSiteLayer(toyRaster(), far, useCache = FALSE), "no cell of pixelGroupMap")
  expect_error(rsycSiteLayer(matrix(1), toyEcodistricts()), "SpatRaster")
})

test_that("site layer: the rasterisation is cached on the raster geometry and the polygons", {
  withr::local_options(list(reproducible.verbose = -1))
  cp <- tempfile("cache_")
  s1 <- suppressMessages(rsycSiteLayer(toyRaster(), toyEcodistricts(), cachePath = cp))
  expect_identical(nrow(reproducible::showCache(cp, verbose = -1)) > 0L, TRUE)
  n1 <- length(unique(reproducible::showCache(cp, verbose = -1)$cacheId))
  ## same geometry, other pixel-group values: the same cache entry
  s2 <- suppressMessages(rsycSiteLayer(toyRaster(16:1), toyEcodistricts(), cachePath = cp))
  expect_identical(length(unique(reproducible::showCache(cp, verbose = -1)$cacheId)), n1)
  expect_identical(s1, s2)
  expect_identical(s1, suppressMessages(rsycSiteLayer(toyRaster(), toyEcodistricts(), useCache = FALSE)))
  ## another code version (cacheExtra): a new cache entry
  suppressMessages(rsycSiteLayer(toyRaster(), toyEcodistricts(), cachePath = cp, cacheExtra = "v2"))
  expect_identical(length(unique(reproducible::showCache(cp, verbose = -1)$cacheId)), n1 + 1L)
})
