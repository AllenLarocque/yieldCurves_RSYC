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
  expect_identical(s[4L], 962L)  # without data, in no polygon: the default, not counted
  expect_identical(s[8L], 962L)
  expect_false(anyNA(s))
  ## a study area entirely in polygons: no message, and only its ecodistricts are listed
  r2 <- toyRaster(c(rep(NA, 8), 9:16))
  expect_silent(s2 <- rsycSiteLayer(r2, toyEcodistricts(), useCache = FALSE))
  expect_identical(rsycSiteIDs(s2, r2), c(962L, 981L))
  ## the north half (no data): cells in 962 (which has data cells) keep it; cells in 1000 (no
  ## data cell, so no curves; cells 3, 7) and in no polygon (4, 8) take the default, 962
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

test_that("site layer: a cell without data keeps its ecodistrict when that ecodistrict has data cells (final review, Codex)", {
  ## cell 11 (981) has no data, but 981 has data cells (12, 15, 16): it keeps 981, not the default 962
  r <- toyRaster(c(1:10, NA, 12:16))
  s <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  expect_identical(attr(s, "default"), 962L)
  expect_identical(s[11L], 981L)
  expect_identical(rsycSiteIDs(s, r), c(962L, 981L, 1000L))
  ## no data in 1000 at all (cells 3, 7 NA): they take the default
  r2 <- toyRaster(c(1:2, NA, 4:6, NA, 8:16))
  s2 <- suppressMessages(rsycSiteLayer(r2, toyEcodistricts(), useCache = FALSE))
  expect_identical(as.vector(s2[c(3L, 7L)]), c(962L, 962L))
  expect_identical(rsycSiteIDs(s2, r2), c(962L, 981L))
  expect_true(all(s2 %in% rsycSiteIDs(s2, r2)))  # every cell has an ecodistrict with curves
})

test_that("site layer: equal overlap goes to the smaller ecodistrict_id, whichever side it holds (final review, Codex)", {
  ## one 100 m cell, 4 x 4 sub-cells (fact = 4), split at x = 50: 8 sub-cells each
  r <- terra::rast(nrows = 1, ncols = 1, xmin = 0, xmax = 100, ymin = 0, ymax = 100,
                   crs = "EPSG:3978", vals = 1L)
  left <- "POLYGON ((0 0, 50 0, 50 100, 0 100, 0 0))"
  right <- "POLYGON ((50 0, 100 0, 100 100, 50 100, 50 0))"
  for (ids in list(c(3L, 2L), c(2L, 3L))) {
    v <- terra::vect(c(left, right), crs = "EPSG:3978")
    v$ecodistrict_id <- ids
    expect_identical(as.vector(rsycSiteLayer(r, v, fact = 4L, useCache = FALSE)), 2L,
                     info = paste("left", ids[1], "right", ids[2]))
  }
  ## a tie in rows too (top half against bottom half)
  top <- "POLYGON ((0 50, 100 50, 100 100, 0 100, 0 50))"
  bottom <- "POLYGON ((0 0, 100 0, 100 50, 0 50, 0 0))"
  v <- terra::vect(c(top, bottom), crs = "EPSG:3978")
  v$ecodistrict_id <- c(7L, 5L)
  expect_identical(as.vector(rsycSiteLayer(r, v, fact = 4L, useCache = FALSE)), 5L)
  ## not a tie: with fact = 5, a split down the cell's middle passes through a column of sub-cell
  ## centres, which terra::rasterize() gives to one side (15 sub-cells against 10); that side wins
  for (ids in list(c(3L, 2L), c(2L, 3L))) {
    v <- terra::vect(c(left, right), crs = "EPSG:3978")
    v$ecodistrict_id <- ids
    fine <- terra::rasterize(v, terra::disagg(r, fact = 5L), field = "ecodistrict_id")
    more <- as.integer(names(which.max(table(terra::values(fine, mat = FALSE)))))
    expect_identical(as.vector(rsycSiteLayer(r, v, useCache = FALSE)), more)
  }
  ## a larger share still wins over a smaller ID (12 of 16 sub-cells against 4)
  v <- terra::vect(c("POLYGON ((0 0, 75 0, 75 100, 0 100, 0 0))",
                     "POLYGON ((75 0, 100 0, 100 100, 75 100, 75 0))"), crs = "EPSG:3978")
  v$ecodistrict_id <- c(9L, 4L)
  expect_identical(as.vector(rsycSiteLayer(r, v, fact = 4L, useCache = FALSE)), 9L)
})

test_that("site layer: the cache key holds the polygons' CRS (final review, Codex)", {
  withr::local_options(list(reproducible.verbose = -1))
  cp <- tempfile("cache_")
  v <- toyEcodistricts()
  s1 <- suppressMessages(rsycSiteLayer(toyRaster(), v, cachePath = cp))
  n1 <- length(unique(reproducible::showCache(cp, verbose = -1)$cacheId))
  ## the same coordinates and IDs in a CRS whose false easting is 100 m (one cell) larger:
  ## the polygons lie 100 m further west in EPSG:3978
  v2 <- v
  terra::crs(v2) <- sub("+x_0=0", "+x_0=100", terra::crs(v, proj = TRUE), fixed = TRUE)
  expect_false(terra::same.crs(v, v2))
  s2 <- suppressMessages(rsycSiteLayer(toyRaster(), v2, cachePath = cp))
  expect_identical(length(unique(reproducible::showCache(cp, verbose = -1)$cacheId)), n1 + 1L)
  expect_identical(s2, suppressMessages(rsycSiteLayer(toyRaster(), v2, useCache = FALSE)))
  expect_false(identical(as.vector(s1), as.vector(s2)))
})
