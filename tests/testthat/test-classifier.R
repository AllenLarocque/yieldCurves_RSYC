library(data.table)

test_that("classifier: the species is the inventory's leadingSpecies, not recomputed from cohortData", {
  r <- toyRaster(c(rep(1L, 8), rep(2L, 8)))
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  cd <- data.table(pixelGroup = 1:2, speciesCode = factor(c("Pice_mar", "Pinu_con")), age = 40L, B = 5000L)
  inv <- toyInventory(cd, r)
  inv[standID == 2L, leadingSpecies := "Abie_las"]  # as if the inventory's rule chose another
  res <- makeRsycClassifier(site)(inv, cd[0L], r)    # cohortData is not read
  expect_identical(unique(res$curveID[9:16]), c("RSYC|962|Abie_las", "RSYC|981|Abie_las"))
})

test_that("classifier: curveID RSYC|<ecodistrict>|<species>, stratum <ecodistrict>|<species>, per pixel", {
  r <- toyRaster(c(rep(1L, 8), rep(2L, 8)))  # group 1: north half, group 2: south half
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  cd <- data.table(pixelGroup = c(1L, 2L, 2L), speciesCode = factor(c("Pice_mar", "Pinu_con", "Popu_tre")),
                   age = 40L, B = c(5000L, 3000L, 3000L))
  f <- makeRsycClassifier(site)
  res <- expectMeetsClassifierContract(f, toyInventory(cd, r), cd, r)
  ## each pixel its own cell's ecodistrict (cells 4, 8: no polygon, 962); group 2's species a tie, Pinu_con
  sp <- rep(c("Pice_mar", "Pinu_con"), each = 8)
  expect_identical(res$curveID, paste0("RSYC|", toyCellIDs, "|", sp))
  expect_identical(res$stratum, paste0(toyCellIDs, "|", sp))
})

test_that("classifier: a pixel group spanning an ecodistrict edge gets two curveIDs; it follows succession", {
  r <- toyRaster(c(1L, 1L, 2L, 2L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 3L, 3L, 4L, 4L))
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  cd <- data.table(pixelGroup = 1:4, speciesCode = factor("Popu_tre"), age = 30L, B = 2000L)
  f <- makeRsycClassifier(site)
  res <- f(toyInventory(cd, r), cd, r)
  ## group 2: cells 3, 7 in 1000, cells 4, 8 in no polygon (962): two curveIDs
  expect_identical(res$curveID[r[] == 2L],
                   c("RSYC|1000|Popu_tre", "RSYC|962|Popu_tre", "RSYC|1000|Popu_tre", "RSYC|962|Popu_tre"))
  ## group 3: all 962; group 4: all 981
  expect_identical(unique(res$curveID[r[] == 4L]), "RSYC|981|Popu_tre")
  expect_identical(unique(res$curveID[r[] %in% c(1L, 3L)]), "RSYC|962|Popu_tre")
  ## one group over the whole south half straddles the 962 | 981 edge
  r2 <- toyRaster(c(1L, 1L, 2L, 2L, 1L, 1L, 2L, 2L, 3L, 3L, 3L, 3L, 3L, 3L, 3L, 3L))
  cd2 <- data.table(pixelGroup = 1:3, speciesCode = factor("Popu_tre"), age = 30L, B = 2000L)
  res2 <- f(toyInventory(cd2, r2), cd2, r2)
  expect_identical(res2$curveID[r2[] == 3L], rep(rep(c("RSYC|962|Popu_tre", "RSYC|981|Popu_tre"), each = 2), 2))
  ## succession: group 4 turns to Pice_mar
  cd3 <- copy(cd)[pixelGroup == 4L, speciesCode := factor("Pice_mar", levels = c("Popu_tre", "Pice_mar"))]
  expect_identical(unique(f(toyInventory(cd3, r), cd3, r)$curveID[r[] == 4L]), "RSYC|981|Pice_mar")
})

test_that("classifier: pixels outside every ecodistrict get the most common one, never NA (Review Focus 2)", {
  r <- toyRaster()  # one stand per cell
  expect_message(site <- rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE),
                 "2 cell\\(s\\) of pixelGroupMap lie in no RSYC ecodistrict.*most common.*962")
  cd <- data.table(pixelGroup = 1:16, speciesCode = factor("Pinu_con"), age = 60L, B = 4000L)
  f <- makeRsycClassifier(site)
  res <- expectMeetsClassifierContract(f, toyInventory(cd, r), cd, r)
  expect_identical(res$curveID[c(4L, 8L)], rep("RSYC|962|Pinu_con", 2))
  expect_identical(res$curveID, paste0("RSYC|", toyCellIDs, "|Pinu_con"))
  expect_false(anyNA(res$curveID))
})

test_that("classifier: NA where the inventory has no leading species; stops on missing biomass or another raster", {
  r <- toyRaster(c(rep(1L, 8), rep(2L, 8)))
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  cd <- data.table(pixelGroup = 1:2, speciesCode = factor("Pinu_con"), age = c(40L, 0L), B = c(4000L, 0L))
  f <- makeRsycClassifier(site)
  inv <- toyInventory(cd, r)
  res <- expectMeetsClassifierContract(f, inv, cd, r)
  expect_true(all(is.na(res$curveID[9:16])) && all(is.na(res$stratum[9:16])))
  expect_identical(res$curveID[1:8], paste0("RSYC|", toyCellIDs[1:8], "|Pinu_con"))
  ## zero rows
  res0 <- f(inv[0L], cd, r)
  expect_identical(nrow(res0), 0L)
  expect_type(res0$curveID, "character")
})

test_that("classifier: stops when pixelGroupMap is not on the init grid (shifted, resized, other CRS)", {
  r <- toyRaster()
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  cd <- data.table(pixelGroup = 1:16, speciesCode = factor("Pinu_con"), age = 60L, B = 4000L)
  f <- makeRsycClassifier(site)
  inv <- toyInventory(cd, r)
  ## same cell count, shifted 200 m east: re-rasterising would give cell 1 ecodistrict 1000
  rs <- terra::shift(r, dx = 200)
  expect_identical(suppressMessages(rsycSiteLayer(rs, toyEcodistricts(), useCache = FALSE))[1L], 1000L)
  expect_error(f(inv, cd, rs), "not on the grid.*extent")
  expect_error(f(inv, cd, terra::rast(nrows = 2, ncols = 8, xmin = 1e6, xmax = 1e6 + 400, ymin = 1e6,
                                      ymax = 1e6 + 400, crs = "EPSG:3978", vals = 1L)),
               "not on the grid.*2 x 8 cells, not 4 x 4")
  expect_error(f(inv, cd, toyRaster(crs = "EPSG:3005")), "not on the grid.*another CRS")
  ## a shift of 1/10 of a cell (10 m) stops too, also on a large raster (1000 km span, 100 m cells)
  expect_error(f(inv, cd, terra::shift(r, dx = 10)), "not on the grid.*extent")
  big <- terra::rast(nrows = 10000, ncols = 10000, xmin = 0, xmax = 1e6, ymin = 0, ymax = 1e6, crs = "EPSG:3978")
  g <- rsycGrid(big)
  expect_match(rsycSameGrid(g, terra::shift(big, dx = 10)), "extent")
  expect_identical(rsycSameGrid(g, big), "")
  ## the same grid with other values is fine
  expect_silent(f(inv, cd, toyRaster(16:1)))
})

test_that("classifier: its environment holds only what it needs (no module or simList)", {
  r <- toyRaster()
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  f <- makeRsycClassifier(site)
  e <- environment(f)
  expect_identical(parent.env(e), globalenv())
  expect_setequal(ls(e, all.names = TRUE), c("site", "grid", "rsycSameGrid", "rsycGrid"))
  expect_error(makeRsycClassifier(rep(962L, 16)), "grid")
  bad <- site
  bad[1L] <- NA_integer_
  expect_error(makeRsycClassifier(bad), "not NA")
  expect_error(makeRsycClassifier("a"), "integer")
})

test_that("classifier: a cell without data at init inside a polygon takes the default, which has curves", {
  r0 <- toyRaster(c(1:2, NA, 4:6, NA, 8:16))  # cells 3 and 7 (ecodistrict 1000) have no data
  site <- suppressMessages(rsycSiteLayer(r0, toyEcodistricts(), useCache = FALSE))
  expect_identical(site[c(3L, 7L)], c(962L, 962L))
  expect_identical(rsycSiteIDs(site, r0), c(962L, 981L))  # no curves for 1000
  r <- toyRaster()  # the cells gain data later
  cd <- data.table(pixelGroup = 1:16, speciesCode = factor("Pinu_con"), age = 60L, B = 4000L)
  res <- makeRsycClassifier(site)(toyInventory(cd, r), cd, r)
  expect_identical(res$curveID[c(3L, 7L)], rep("RSYC|962|Pinu_con", 2))
})
