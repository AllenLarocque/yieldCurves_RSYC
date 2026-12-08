library(data.table)

test_that("leading species: largest summed B per pixel group; ties by species code (C locale)", {
  cd <- data.table(pixelGroup = c(1L, 1L, 1L, 2L, 2L, 3L),
                   speciesCode = factor(c("Popu_tre", "Pice_mar", "Pice_mar", "Pinu_con", "Abie_las", "Popu_tre"),
                                        levels = c("Popu_tre", "Pinu_con", "Pice_mar", "Abie_las")),
                   age = 10L, B = c(500L, 300L, 300L, 400L, 400L, 0L))
  ls <- rsycLeadingSpecies(cd)
  expect_identical(names(ls), c("pixelGroup", "speciesCode"))
  expect_identical(ls$pixelGroup, 1:3)
  ## 1: Pice_mar 600 over Popu_tre 500; 2: a tie, Abie_las first (not the factor's level order);
  ## 3: no biomass, NA
  expect_identical(ls$speciesCode, c("Pice_mar", "Abie_las", NA))
  expect_error(rsycLeadingSpecies(cd[, -"B"]), "B")
})

test_that("classifier: curveID RSYC|<ecodistrict>|<species>, stratum <ecodistrict>|<species>", {
  r <- toyRaster(c(rep(1L, 8), rep(2L, 8)))  # group 1: north half, group 2: south half
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  cd <- data.table(pixelGroup = c(1L, 2L, 2L), speciesCode = factor(c("Pice_mar", "Pinu_con", "Popu_tre")),
                   age = 40L, B = c(5000L, 3000L, 3000L))
  f <- makeRsycClassifier(site)
  res <- expectMeetsClassifierContract(f, toyInventory(cd, r), cd, r)
  ## stand 1 (north): 962 on 4 cells (cells 1, 2, 5, 6) + 2 filled cells (4, 8), 1000 on 2: 962
  ## stand 2 (south): 962 on 4, 981 on 4: a tie, the smaller ID; its species a tie, Pinu_con
  expect_identical(res$curveID, rep(c("RSYC|962|Pice_mar", "RSYC|962|Pinu_con"), each = 8))
  expect_identical(res$stratum, rep(c("962|Pice_mar", "962|Pinu_con"), each = 8))
})

test_that("classifier: a stand's ecodistrict is the mode of its pixels'; it follows succession", {
  r <- toyRaster(c(1L, 1L, 2L, 2L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 3L, 3L, 4L, 4L))
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  cd <- data.table(pixelGroup = 1:4, speciesCode = factor("Popu_tre"), age = 30L, B = 2000L)
  f <- makeRsycClassifier(site)
  res <- f(toyInventory(cd, r), cd, r)
  ## group 2: cells 3, 7 (1000) and 4, 8 (no polygon: 962): a tie, 962; group 4: all 981
  expect_identical(res$curveID[r[] == 2L], rep("RSYC|962|Popu_tre", 4))
  expect_identical(res$curveID[r[] == 4L], rep("RSYC|981|Popu_tre", 4))
  expect_identical(unique(res$curveID[r[] %in% c(1L, 3L)]), "RSYC|962|Popu_tre")
  ## group 2 without its no-polygon cells (stand 2 = cells 3, 7 only): 1000
  r2 <- toyRaster(c(1L, 1L, 2L, 1L, 1L, 1L, 2L, 1L, 3L, 3L, 4L, 4L, 3L, 3L, 4L, 4L))
  expect_identical(unique(f(toyInventory(cd, r2), cd, r2)$curveID[r2[] == 2L]), "RSYC|1000|Popu_tre")
  ## succession: group 4 turns to Pice_mar
  cd2 <- copy(cd)[pixelGroup == 4L, speciesCode := factor("Pice_mar", levels = c("Popu_tre", "Pice_mar"))]
  expect_identical(unique(f(toyInventory(cd2, r), cd2, r)$curveID[r[] == 4L]), "RSYC|981|Pice_mar")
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
  expect_identical(unique(res$curveID[1:8]), "RSYC|962|Pinu_con")
  ## zero rows
  res0 <- f(inv[0L], cd, r)
  expect_identical(nrow(res0), 0L)
  expect_type(res0$curveID, "character")
  ## an inventory pixel with a leading species but no cohort biomass
  cdNo <- cd[pixelGroup == 2L]
  expect_error(f(inv, cdNo, r), "leading species in the inventory but no biomass")
  expect_error(f(inv, cd, terra::rast(nrows = 2, ncols = 2, vals = 1L)), "made for another raster")
})

test_that("classifier: its environment holds only what it needs (no module or simList)", {
  r <- toyRaster()
  site <- suppressMessages(rsycSiteLayer(r, toyEcodistricts(), useCache = FALSE))
  f <- makeRsycClassifier(site)
  e <- environment(f)
  expect_identical(parent.env(e), globalenv())
  expect_setequal(ls(e, all.names = TRUE), c("site", "default", "reported", "rsycLeadingSpecies", "rsycMode"))
  expect_error(makeRsycClassifier(rep(NA_integer_, 4)), "no cell")
  expect_error(makeRsycClassifier("a"), "integer")
})

test_that("classifier: a pixel without an ecodistrict at init (no data then) takes the default, with a message", {
  r0 <- toyRaster(c(NA, 2:16))
  site <- suppressMessages(rsycSiteLayer(r0, toyEcodistricts(), useCache = FALSE))
  site[1L] <- NA_integer_  # as if the cell had no polygon and no data at init
  r <- toyRaster()
  cd <- data.table(pixelGroup = 1:16, speciesCode = factor("Pinu_con"), age = 60L, B = 4000L)
  f <- makeRsycClassifier(site)
  inv <- toyInventory(cd, r)
  expect_message(res <- f(inv, cd, r), "1 pixel\\(s\\) had no RSYC ecodistrict at init.*962")
  expect_identical(res$curveID[1L], "RSYC|962|Pinu_con")
  expect_silent(f(inv, cd, r))  # reported once while the count is unchanged
})
