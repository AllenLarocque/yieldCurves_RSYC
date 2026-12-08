sel1 <- function(sel, ed, sp, resp) sel[ecodistrict_id == ed & speciesCode == sp & response == resp]

test_that("rsycSelectModels(): one row per ecodistrict x species x response, with coefficients", {
  sp <- rsycSpeciesFor(c("Pice_mar", "Pinu_con"), moduleCrosswalk())
  sel <- rsycSelectModels(RSYC::RSYC_models, edBC, sp)
  expect_identical(nrow(sel), 2L * 2L * 2L)
  expect_true(all(c("ecodistrict_id", "speciesCode", "response", "model_id", "strata_level", "step",
                    "species", "genus", "ecozone_id", "model_version", "b1", "b2", "b3", "b4")
                  %in% names(sel)))
  expect_false(anyDuplicated(sel[, list(ecodistrict_id, speciesCode, response)]) > 0L)
  # national rows only
  m <- data.table::as.data.table(RSYC::RSYC_models)
  expect_true(all(m[match(sel$model_id, model_id)]$scale == "national"))
})

test_that("hierarchy: species at ecodistrict, else at ecoregion", {
  sp <- rsycSpeciesFor(c("Pice_mar", "Pinu_con"), moduleCrosswalk())
  sel <- rsycSelectModels(RSYC::RSYC_models, edBC, sp)
  for (resp in c("agb", "volume")) {
    r <- sel1(sel, 981L, "Pice_mar", resp)
    expect_identical(r$step, "species")
    expect_identical(r$strata_level, "ecodistrict")
    expect_identical(r$species, "PICE.MAR")
    expect_identical(r$genus, "PICE")
    expect_identical(r$ecozone_id, 14L)
    r <- sel1(sel, 962L, "Pice_mar", resp)   # none at ecodistrict 962, one at its ecoregion
    expect_identical(r$step, "species")
    expect_identical(r$strata_level, "ecoregion")
    r <- sel1(sel, 962L, "Pinu_con", resp)
    expect_identical(r$strata_level, "ecodistrict")
  }
  m <- nationalModels()
  r <- sel1(sel, 962L, "Pice_mar", "volume")
  hit <- m[model_id == r$model_id]
  expect_identical(hit$ecoregion_id, m[strata_level == "ecodistrict" & ecodistrict_id == 962L]$ecoregion_id[1])
  expect_equal(c(r$b1, r$b2, r$b3, r$b4), c(hit$b1, hit$b2, hit$b3, hit$b4))
})

test_that("a species with no national curve in its hierarchy takes the group curve, genus GENC (Review Focus 1)", {
  # LARI.LAR has regional RSYC curves only, so no national curve anywhere
  sp <- rsycSpeciesFor("Lari_lar", moduleCrosswalk())
  sel <- rsycSelectModels(RSYC::RSYC_models, 962L, sp)
  for (resp in c("agb", "volume")) {
    r <- sel1(sel, 962L, "Lari_lar", resp)
    expect_identical(r$step, "group")
    expect_identical(r$species, "coniferous")
    expect_identical(r$genus, "GENC")
    expect_identical(r$strata_level, "ecodistrict")
  }
})

test_that("a species without an RSYC code but with a group takes the group curve (Review Focus 5)", {
  sel <- rsycSelectModels(RSYC::RSYC_models, 962L, rsycSpeciesFor(c("Pinu_alb", "Popu_tre"), moduleCrosswalk()))
  expect_identical(sel1(sel, 962L, "Pinu_alb", "volume")$step, "group")
  expect_identical(sel1(sel, 962L, "Pinu_alb", "volume")$genus, "GENC")
  expect_identical(sel1(sel, 962L, "Popu_tre", "volume")$step, "species")
})

test_that("without species and group curves, the generic curve, converted with the species' genus", {
  m <- data.table::as.data.table(RSYC::RSYC_models)[species != "coniferous"]
  sel <- rsycSelectModels(m, 962L, rsycSpeciesFor("Lari_lar", moduleCrosswalk()))
  r <- sel1(sel, 962L, "Lari_lar", "volume")
  expect_identical(r$step, "generic")
  expect_identical(r$species, "generic")
  expect_identical(r$genus, "LARI")
  # and with no generic curve either, it stops naming the ecodistrict and species
  m <- m[species != "generic"]
  expect_error(rsycSelectModels(m, 962L, rsycSpeciesFor("Lari_lar", moduleCrosswalk())),
               "962.*Lari_lar")
})

test_that("ecozone level: the ecodistrict's own subdivision of a split ecozone", {
  m <- nationalModels()
  west <- m[strata_level == "ecodistrict" & startsWith(strata_id, "Boreal Shield West/")]$ecodistrict_id[1]
  east <- m[strata_level == "ecodistrict" & startsWith(strata_id, "Boreal Shield East/")]$ecodistrict_id[1]
  # PICE.MAR at ecozone level only: both subdivisions share ecozone_id 6
  m2 <- m[!(species == "PICE.MAR" & strata_level %in% c("ecodistrict", "ecoregion", "ecoprovince"))]
  sel <- rsycSelectModels(m2, c(west, east), rsycSpeciesFor("Pice_mar", moduleCrosswalk()))
  rw <- sel1(sel, west, "Pice_mar", "volume")
  re <- sel1(sel, east, "Pice_mar", "volume")
  expect_identical(rw$strata_level, "ecozone")
  expect_identical(m[model_id == rw$model_id]$strata_id, "Boreal Shield West")
  expect_identical(m[model_id == re$model_id]$strata_id, "Boreal Shield East")
  expect_identical(rw$ecozone_id, 6L)
})

test_that("an ecodistrict unknown to RSYC stops, naming it", {
  expect_error(rsycSelectModels(RSYC::RSYC_models, c(962L, 99999L, 88888L),
                                rsycSpeciesFor("Pice_mar", moduleCrosswalk())),
               "99999, 88888")
})

test_that("per response: volume and biomass each from their finest curve (Tsug_mer, ecodistrict 1002, BC)", {
  # RSYC has TSUG.MER volume curves only: volume from the species curve, biomass from the group curve
  sel <- rsycSelectModels(RSYC::RSYC_models, 1002L, rsycSpeciesFor("Tsug_mer", moduleCrosswalk()))
  v <- sel1(sel, 1002L, "Tsug_mer", "volume")
  a <- sel1(sel, 1002L, "Tsug_mer", "agb")
  expect_identical(c(v$step, v$strata_level, v$species, v$genus), c("species", "ecodistrict", "TSUG.MER", "TSUG"))
  expect_identical(c(a$step, a$strata_level, a$species), c("group", "ecodistrict", "coniferous"))
  pv <- rsycYieldCurves(1002L, "Tsug_mer", moduleCrosswalk(), "BC", 300L, 150L)$provenance
  expect_identical(pv[order(response), list(response, step, strata_level)],
                   data.table::data.table(response = c("agb", "volume"), step = c("group", "species"),
                                          strata_level = c("ecodistrict", "ecodistrict")))
})
