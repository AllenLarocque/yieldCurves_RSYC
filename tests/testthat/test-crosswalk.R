test_that("readRsycCrosswalk() reads the module's crosswalk; blanks are NA", {
  cw <- moduleCrosswalk()
  expect_true(data.table::is.data.table(cw))
  expect_identical(names(cw), c("speciesCode", "rsycSpecies", "group"))
  expect_false(anyDuplicated(cw$speciesCode) > 0L)
  expect_true(all(cw$group %in% c("coniferous", "broadleaf", NA)))
  expect_true(all(cw$rsycSpecies %in% c(unique(RSYC::RSYC_models$species), NA)))
  expect_identical(cw[speciesCode == "Pice_eng_gla"]$rsycSpecies, "PICE.GLA")   # hybrid, by hand
  expect_identical(cw[speciesCode == "Pice_eng"]$rsycSpecies, "PICE.ENG")
  expect_true(is.na(cw[speciesCode == "Pinu_alb"]$rsycSpecies))
  expect_identical(cw[speciesCode == "Popu_tre"]$group, "broadleaf")
})

test_that("readRsycCrosswalk() stops on a missing column or a duplicated species", {
  f <- tempfile(fileext = ".csv")
  writeLines(c("speciesCode,rsycSpecies", "Pice_mar,PICE.MAR"), f)
  expect_error(readRsycCrosswalk(f), "group")
  writeLines(c("speciesCode,rsycSpecies,group", "Pice_mar,PICE.MAR,coniferous",
               "Pice_mar,PICE.MAR,coniferous"), f)
  expect_error(readRsycCrosswalk(f), "Pice_mar")
  writeLines(c("speciesCode,rsycSpecies,group", "Pice_mar,PICE.MAR,conifer"), f)
  expect_error(readRsycCrosswalk(f), "conifer")
})

test_that("rsycSpeciesFor() gives code, group and genus; species without a code keep their group", {
  sp <- rsycSpeciesFor(c("Pice_mar", "Pinu_alb", "Pice_eng_gla", "Popu_tre"), moduleCrosswalk())
  expect_identical(names(sp), c("speciesCode", "rsycSpecies", "group", "genus"))
  expect_identical(sp$speciesCode, c("Pice_mar", "Pinu_alb", "Pice_eng_gla", "Popu_tre"))
  expect_identical(sp$rsycSpecies, c("PICE.MAR", NA, "PICE.GLA", "POPU.TRE"))
  expect_identical(sp$group, c("coniferous", "coniferous", "coniferous", "broadleaf"))
  expect_identical(sp$genus, c("PICE", "PINU", "PICE", "POPU"))
})

test_that("rsycSpeciesFor() stops naming species absent from the crosswalk (Review Focus 5)", {
  expect_error(rsycSpeciesFor(c("Pice_mar", "Xxxx_yyy", "Zzzz_zzz"), moduleCrosswalk()),
               "Xxxx_yyy, Zzzz_zzz")
})

test_that("rsycSpeciesFor() stops naming species with neither an RSYC code nor a group (Review Focus 5)", {
  # Malu_syl: no RSYC code and a blank LandR Type
  expect_error(rsycSpeciesFor(c("Pice_mar", "Malu_syl"), moduleCrosswalk()), "Malu_syl")
})
