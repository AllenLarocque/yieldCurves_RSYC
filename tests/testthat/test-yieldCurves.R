spBC <- c("Pice_mar", "Pinu_con", "Lari_lar", "Popu_tre", "Pinu_alb")

test_that("rsycYieldCurves(): a valid yieldCurves table, one curve per ecodistrict x species", {
  res <- rsycYieldCurves(edBC, spBC, moduleCrosswalk(), jurisdiction = "BC",
                         maxCurveAge = 300L, holdAfterAge = 150L)
  yc <- res$yieldCurves
  expect_silent(integrationSchemas::validateYieldCurves(yc))
  ids <- as.vector(outer(paste0("RSYC|", edBC, "|"), spBC, paste0))
  expect_setequal(unique(yc$curveID), ids)
  expect_true(all(grepl("^RSYC[|][0-9]+[|][A-Z][a-z]{3}_[a-z]+(_[a-z]+)?$", yc$curveID)))
  expect_true(all(yc[, list(ok = identical(age, 0:300)), by = curveID]$ok))
  expect_true(all(yc$volume <= yc$volumeTotal))
  expect_false(anyNA(yc$biomass))
  expect_identical(unique(yc$source), paste0("RSYC ", packageVersion("RSYC"), " / v20260923"))
  expect_identical(unique(yc$source), "RSYC 0.2.0 / v20260923")
  expect_identical(unique(yc$native), "volumeTotal")
  expect_identical(unique(yc$conversion), "Boudewyn2007 App6 T14 / CanadaForestAllometry@953d980")
  expect_identical(unique(yc$utilisation), "CanFI/BC")
  expect_identical(unique(yc$volumeBasis), "unknown")
  # ordered by ecodistrict (numerically), species, age
  ed <- as.integer(sub("^RSYC[|]([0-9]+)[|].*$", "\\1", yc$curveID))
  sp <- sub("^.*[|]", "", yc$curveID)
  expect_identical(order(ed, sp, yc$age, method = "radix"), seq_len(nrow(yc)))
})

test_that("rsycYieldCurves(): values from the selected models, flat after holdAfterAge, merch 0 below volmin", {
  res <- rsycYieldCurves(962L, c("Pice_mar", "Lari_lar"), moduleCrosswalk(), "BC", 300L, 150L)
  yc <- res$yieldCurves
  pv <- res$provenance
  m <- nationalModels()
  for (id in c("RSYC|962|Pice_mar", "RSYC|962|Lari_lar")) {
    cv <- yc[curveID == id]
    mv <- m[model_id == pv[curveID == id & response == "volume"]$model_id]
    ma <- m[model_id == pv[curveID == id & response == "agb"]$model_id]
    expect_equal(cv$volumeTotal, rsycPredict(mv$b1, mv$b2, mv$b3, mv$b4, 0:300, 150L))
    expect_equal(cv$biomass, rsycPredict(ma$b1, ma$b2, ma$b3, ma$b4, 0:300, 150L))
    for (nm in c("volume", "volumeTotal", "biomass"))
      expect_true(all(cv[[nm]][cv$age > 150] == cv[[nm]][cv$age == 150]), info = paste(id, nm))
    expect_identical(cv$volume[cv$age == 0], 0)
  }
  # Pice_mar converts with its genus, Lari_lar (group curve) with GENC
  cv <- yc[curveID == "RSYC|962|Pice_mar"]
  expect_identical(cv$volume, rsycMerchVolume(cv$volumeTotal, "PICE", "BC", 14L))
  cl <- yc[curveID == "RSYC|962|Lari_lar"]
  expect_identical(cl$volume, rsycMerchVolume(cl$volumeTotal, "GENC", "BC", 14L))
  # merchantable volume 0 below volmin: some young ages are 0 while total volume is positive
  expect_true(any(cv$volume == 0 & cv$volumeTotal > 0))
})

test_that("rsycYieldCurves(): provenance gives model, level and step per curve and response", {
  res <- rsycYieldCurves(edBC, spBC, moduleCrosswalk(), "BC", 300L, 150L)
  pv <- res$provenance
  expect_identical(names(pv), c("curveID", "response", "model_id", "strata_level", "step"))
  expect_identical(nrow(pv), length(edBC) * length(spBC) * 2L)
  expect_setequal(pv$curveID, unique(res$yieldCurves$curveID))
  expect_identical(pv[curveID == "RSYC|962|Lari_lar" & response == "volume"]$step, "group")
  expect_identical(pv[curveID == "RSYC|981|Pice_mar" & response == "volume"]$strata_level, "ecodistrict")
  expect_identical(pv[curveID == "RSYC|962|Pice_mar" & response == "agb"]$strata_level, "ecoregion")
})

test_that("rsycYieldCurves(): a Table 14 key missing for the jurisdiction stops naming it (Review Focus 3)", {
  # PE (Prince Edward Island) has no Table 14 rows for the Montane Cordillera (ecozone 14)
  expect_error(rsycYieldCurves(962L, c("Pinu_con", "Lari_lar"), moduleCrosswalk(), "PE", 300L, 150L),
               "PE/14/GENC, PE/14/PINU")
})

test_that("rsycYieldCurves(): parameter checks", {
  cw <- moduleCrosswalk()
  expect_error(rsycYieldCurves(962L, "Pice_mar", cw, "BC", -1L, 150L), "maxCurveAge")
  expect_error(rsycYieldCurves(962L, "Pice_mar", cw, "BC", 300L, NA), "holdAfterAge")
  expect_error(rsycYieldCurves(962L, "Pice_mar", cw, c("BC", "AB"), 300L, 150L), "jurisdiction")
  expect_error(rsycYieldCurves(integer(), "Pice_mar", cw, "BC", 300L, 150L), "ecodistrictIDs")
  expect_error(rsycYieldCurves(962L, character(), cw, "BC", 300L, 150L), "speciesCode")
})

test_that("rsycYieldCurves(): Thuj_occ in ecodistrict 413 with jurisdiction ON validates (Table 14 volmin NA)", {
  res <- rsycYieldCurves(413L, "Thuj_occ", moduleCrosswalk(), "ON", 300L, 150L)
  yc <- res$yieldCurves
  expect_silent(integrationSchemas::validateYieldCurves(yc))
  expect_false(anyNA(yc$volume))
  expect_true(all(yc$volume <= yc$volumeTotal))
  expect_identical(unique(yc$utilisation), "CanFI/ON")
})
