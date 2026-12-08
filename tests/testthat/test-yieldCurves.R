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
  expect_identical(cv$volume, as.vector(rsycMerchVolume(cv$volumeTotal, "PICE", "BC", 14L)))
  cl <- yc[curveID == "RSYC|962|Lari_lar"]
  expect_identical(cl$volume, as.vector(rsycMerchVolume(cl$volumeTotal, "GENC", "BC", 14L)))
  # merchantable volume 0 below volmin: some young ages are 0 while total volume is positive
  expect_true(any(cv$volume == 0 & cv$volumeTotal > 0))
})

test_that("rsycYieldCurves(): provenance gives model, level and step per curve and response", {
  res <- rsycYieldCurves(edBC, spBC, moduleCrosswalk(), "BC", 300L, 150L)
  pv <- res$provenance
  expect_identical(names(pv), c("curveID", "response", "model_id", "strata_level", "step", "conversionGenus"))
  expect_true(all(is.na(pv[response == "agb"]$conversionGenus)))
  expect_identical(pv[curveID == "RSYC|962|Pice_mar" & response == "volume"]$conversionGenus, "PICE")
  expect_identical(pv[curveID == "RSYC|962|Lari_lar" & response == "volume"]$conversionGenus, "GENC")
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

test_that("rsycYieldCurves(): Thuj_pli in a BC ecozone-9 ecodistrict converts with GENC and says so (final review I1)", {
  ## 585: Boreal Plains (ecozone 9), next to TSA 40; BC's Table 14 has no THUJ row there
  res <- rsycYieldCurves(585L, c("Thuj_pli", "Pice_gla"), moduleCrosswalk(), "BC", 300L, 150L)
  yc <- res$yieldCurves
  pv <- res$provenance
  cv <- yc[curveID == "RSYC|585|Thuj_pli"]
  expect_identical(cv$volume, as.vector(rsycMerchVolume(cv$volumeTotal, "GENC", "BC", 9L)))
  expect_identical(pv[curveID == "RSYC|585|Thuj_pli" & response == "volume"]$conversionGenus, "GENC")
  expect_identical(pv[curveID == "RSYC|585|Pice_gla" & response == "volume"]$conversionGenus, "PICE")
})

test_that("rsycYieldCurves(): a species curve whose genus Table 14 lacks converts with GENH, in provenance and conversion (final review I1)", {
  ## 257 (ecozone 5) has a Betu_pap species curve; MB's Table 14 has no BETU row for ecozone 5
  expect_error(rsycMerchVolume(100, "BETU", "MB", 5), "MB/5/BETU")
  expect_message(res <- rsycYieldCurves(257L, c("Betu_pap", "Pice_mar"), moduleCrosswalk(), "MB", 300L, 150L),
                 "MB/5/BETU.*GENH")
  yc <- res$yieldCurves
  pv <- res$provenance
  expect_silent(integrationSchemas::validateYieldCurves(yc))
  expect_identical(pv[curveID == "RSYC|257|Betu_pap" & response == "volume"]$step, "species")
  expect_identical(pv[curveID == "RSYC|257|Betu_pap" & response == "volume"]$conversionGenus, "GENH")
  cv <- yc[curveID == "RSYC|257|Betu_pap"]
  expect_identical(cv$volume, as.vector(rsycMerchVolume(cv$volumeTotal, "GENH", "MB", 5L)))
  expect_identical(unique(cv$conversion), paste0(rsycConversion(), "; GENH for MB/5/BETU (no Table 14 row)"))
  expect_identical(unique(yc[curveID == "RSYC|257|Pice_mar"]$conversion), rsycConversion())
})

test_that("curve cache key: CanadaForestAllometry by the commit the conversion names (final review, Codex)", {
  d <- utils::packageDescription("CanadaForestAllometry")
  key <- rsycCurveCacheKey("yieldCurves_RSYC 0.2.1")
  expect_true(paste("CanadaForestAllometry", d$RemoteSha) %in% key)
  expect_identical(substr(rsycAllometryRef(), 1L, 7L), sub("^.*@", "", rsycConversion()))
  ## another commit under the same version: another key
  d2 <- d
  d2$RemoteSha <- "0123456789abcdef0123456789abcdef01234567"
  expect_false(identical(rsycCurveCacheKey("yieldCurves_RSYC 0.2.1", desc = d2), key))
  expect_identical(rsycConversion(desc = d2), "Boudewyn2007 App6 T14 / CanadaForestAllometry@0123456")
  ## not installed from GitHub: the version, in both
  d3 <- d
  d3$RemoteSha <- NULL
  expect_identical(rsycAllometryRef(d3), paste0("v", d$Version))
  expect_true(paste0("CanadaForestAllometry v", d$Version) %in% rsycCurveCacheKey("m", desc = d3))
  expect_identical(rsycConversion(desc = d3), paste0("Boudewyn2007 App6 T14 / CanadaForestAllometry@v", d$Version))
})
