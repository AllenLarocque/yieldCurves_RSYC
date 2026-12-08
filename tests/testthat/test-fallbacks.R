avail <- c("RSYC|962|Pinu_con", "RSYC|962|Popu_tre", "RSYC|962|Abie_las", "RSYC|981|Lari_occ",
           "RSYC|962|Pice_mar", "RSYC|981|Pice_mar")

test_that("curveFallbacksRSYC(): same ecodistrict, same group, alphabetical", {
  cand <- curveFallbacksRSYC("RSYC|962|Lari_lar", avail, moduleCrosswalk())
  expect_identical(as.vector(cand), c("RSYC|962|Abie_las", "RSYC|962|Pice_mar", "RSYC|962|Pinu_con"))
  expect_identical(attr(cand, "reason"), rep("group", 3L))
  cand <- curveFallbacksRSYC("RSYC|962|Betu_pap", avail, moduleCrosswalk())
  expect_identical(as.vector(cand), "RSYC|962|Popu_tre")
})

test_that("curveFallbacksRSYC(): no candidates for another ecodistrict's species, unknown species or other IDs", {
  cw <- moduleCrosswalk()
  expect_length(curveFallbacksRSYC("RSYC|1003|Lari_lar", avail, cw), 0L)
  expect_length(curveFallbacksRSYC("RSYC|962|Xxxx_yyy", avail, cw), 0L)
  expect_length(curveFallbacksRSYC("RSYC|962|Malu_syl", avail, cw), 0L)    # no group
  expect_length(curveFallbacksRSYC("40|BWBS_AT|M", avail, cw), 0L)
  expect_length(curveFallbacksRSYC("RSYC|962|Lari_lar", character(), cw), 0L)
  expect_type(curveFallbacksRSYC("RSYC|962|Lari_lar", character(), cw), "character")
})

test_that("makeCurveFallbacksRSYC(): the published function(curveID, available) with resolveCurves()", {
  fb <- makeCurveFallbacksRSYC(moduleCrosswalk())
  expect_identical(names(formals(fb)), c("curveID", "available"))
  expect_identical(environment(fb), globalenv())
  expect_identical(fb("RSYC|962|Lari_lar", avail), curveFallbacksRSYC("RSYC|962|Lari_lar", avail, moduleCrosswalk()))
  res <- integrationSchemas::resolveCurves(c("RSYC|962|Lari_lar", "RSYC|1003|Lari_lar"), area = c(1, 2),
                                           available = avail, fallbacks = fb)
  expect_identical(res$usedCurveID[1], "RSYC|962|Abie_las")
  expect_identical(res$reason, c("group", "generic"))
})
