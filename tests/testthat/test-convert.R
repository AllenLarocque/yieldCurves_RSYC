test_that("rsycMerchVolume() equals vol_total_to_merchantable() for the genus", {
  ref <- CanadaForestAllometry::vol_total_to_merchantable(300, "PICE.GLA", "BC", 9)$vol_merchantable
  expect_identical(rsycMerchVolume(300, "PICE", "BC", 9), ref)
  # vectorised over volumes, genera and ecozones
  v <- rsycMerchVolume(c(300, 150, 200), c("PICE", "GENC", "POPU"), "BC", c(9L, 14L, 14L))
  ref2 <- c(ref,
            CanadaForestAllometry::vol_total_to_merchantable(150, "GENC.SPP", "BC", 14)$vol_merchantable,
            CanadaForestAllometry::vol_total_to_merchantable(200, "POPU.TRE", "BC", 14)$vol_merchantable)
  expect_identical(v, ref2)
})

test_that("rsycMerchVolume() is 0 below Table 14's volmin, without the extrapolation warning (Review Focus 4)", {
  expect_no_warning(v <- rsycMerchVolume(c(0, 1, 300), "PICE", "BC", 9))
  expect_identical(v[1:2], c(0, 0))
  expect_gt(v[3], 0)
  expect_true(all(v <= c(0, 1, 300)))
})

test_that("rsycMerchVolume() stops naming the missing Table 14 keys (Review Focus 3)", {
  expect_error(rsycMerchVolume(300, "PICE", "BC", 1), "BC/1/PICE")
  expect_error(rsycMerchVolume(c(300, 300, 300), c("PICE", "THUJ", "PICE"), "BC", c(1, 9, 9)),
               "BC/1/PICE, BC/9/THUJ")
})

test_that("rsycMerchVolume(): a Table 14 row without volmin converts without a threshold (regression)", {
  # ON / ecozone 6 / THUJ has coefficients but volmin NA: clamp_x gives NA there
  ref <- CanadaForestAllometry::vol_total_to_merchantable(c(1, 300), "THUJ.SPP", "ON", 6,
                                                          warn_outside = FALSE)$vol_merchantable
  expect_no_warning(v <- rsycMerchVolume(c(1, 300), "THUJ", "ON", 6))
  expect_identical(v, ref)
  expect_false(anyNA(v))
  expect_gt(v[2], 250)
})

test_that("rsycMerchVolume(): other CanadaForestAllometry errors name the module and the jurisdiction parameter", {
  expect_error(rsycMerchVolume(300, "PICE", "XX", 9), "yieldCurves_RSYC.*XX/9/PICE.*`jurisdiction`")
})
