test_that("rsycPredict() equals RSYC::predict_rsyc() (PICE.MAR, ecozone Boreal Shield East)", {
  m <- nationalModels()
  for (resp in c("agb", "volume")) {
    row <- m[species == "PICE.MAR" & response == resp & strata_level == "ecozone" &
               strata_id == "Boreal Shield East"]
    expect_identical(nrow(row), 1L)
    ages <- c(20, 60, 120)
    ours <- rsycPredict(row$b1, row$b2, row$b3, row$b4, ages, holdAfterAge = 150L)
    theirs <- RSYC::predict_rsyc(resp, "PICE.MAR", ages, "ecozone", "Boreal Shield East")
    expect_equal(ours, theirs, tolerance = 1e-8, info = resp)
  }
})

test_that("rsycPredict() holds values after holdAfterAge (Review Focus 4) and is 0 at age 0", {
  row <- nationalModels()[species == "PICE.MAR" & response == "volume" & strata_level == "ecozone" &
                            strata_id == "Boreal Shield East"]
  v <- rsycPredict(row$b1, row$b2, row$b3, row$b4, c(0, 150, 151, 300), holdAfterAge = 150L)
  expect_identical(v[1], 0)
  expect_identical(v[3], v[2])
  expect_identical(v[4], v[2])
  # without the hold, the curve would go on changing after 150 (for this one, still rising)
  free <- rsycPredict(row$b1, row$b2, row$b3, row$b4, 300, holdAfterAge = Inf)
  expect_false(isTRUE(all.equal(free, v[2])))
})
