test_that("metadata: parameters and outputs", {
  md <- SpaDES.core::moduleMetadata(module = "yieldCurves_RSYC", path = moduleParent())
  p <- md$parameters
  expect_identical(p$default[p$paramName == "jurisdiction"][[1]], "BC")
  expect_identical(p$default[p$paramName == "maxCurveAge"][[1]], 300L)
  expect_identical(p$default[p$paramName == "holdAfterAge"][[1]], 150L)
  oo <- md$outputObjects
  expect_setequal(oo$objectName, c("yieldCurves", "curveFallbacks", "standClassifier", "rsycCurveProvenance"))
  expect_identical(oo$objectClass[oo$objectName == "curveFallbacks"], "function")
  pk <- unlist(md$reqdPkgs)
  expect_true("RSYC (== 0.2.0)" %in% pk)
  expect_true("ptompalski/CanadaForestAllometry@953d980d94a61789e693d28b183cdd84bfd001d6" %in% pk)
})
