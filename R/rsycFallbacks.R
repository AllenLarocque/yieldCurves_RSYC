# Fallback order for RSYC curve IDs ("RSYC|<ecodistrict_id>|<LandR speciesCode>"), published
# by the module as sim$curveFallbacks (makeCurveFallbacksRSYC()), for
# integrationSchemas::resolveCurves(fallbacks = ).
#
# The module already publishes a curve for every (ecodistrict) x (species in `species`), each
# from the finest RSYC curve available, down to RSYC's generic curve, converted for that
# species (rsycYieldCurves()). So a curve ID is missing only for a species that was not
# requested (e.g. one that appears later, planted) or an ecodistrict that was not in the study
# area. Its candidates (yield-curve slot spec, RSYC decision 5): the published curves of the
# same ecodistrict whose species is in the same group (coniferous/broadleaf, the crosswalk's
# `group`), alphabetically by curve ID, reason "group". With none present, resolveCurves()
# takes its generic rule.

# parseRsycCurveID(id): list(ecodistrict, species) for an ID of the form
# "RSYC|<ecodistrict>|<species>", else NULL.
parseRsycCurveID <- function(id) {
  p <- strsplit(id, "|", fixed = TRUE)[[1L]]
  if (length(p) != 3L || p[1L] != "RSYC" || any(!nzchar(p))) return(NULL)
  list(ecodistrict = p[2L], species = p[3L])
}

# curveFallbacksRSYC(curveID, available, crosswalk = NULL): candidates for a missing curveID,
# best first, with attribute "reason" (same length): the RSYC curve IDs in `available` of the
# same ecodistrict whose species has the same crosswalk group as curveID's species (the
# species itself left out), sorted. No candidates (character(0)) when curveID is not an RSYC
# ID, when its species is not in the crosswalk or has no group, or when crosswalk is NULL.
#   crosswalk  NULL or the species crosswalk (readRsycCrosswalk(): speciesCode, group); the
#              module passes its own (makeCurveFallbacksRSYC())
curveFallbacksRSYC <- function(curveID, available, crosswalk = NULL) {
  stopifnot(length(curveID) == 1L, !is.na(curveID))
  none <- structure(character(), reason = character())
  p <- parseRsycCurveID(curveID)
  if (is.null(p) || is.null(crosswalk)) return(none)
  grp <- stats::setNames(as.character(crosswalk$group), as.character(crosswalk$speciesCode))
  own <- unname(grp[p$species])
  if (!length(own) || is.na(own)) return(none)
  available <- unique(as.character(available[!is.na(available)]))
  prefix <- paste0("RSYC|", p$ecodistrict, "|")
  same <- available[startsWith(available, prefix)]
  sp <- substring(same, nchar(prefix) + 1L)
  ok <- !grepl("|", sp, fixed = TRUE) & sp != p$species & !is.na(grp[sp]) & grp[sp] == own
  out <- sort(same[ok], method = "radix")
  structure(out, reason = rep("group", length(out)))
}

# makeCurveFallbacksRSYC(crosswalk): the function(curveID, available) the module publishes as
# sim$curveFallbacks: curveFallbacksRSYC() with the module's crosswalk (its speciesCode and
# group). As makeCurveFallbacksFEMIC() in yieldCurves_FEMIC: the crosswalk and a copy of
# curveFallbacksRSYC() (whose environment is a new environment, parent the global environment,
# holding only a copy of parseRsycCurveID()) are written into the function's body, and the
# function's environment is the global environment, so it carries no module or simList
# environment.
makeCurveFallbacksRSYC <- function(crosswalk) {
  cw <- list(speciesCode = as.character(crosswalk$speciesCode), group = as.character(crosswalk$group))
  env <- new.env(parent = globalenv())
  parse <- parseRsycCurveID
  environment(parse) <- env
  assign("parseRsycCurveID", parse, envir = env)
  impl <- curveFallbacksRSYC
  environment(impl) <- env
  fallbacks <- eval(bquote(function(curveID, available) .(impl)(curveID, available, crosswalk = .(cw))))
  environment(fallbacks) <- globalenv()
  attr(fallbacks, "srcref") <- NULL
  fallbacks
}
