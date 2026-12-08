# RSYC strata for LandR stands (yield-curve slot spec, section "RSYC provider: design",
# decisions 1 and 4): stratum <ecodistrict_id>|<speciesCode>, curveID
# RSYC|<ecodistrict_id>|<speciesCode>. The ecodistrict is static (R/rsycSite.R); the leading
# species comes from the stand's LandR cohorts at each classification, so a stand's curve
# follows succession and regeneration.

# rsycLeadingSpecies(cohortData): the leading species of each pixel group, the one with the
# largest summed B (ties: the first species code in C-locale order, not the factor's level
# order, as standInventory_LandR picks its leadingSpecies); NA for a pixel group with no B
# (sum 0). Returns data.table(pixelGroup, speciesCode), one row per pixel group, by pixelGroup.
rsycLeadingSpecies <- function(cohortData) {
  cd <- data.table::as.data.table(cohortData)
  miss <- setdiff(c("pixelGroup", "speciesCode", "B"), names(cd))
  if (length(miss))
    stop("yieldCurves_RSYC: cohortData lacks column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  cd <- cd[, list(pixelGroup = as.integer(pixelGroup), speciesCode = as.character(speciesCode),
                  B = as.numeric(B))]
  if (anyNA(cd$B)) stop("yieldCurves_RSYC: NA in cohortData B", call. = FALSE)
  sp <- cd[, list(B = sum(B)), by = c("pixelGroup", "speciesCode")]
  data.table::setorderv(sp, c("pixelGroup", "B", "speciesCode"), c(1L, -1L, 1L))
  out <- sp[, list(speciesCode = if (B[1L] > 0) speciesCode[1L] else NA_character_), by = "pixelGroup"]
  out[]
}

# makeRsycClassifier(site): a standClassifier for standInventory_LandR
# (standClassifier(standInventory, cohortData, pixelGroupMap); contract and validation in
# standInventory_LandR's applyStandClassifier(), #11). For every inventory row with a
# leadingSpecies:
#   stratum = "<ecodistrict_id>|<speciesCode>", curveID = "RSYC|<ecodistrict_id>|<speciesCode>",
# where the ecodistrict is that of the stand (standID): the most common ecodistrict over its
# pixels in `site` (rsycSiteLayer(); ties: the smaller ID), and speciesCode is the leading
# species of the pixel's group (rsycLeadingSpecies() of the current cohortData). Rows whose
# leadingSpecies is NA get NA. A pixel with no ecodistrict in `site` (it had no data at init)
# takes attr(site, "default") (else the most common ID of `site`), with a message when their
# number changes. Stops when pixelGroupMap has another number of cells than `site`, or when a
# pixel has a leading species in the inventory but no biomass in cohortData.
#
# The function's environment is a new environment whose parent is the global environment,
# holding only the site vector, its default, a message counter and copies of the two helpers
# it calls (their environments reset to it), so it carries no module or simList environment.
makeRsycClassifier <- function(site) {
  if (!is.numeric(site))
    stop("yieldCurves_RSYC: site must be an integer vector of ecodistrict IDs (rsycSiteLayer())",
         call. = FALSE)
  default <- attr(site, "default")
  site <- as.integer(site)
  if (all(is.na(site)))
    stop("yieldCurves_RSYC: no cell of the site layer has an RSYC ecodistrict", call. = FALSE)
  env <- new.env(parent = globalenv())
  env$site <- site
  env$default <- if (is.null(default) || is.na(default[1L])) rsycMode(site) else as.integer(default[1L])
  env$reported <- NA_integer_
  for (h in c("rsycLeadingSpecies", "rsycMode")) {
    fn <- get(h, mode = "function")
    environment(fn) <- env
    assign(h, fn, envir = env)
  }
  classifier <- function(standInventory, cohortData, pixelGroupMap) {
    if (terra::ncell(pixelGroupMap) != length(site))
      stop("yieldCurves_RSYC classifier: pixelGroupMap has ", terra::ncell(pixelGroupMap),
           " cells but the site layer has ", length(site), "; it was made for another raster",
           call. = FALSE)
    inv <- data.table::copy(data.table::as.data.table(standInventory))
    px <- inv$pixelIndex
    has <- !is.na(inv$leadingSpecies)
    ed <- site[px]
    fill <- has & is.na(ed)
    if (any(fill)) {
      ed[fill] <- default
      if (!identical(reported, sum(fill))) {
        message("yieldCurves_RSYC: ", sum(fill), " pixel(s) had no RSYC ecodistrict at init ",
                "(no data then); given the study area's most common ecodistrict, ", default)
        reported <<- sum(fill)
      }
    }
    # the stand's ecodistrict: the mode over its pixels
    stand <- data.table::data.table(standID = inv$standID, ed = ed)
    standEd <- stand[, list(ed = rsycMode(ed)), by = "standID"]
    ed <- standEd$ed[match(inv$standID, standEd$standID)]
    # the leading species of each pixel's group
    pg <- as.integer(terra::values(pixelGroupMap, mat = FALSE)[px])
    lead <- rsycLeadingSpecies(cohortData)
    sp <- lead$speciesCode[match(pg, lead$pixelGroup)]
    if (any(has & is.na(sp)))
      stop("yieldCurves_RSYC classifier: ", sum(has & is.na(sp)), " pixel(s) have a leading ",
           "species in the inventory but no biomass in cohortData", call. = FALSE)
    # as.character: ifelse() on zero rows gives logical(0), and the keys must be character
    inv[, stratum := as.character(ifelse(has, paste0(ed, "|", sp), NA_character_))]
    inv[, curveID := as.character(ifelse(has, paste0("RSYC|", ed, "|", sp), NA_character_))]
    inv[]
  }
  environment(classifier) <- env
  classifier
}
