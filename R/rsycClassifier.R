# RSYC strata for LandR stands (yield-curve slot spec, section "RSYC provider: design",
# decisions 1 and 4): stratum <ecodistrict_id>|<speciesCode>, curveID
# RSYC|<ecodistrict_id>|<speciesCode>. The ecodistrict is static (R/rsycSite.R); the leading
# species is the inventory's own (standInventory_LandR derives it from the LandR cohorts at
# each build), so a stand's curve follows succession and regeneration.

# makeRsycClassifier(site): a standClassifier for standInventory_LandR
# (standClassifier(standInventory, cohortData, pixelGroupMap); contract and validation in
# standInventory_LandR's applyStandClassifier(), #11). For every inventory row with a
# leadingSpecies:
#   stratum = "<ecodistrict_id>|<leadingSpecies>", curveID = "RSYC|<ecodistrict_id>|<leadingSpecies>",
# per pixel, as makeFemicClassifier() in yieldCurves_FEMIC does with the BEC zone: the
# ecodistrict is the pixel's own cell's in `site` (rsycSiteLayer(), which leaves no cell
# without one), so a pixel group spanning two ecodistricts gets two curveIDs (ws3 splits stands
# by curveID). The species is the inventory's leadingSpecies (not recomputed from cohortData,
# so it cannot drift from the inventory's rule). Rows whose leadingSpecies is NA get NA.
# Stops when pixelGroupMap's geometry (CRS, extent, rows, columns) differs from that of the
# raster `site` was made for (attr(site, "grid")).
#
# The function's environment is a new environment whose parent is the global environment,
# holding only the site vector, its grid and a copy of rsycSameGrid() (its environment reset to
# it), so it carries no module or simList environment.
makeRsycClassifier <- function(site) {
  grid <- attr(site, "grid")
  if (!is.numeric(site) || is.null(grid))
    stop("yieldCurves_RSYC: site must be the integer vector of ecodistrict IDs from ",
         "rsycSiteLayer() (with its \"grid\" attribute)", call. = FALSE)
  site <- as.integer(site)
  if (anyNA(site) || length(site) != grid$nrows * grid$ncols)
    stop("yieldCurves_RSYC: site must have one ecodistrict ID, not NA, per cell of its grid ",
         "(rsycSiteLayer())", call. = FALSE)
  env <- new.env(parent = globalenv())
  env$site <- site
  env$grid <- grid
  fn <- rsycSameGrid
  environment(fn) <- env
  assign("rsycSameGrid", fn, envir = env)
  fn <- rsycGrid
  environment(fn) <- env
  assign("rsycGrid", fn, envir = env)
  classifier <- function(standInventory, cohortData, pixelGroupMap) {
    diff <- rsycSameGrid(grid, pixelGroupMap)
    if (nzchar(diff))
      stop("yieldCurves_RSYC classifier: pixelGroupMap is not on the grid the RSYC ecodistricts ",
           "were rasterised to at init (", diff, "); the site layer was made for another raster",
           call. = FALSE)
    inv <- data.table::copy(data.table::as.data.table(standInventory))
    has <- !is.na(inv$leadingSpecies)
    ed <- site[inv$pixelIndex]
    sp <- as.character(inv$leadingSpecies)
    # as.character: ifelse() on zero rows gives logical(0), and the keys must be character
    inv[, stratum := as.character(ifelse(has, paste0(ed, "|", sp), NA_character_))]
    inv[, curveID := as.character(ifelse(has, paste0("RSYC|", ed, "|", sp), NA_character_))]
    inv[]
  }
  environment(classifier) <- env
  classifier
}
