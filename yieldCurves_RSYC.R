defineModule(sim, list(
  name = "yieldCurves_RSYC",
  description = paste(
    "Yield-curve provider from RSYC, the national remote-sensing yield curves for Canada",
    "(Tompalski et al.; CRAN package RSYC, national curves only): one curve for every",
    "(RSYC ecodistrict in the study area) x (LandR species), each from the finest RSYC curve",
    "available (the species at ecodistrict, ecoregion, ecoprovince, ecozone; then its group",
    "curve, coniferous or broadleaf; then the generic curve), held flat after holdAfterAge,",
    "in the shared yieldCurves table of integrationSchemas (curveID",
    "RSYC|<ecodistrict_id>|<speciesCode>; biomass = RSYC aboveground biomass, volumeTotal =",
    "RSYC total volume, volume = merchantable volume by Boudewyn et al. (2007) Appendix 6",
    "Table 14 through CanadaForestAllometry). Also publishes the RSYC model behind each curve",
    "(rsycCurveProvenance), a fallback rule for missing curves (curveFallbacks) and a stand",
    "classifier for standInventory_LandR (standClassifier)."
  ),
  keywords = c("yield curves", "RSYC", "remote sensing", "harvest planning", "Canada"),
  authors = c(
    person(c("Allen"), "Larocque", role = c("aut", "cre"),
           email = "38874024+AllenLarocque@users.noreply.github.com")
  ),
  childModules = character(0),
  version = list(yieldCurves_RSYC = "0.2.1"),
  spatialExtent = terra::ext(rep(0, 4)),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md"),
  reqdPkgs = list("data.table", "digest", "reproducible", "SpaDES.core", "terra", "RSYC (== 0.2.0)",
                  "ptompalski/CanadaForestAllometry@953d980d94a61789e693d28b183cdd84bfd001d6",
                  "AllenLarocque/integrationSchemas@10e542c34c326820d4dd20d374f117730c82744a (>= 0.5.0)"),
  parameters = bindrows(
    defineParameter("jurisdiction", "character", "BC", NA, NA,
                    paste("Jurisdiction (province or territory code) whose rows of Boudewyn et",
                          "al. (2007) Appendix 6 Table 14 convert RSYC total volume to",
                          "merchantable volume, as boudewynJurisdiction in",
                          "biomass_yieldTablesWS3. Where the table has no row for a",
                          "(jurisdiction, ecozone, genus), the generic genus of the species'",
                          "group (GENC, GENH) converts instead, recorded in the provenance and",
                          "`conversion`; init stops naming the combinations whose generic row",
                          "is missing too.")),
    defineParameter("maxCurveAge", "integer", 300L, 0L, NA,
                    paste("Oldest age of the curves: each curve has one row per age",
                          "0..maxCurveAge (as maxSimAge in biomass_yieldTablesWS3).")),
    defineParameter("holdAfterAge", "integer", 150L, 0L, NA,
                    paste("Ages beyond holdAfterAge take the value at holdAfterAge (RSYC's",
                          "curves are fitted for ages 1-150, and their decline term would",
                          "otherwise lower the yield of old stands).")),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    paste("Should caching of events or .inputObjects be used? FALSE: init",
                          "returns functions (curveFallbacks, standClassifier), which are not",
                          "cached; it caches the ecodistrict rasterisation and the curves itself",
                          "(reproducible::Cache, cachePath)."))
  ),
  inputObjects = bindrows(
    expectsInput("pixelGroupMap", "SpatRaster",
                 desc = paste("LandR pixel groups. At init, its geometry gives each cell's RSYC",
                              "ecodistrict (largest overlap), and its cells with data (non-NA) give",
                              "the ecodistricts to build curves for; the classifier is called with",
                              "the current map."),
                 sourceURL = NA),
    expectsInput("species", "data.table",
                 desc = paste("LandR species table (column speciesCode): one curve is built for",
                              "each of its species in each ecodistrict of the study area. Each",
                              "must be in data/speciesCrosswalk.csv."),
                 sourceURL = NA),
    expectsInput("rsycEcodistricts", "SpatVector",
                 desc = paste("RSYC's ecodistrict polygons (column ecodistrict_id), the layer",
                              "\"ecodistricts\" of RSYC_ecostrat.gpkg (release ecostrat-v2,",
                              "EPSG:3978). When not supplied, .inputObjects reads it with",
                              "prepInputs() from sourceURL into inputPath(sim), checking the",
                              "pinned SHA-256 (rsycPrepEcodistricts())."),
                 sourceURL = "https://github.com/ptompalski/RSYC/releases/download/ecostrat-v2/RSYC_ecostrat.gpkg")
  ),
  outputObjects = bindrows(
    createsOutput("yieldCurves", "data.table",
                  desc = paste("RSYC yield curves (integrationSchemas::yieldCurvesColumns()), one",
                               "row per curve and age 0..maxCurveAge, curveID",
                               "RSYC|<ecodistrict_id>|<speciesCode>: biomass = RSYC aboveground",
                               "biomass (Mg/ha), volumeTotal = RSYC total volume (m3/ha), volume =",
                               "merchantable volume (m3/ha; Boudewyn Table 14, 0 below its volmin),",
                               "native \"volumeTotal\" (rsycYieldCurves()).")),
    createsOutput("rsycCurveProvenance", "data.table",
                  desc = paste("The RSYC model behind each curve: curveID, response (\"agb\",",
                               "\"volume\"), model_id, strata_level used, step (\"species\",",
                               "\"group\", \"generic\") and conversionGenus (the Boudewyn Table 14",
                               "genus the volume was converted with: GENC/GENH where the table",
                               "has no row for the curve's genus; NA on agb rows).")),
    createsOutput("curveFallbacks", "function",
                  desc = paste("function(curveID, available) (makeCurveFallbacksRSYC()): candidate",
                               "curves for a missing curveID, best first: the curves of the same",
                               "ecodistrict whose species is in the same group (coniferous or",
                               "broadleaf), alphabetically; for",
                               "integrationSchemas::resolveCurves(fallbacks = ), whose generic",
                               "rule follows.")),
    createsOutput("standClassifier", "function",
                  desc = paste("standClassifier(standInventory, cohortData, pixelGroupMap) for",
                               "standInventory_LandR: fills stratum <ecodistrict_id>|<speciesCode>",
                               "and curveID RSYC|<ecodistrict_id>|<speciesCode> from each pixel's own",
                               "RSYC ecodistrict and the inventory's leadingSpecies",
                               "(makeRsycClassifier())."))
  )
))

doEvent.yieldCurves_RSYC <- function(sim, eventTime, eventType) {
  switch(
    eventType,
    init = {
      sim <- InitRSYC(sim)
    },
    warning(noEventWarning(sim))
  )
  return(invisible(sim))
}

InitRSYC <- function(sim) {
  ## init runs at priority 1 (.first()), before standInventory_LandR's first build
  ## (inventoryPriority, default 2), and the module order puts this module first because
  ## standInventory_LandR expects the standClassifier created here.
  if (is.null(sim$pixelGroupMap))
    stop("yieldCurves_RSYC: pixelGroupMap is needed at init to find the study area's RSYC ecodistricts")
  if (is.null(sim$species) || is.null(sim$species$speciesCode))
    stop("yieldCurves_RSYC: species (LandR species table with speciesCode) is needed at init ",
         "to build the curves")
  if (is.null(sim$rsycEcodistricts))
    stop("yieldCurves_RSYC: rsycEcodistricts is needed at init")
  ## this module's folder: the module path may hold several folders (moduleDir(), R/moduleDir.R)
  crosswalk <- readRsycCrosswalk(file.path(moduleDir(modulePath(sim), currentModule(sim)), "data",
                                           "speciesCrosswalk.csv"))
  modVersion <- paste("yieldCurves_RSYC",
                      as.character(moduleMetadata(sim, currentModule(sim))$version))
  site <- rsycSiteLayer(sim$pixelGroupMap, sim$rsycEcodistricts, cachePath = cachePath(sim),
                        cacheExtra = modVersion)
  ids <- rsycSiteIDs(site, sim$pixelGroupMap)
  spp <- sort(unique(as.character(sim$species$speciesCode)), method = "radix")
  res <- reproducible::Cache(
    rsycYieldCurves, ecodistrictIDs = ids, speciesCode = spp, crosswalk = crosswalk,
    jurisdiction = P(sim)$jurisdiction, maxCurveAge = P(sim)$maxCurveAge,
    holdAfterAge = P(sim)$holdAfterAge, cachePath = cachePath(sim),
    .functionName = "rsycYieldCurves",
    .cacheExtra = rsycCurveCacheKey(modVersion))  # CanadaForestAllometry by commit, as `conversion`
  sim$yieldCurves <- res$yieldCurves
  sim$rsycCurveProvenance <- res$provenance
  dir.create(outputPath(sim), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(res$provenance, file.path(outputPath(sim), "rsycCurveProvenance.csv"), na = "NA")
  sim$curveFallbacks <- makeCurveFallbacksRSYC(crosswalk)
  sim$standClassifier <- makeRsycClassifier(site)
  invisible(sim)
}

.inputObjects <- function(sim) {
  if (!suppliedElsewhere("rsycEcodistricts", sim))
    sim$rsycEcodistricts <- rsycPrepEcodistricts(destinationPath = inputPath(sim))
  invisible(sim)
}
