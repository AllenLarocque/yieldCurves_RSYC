# RSYC ecodistricts per cell of pixelGroupMap (yield-curve slot spec, section "RSYC provider:
# design", decision 1): the static half of the stand's RSYC stratum. The boundaries are the
# ecodistrict layer of RSYC's RSYC_ecostrat.gpkg (release ecostrat-v2), read once through
# prepInputs() and rasterised to pixelGroupMap by largest overlap; the leading species, the
# dynamic half, comes from LandR's cohorts at each classification (R/rsycClassifier.R).

# The pinned boundary file: URL, SHA-256 and ID column. The layer ("ecodistricts") and the
# column were read from the file itself with sf::st_layers() on 2026-12-07: layers ecozones,
# ecoprovinces, ecoregions and ecodistricts; 672 ecodistricts, ecodistrict_id integer (the same
# 672 IDs as RSYC::RSYC_models' national ecodistrict rows), EPSG:3978.
rsycEcostratUrl <- function()
  "https://github.com/ptompalski/RSYC/releases/download/ecostrat-v2/RSYC_ecostrat.gpkg"
rsycEcostratSha256 <- function() "e425818f3c1db682f21a6eec6bebf4397761db46b08b13b8c4d3c780dc0d87a4"
rsycEcodistrictIdCol <- function() "ecodistrict_id"

# rsycCheckSha256(file, sha256 = rsycEcostratSha256()): stops unless `file` has that SHA-256,
# naming both.
rsycCheckSha256 <- function(file, sha256 = rsycEcostratSha256()) {
  got <- digest::digest(file = file, algo = "sha256")
  if (!identical(got, sha256))
    stop("yieldCurves_RSYC: the RSYC boundary file ", file, " has SHA-256 ", got,
         ", not the pinned ", sha256, " (release ecostrat-v2); delete it to download it again",
         call. = FALSE)
  invisible(TRUE)
}

# rsycPrepEcodistricts(destinationPath, sha256 = rsycEcostratSha256()): RSYC's ecodistrict
# polygons (layer "ecodistricts" of RSYC_ecostrat.gpkg), as a SpatVector, through
# reproducible::prepInputs() of the pinned release asset (downloaded into destinationPath, or
# found there or in reproducible's shared input folder), then the file in destinationPath is
# checked against the pinned SHA-256 (rsycCheckSha256(); reproducible's own checksums are not
# SHA-256). The layer name is written into the `fun` call as a literal: prepInputs() evaluates
# the call in its own environment, where only `targetFile` is defined.
rsycPrepEcodistricts <- function(destinationPath, sha256 = rsycEcostratSha256()) {
  v <- reproducible::prepInputs(
    url = rsycEcostratUrl(),
    targetFile = "RSYC_ecostrat.gpkg",
    destinationPath = destinationPath,
    fun = quote(terra::vect(targetFile, layer = "ecodistricts"))
  )
  rsycCheckSha256(file.path(destinationPath, "RSYC_ecostrat.gpkg"), sha256)
  if (!inherits(v, "SpatVector")) v <- terra::vect(v)
  v
}

# rsycCheckEcodistricts(v): v (SpatVector or sf) as a SpatVector with one integer column,
# ecodistrict_id; stops when the column is missing or holds NA.
rsycCheckEcodistricts <- function(v) {
  if (!inherits(v, "SpatVector")) v <- terra::vect(v)
  idc <- rsycEcodistrictIdCol()
  if (!idc %in% names(v))
    stop("yieldCurves_RSYC: the ecodistrict polygons lack column ", idc, call. = FALSE)
  id <- suppressWarnings(as.integer(v[[idc, drop = TRUE]]))
  if (anyNA(id))
    stop("yieldCurves_RSYC: the ecodistrict polygons have NA or non-integer ", idc, call. = FALSE)
  out <- v[, idc]
  terra::values(out) <- data.frame(ecodistrict_id = id)
  out
}

# rsycRasteriseEcodistricts(v, rasterToMatch, fact = 5L): the ecodistrict_id of each cell of
# rasterToMatch (integer, NA for cells in no polygon), each cell taking the polygon with the
# largest overlap. Copied from femicRasteriseSite() in yieldCurves_FEMIC (R/femicSite.R): the
# polygons are rasterised (by sub-cell centre) on a grid `fact` times finer in each direction
# (default 5: 25 sub-cells per cell, terra::disagg), and each cell takes the polygon covering
# most of its sub-cells (terra::aggregate, fun = "modal", on the polygon's row number; sub-cells
# in no polygon are left out, so a cell partly covered takes the polygon covering it; ties go to
# the polygon listed first, here the smaller ecodistrict_id). Only the polygons intersecting the
# raster's extent are kept, then projected to the raster's CRS.
rsycRasteriseEcodistricts <- function(v, rasterToMatch, fact = 5L) {
  v <- rsycCheckEcodistricts(v)
  tmpl <- terra::rast(rasterToMatch)  # geometry only
  n <- terra::ncell(tmpl)
  if (!nzchar(terra::crs(v)))
    stop("yieldCurves_RSYC: the ecodistrict polygons have no CRS", call. = FALSE)
  # the raster's extent in the polygons' CRS, edges densified so they follow its curved edges
  # (as femicAOI() in yieldCurves_FEMIC)
  e <- terra::ext(tmpl)
  aoi <- terra::as.polygons(e, crs = terra::crs(tmpl))
  aoi <- terra::densify(aoi, interval = min(e$xmax - e$xmin, e$ymax - e$ymin) / 200,
                        equalize = TRUE, flat = TRUE)
  if (!terra::same.crs(aoi, v)) aoi <- terra::project(aoi, terra::crs(v))
  v <- v[terra::is.related(v, aoi, "intersects")]
  if (nrow(v) == 0L) return(rep(NA_integer_, n))
  if (!terra::same.crs(v, tmpl)) v <- terra::project(v, terra::crs(tmpl))
  v <- v[order(v$ecodistrict_id, method = "radix")]
  v$rsycRow <- seq_len(nrow(v))
  fine <- terra::disagg(tmpl, fact = fact)
  rowFine <- terra::rasterize(v, fine, field = "rsycRow", touches = FALSE)
  rowCell <- terra::aggregate(rowFine, fact = fact, fun = "modal", na.rm = TRUE)
  idx <- as.integer(terra::values(rowCell, mat = FALSE))
  if (length(idx) != n) stop("yieldCurves_RSYC: ecodistrict rasterisation changed the cell count")
  v$ecodistrict_id[idx]
}

# Ecodistrict IDs of a raster geometry, given as plain values so that the cache key is the
# geometry (CRS, extent, dimensions) and the polygons, not the pixel-group values.
rsycEcodistrictsFromGeometry <- function(crs, extent, nrows, ncols, ecodistricts, fact) {
  r <- terra::rast(nrows = nrows, ncols = ncols, extent = terra::ext(extent), crs = crs)
  rsycRasteriseEcodistricts(ecodistricts, r, fact = fact)
}

# The cells of pixelGroupMap with data (not NA; all cells of a raster without values).
rsycDataCells <- function(pixelGroupMap) {
  if (!terra::hasValues(pixelGroupMap)) return(rep(TRUE, terra::ncell(pixelGroupMap)))
  !is.na(terra::values(pixelGroupMap, mat = FALSE))
}

# rsycMode(x): the most common value of integer x, NAs left out; ties go to the smallest; NA
# when x has no value.
rsycMode <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_integer_)
  u <- sort(unique(x))
  u[which.max(tabulate(match(x, u)))]  # which.max takes the first maximum: the smallest value
}

# rsycSiteLayer(pixelGroupMap, ecodistricts, fact = 5L, useCache = TRUE, cachePath = NULL):
# the RSYC ecodistrict (integer ecodistrict_id) of each cell of pixelGroupMap, by largest
# overlap (rsycRasteriseEcodistricts(), `fact` x `fact` sub-cells). Cells with data (non-NA
# pixel group) in no ecodistrict (an ecozone RSYC does not cover, edge cells; Review Focus 2)
# take the most common ecodistrict over the cells with data (ties: the smallest ID), with a
# message giving their number. Cells without data keep their polygon's ID or NA. Stops when no
# cell with data lies in an ecodistrict. The rasterisation is cached (reproducible::Cache,
# keyed on the raster's geometry, the polygons and `fact`, not the pixel-group values) in
# `cachePath` (default: reproducible's cache path option) unless useCache is FALSE.
# Returns an integer vector, one element per cell, with attribute "default" (the ID given to
# the cells with data in no ecodistrict).
rsycSiteLayer <- function(pixelGroupMap, ecodistricts, fact = 5L, useCache = TRUE, cachePath = NULL) {
  if (!inherits(pixelGroupMap, "SpatRaster"))
    stop("yieldCurves_RSYC: pixelGroupMap must be a SpatRaster, got ", class(pixelGroupMap)[1],
         call. = FALSE)
  ecodistricts <- rsycCheckEcodistricts(ecodistricts)
  args <- list(crs = terra::crs(pixelGroupMap), extent = as.vector(terra::ext(pixelGroupMap)),
               nrows = terra::nrow(pixelGroupMap), ncols = terra::ncol(pixelGroupMap),
               ecodistricts = ecodistricts, fact = as.integer(fact))
  id <- if (isTRUE(useCache)) {
    cargs <- c(list(rsycEcodistrictsFromGeometry), args,
               list(.functionName = "rsycSiteLayer",
                    .cacheExtra = c("largest overlap, modal sub-cells", "ecodistrict_id")))
    if (!is.null(cachePath)) cargs$cachePath <- cachePath
    as.integer(do.call(reproducible::Cache, cargs))  # without Cache's attributes
  } else {
    do.call(rsycEcodistrictsFromGeometry, args)
  }
  data <- rsycDataCells(pixelGroupMap)
  default <- rsycMode(id[data])
  if (is.na(default))
    stop("yieldCurves_RSYC: no cell of pixelGroupMap with data lies in an RSYC ecodistrict; ",
         "the study area must overlap RSYC's forested ecozones", call. = FALSE)
  fill <- data & is.na(id)
  if (any(fill)) {
    id[fill] <- default
    message("yieldCurves_RSYC: ", sum(fill), " cell(s) of pixelGroupMap lie in no RSYC ",
            "ecodistrict; given the study area's most common ecodistrict, ", default)
  }
  attr(id, "default") <- default
  id
}

# rsycSiteIDs(site, pixelGroupMap): the distinct ecodistricts of the cells with data, sorted:
# the ecodistricts the module builds curves for.
rsycSiteIDs <- function(site, pixelGroupMap) {
  ids <- as.integer(site)[rsycDataCells(pixelGroupMap)]
  sort(unique(ids[!is.na(ids)]))
}
