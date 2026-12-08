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
         ", not the pinned ", sha256, " (release ecostrat-v2). If a shared input folder is set ",
         "(reproducible.inputPaths), this file is a link to the copy there: that shared copy ",
         "must be replaced, by the owner of the folder; otherwise delete this file so that it ",
         "is downloaded again", call. = FALSE)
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
# ecodistrict_id; stops when the column is missing, holds NA or a value that is not a whole
# number, or names an ecodistrict on more than one row (the largest-overlap rule counts each
# row on its own, so a split ecodistrict could lose cells it holds most of).
rsycCheckEcodistricts <- function(v) {
  if (!inherits(v, "SpatVector")) v <- terra::vect(v)
  idc <- rsycEcodistrictIdCol()
  if (!idc %in% names(v))
    stop("yieldCurves_RSYC: the ecodistrict polygons lack column ", idc, call. = FALSE)
  raw <- v[[idc, drop = TRUE]]
  # numbers are checked as they are (as.character() would round e.g. 962 + 2^-43 to "962");
  # text is parsed first
  num <- if (is.numeric(raw)) as.numeric(raw) else suppressWarnings(as.numeric(as.character(raw)))
  if (anyNA(num) || any(abs(num - round(num)) > 0) || any(abs(num) > .Machine$integer.max))
    stop("yieldCurves_RSYC: the ecodistrict polygons have NA or non-whole-number ", idc,
         " values", call. = FALSE)
  id <- as.integer(num)
  dup <- unique(id[duplicated(id)])
  if (length(dup))
    stop("yieldCurves_RSYC: the ecodistrict polygons list ", idc, " on more than one row (make ",
         "each ecodistrict one, multipart, polygon): ", paste(sort(dup), collapse = ", "),
         call. = FALSE)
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
# in no polygon are left out, so a cell partly covered takes the polygon covering it). Overlap
# is counted in sub-cells, each sub-cell going to the polygon holding its centre, so:
# - equal sub-cell counts go to the smaller ecodistrict_id (the rows are ordered by ID, and
#   terra's modal aggregation returns the lowest of tied values; pinned by a test);
# - a sub-cell whose centre lies exactly on the edge between two polygons goes to one of them as
#   terra::rasterize() decides, not by ID. An equal-area split through sub-cell centres is
#   therefore not a tie: with fact = 5, a cell split down its middle gives 15 sub-cells to one
#   side and 10 to the other (final review, Codex). Real boundaries rarely pass exactly through
#   sub-cell centres.
# Only the polygons intersecting the raster's extent are kept, then projected to the raster's CRS.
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
# geometry (CRS, extent, dimensions) and the polygons, not the pixel-group values. The polygons'
# CRS is passed on its own (ecodistrictsCrs, WKT), only for the cache key: the digest of a
# SpatVector covers its coordinates and attributes but not its CRS (final review, Codex).
rsycEcodistrictsFromGeometry <- function(crs, extent, nrows, ncols, ecodistricts, fact,
                                         ecodistrictsCrs = NULL) {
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

# rsycGrid(r): the geometry of raster r (CRS as WKT, extent, rows, columns), to compare later
# rasters with (rsycSameGrid()).
rsycGrid <- function(r) list(crs = terra::crs(r), extent = as.vector(terra::ext(r)),
                             nrows = terra::nrow(r), ncols = terra::ncol(r))

# rsycSameGrid(grid, r): "" when raster r has the geometry `grid` (rsycGrid()), else a
# description of the first difference.
rsycSameGrid <- function(grid, r) {
  g <- rsycGrid(r)
  if (g$nrows != grid$nrows || g$ncols != grid$ncols)
    return(sprintf("%d x %d cells, not %d x %d", g$nrows, g$ncols, grid$nrows, grid$ncols))
  # tolerance: floating-point noise relative to the cell size (not the raster's span, which
  # would let a large raster shift by metres)
  res <- min((grid$extent[2] - grid$extent[1]) / grid$ncols, (grid$extent[4] - grid$extent[3]) / grid$nrows)
  tol <- 1e-6 * res
  if (any(abs(g$extent - grid$extent) > tol))
    return(paste0("extent ", paste(format(g$extent, digits = 10), collapse = ", "), ", not ",
                  paste(format(grid$extent, digits = 10), collapse = ", ")))
  if (!identical(g$crs, grid$crs) &&
      !isTRUE(tryCatch(terra::same.crs(g$crs, grid$crs), error = function(e) FALSE)))
    return("another CRS")
  ""
}

# rsycSiteLayer(pixelGroupMap, ecodistricts, fact = 5L, useCache = TRUE, cachePath = NULL,
#               cacheExtra = NULL):
# the RSYC ecodistrict (integer ecodistrict_id) of each cell of pixelGroupMap, by largest
# overlap (rsycRasteriseEcodistricts(), `fact` x `fact` sub-cells). Cells with data (non-NA
# pixel group) in no ecodistrict (an ecozone RSYC does not cover, edge cells; Review Focus 2)
# take the most common ecodistrict over the cells with data (ties: the smaller ID), with a
# message giving their number. Curves are built only for the ecodistricts of cells with data
# (rsycSiteIDs()), so a cell without data keeps its own ecodistrict when that ecodistrict holds
# at least one cell with data, and otherwise (in no polygon, or in an ecodistrict without a
# cell with data) takes the same default: a cell that gains data later always has an
# ecodistrict with curves. Stops when no cell with data lies in an ecodistrict. The
# rasterisation is cached (reproducible::Cache, keyed on the raster's geometry, the polygons
# and their CRS, `fact` and `cacheExtra` (the module passes its version), not the pixel-group
# values) in `cachePath` (default: reproducible's cache path option) unless useCache is FALSE.
# Returns an integer vector without NA, one element per cell, with attributes "default" (the ID
# given to the cells above) and "grid" (rsycGrid() of pixelGroupMap, checked by the classifier).
rsycSiteLayer <- function(pixelGroupMap, ecodistricts, fact = 5L, useCache = TRUE, cachePath = NULL,
                          cacheExtra = NULL) {
  if (!inherits(pixelGroupMap, "SpatRaster"))
    stop("yieldCurves_RSYC: pixelGroupMap must be a SpatRaster, got ", class(pixelGroupMap)[1],
         call. = FALSE)
  ecodistricts <- rsycCheckEcodistricts(ecodistricts)
  args <- list(crs = terra::crs(pixelGroupMap), extent = as.vector(terra::ext(pixelGroupMap)),
               nrows = terra::nrow(pixelGroupMap), ncols = terra::ncol(pixelGroupMap),
               ecodistricts = ecodistricts, fact = as.integer(fact))
  id <- if (isTRUE(useCache)) {
    args$ecodistrictsCrs <- terra::crs(ecodistricts)  # WKT; not in the SpatVector's digest
    cargs <- c(list(rsycEcodistrictsFromGeometry), args,
               list(.functionName = "rsycSiteLayer",
                    .cacheExtra = c("largest overlap, modal sub-cells", "ecodistrict_id",
                                    as.character(cacheExtra))))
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
  if (any(fill))
    message("yieldCurves_RSYC: ", sum(fill), " cell(s) of pixelGroupMap lie in no RSYC ",
            "ecodistrict; given the study area's most common ecodistrict, ", default)
  # cells without data: their own ecodistrict if it has curves (a cell with data), else the default
  keep <- !data & !is.na(id) & id %in% unique(id[data])
  id[fill | (!data & !keep)] <- default
  attr(id, "default") <- default
  attr(id, "grid") <- rsycGrid(pixelGroupMap)
  id
}

# rsycSiteIDs(site, pixelGroupMap): the distinct ecodistricts of the cells with data, sorted:
# the ecodistricts the module builds curves for.
rsycSiteIDs <- function(site, pixelGroupMap) {
  ids <- as.integer(site)[rsycDataCells(pixelGroupMap)]
  sort(unique(ids[!is.na(ids)]))
}
