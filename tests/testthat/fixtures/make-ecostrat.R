# Builds fixtures/ecostrat_toy.gpkg: a stand-in for RSYC's RSYC_ecostrat.gpkg (release
# ecostrat-v2) with the same layer name ("ecodistricts"), ID column (ecodistrict_id, integer)
# and CRS (EPSG:3978), holding three toy polygons that carry real BC ecodistrict IDs of
# RSYC::RSYC_models (so the module can build their curves), over a 400 m x 400 m square
# (x 1e6..1e6+400, y 1e6..1e6+400; 100 m cells in toyRaster(), helper-rsyc.R):
#   962   west half (x 0-200, all rows): 8 cells
#   981   south-east quarter (x 200-400, y 0-200): 4 cells
#   1000  x 200-300, y 200-400: 2 cells
# The cells at x 300-400, y 200-400 (cells 4 and 8) lie in no polygon.
# Run from the module folder: Rscript tests/testthat/fixtures/make-ecostrat.R
x0 <- 1e6; y0 <- 1e6
sq <- function(xa, xb, ya, yb)
  sprintf("POLYGON ((%1$s %3$s, %2$s %3$s, %2$s %4$s, %1$s %4$s, %1$s %3$s))",
          format(x0 + xa, scientific = FALSE), format(x0 + xb, scientific = FALSE),
          format(y0 + ya, scientific = FALSE), format(y0 + yb, scientific = FALSE))
v <- terra::vect(c(sq(0, 200, 0, 400), sq(200, 400, 0, 200), sq(200, 300, 200, 400)),
                 crs = "EPSG:3978")
v$parameter_level <- "ecodistrict"
v$ecozone_id <- 14L
v$ecodistrict_id <- c(962L, 981L, 1000L)
out <- file.path("tests", "testthat", "fixtures", "ecostrat_toy.gpkg")
unlink(out)
terra::writeVector(v, out, filetype = "GPKG", layer = "ecodistricts")
