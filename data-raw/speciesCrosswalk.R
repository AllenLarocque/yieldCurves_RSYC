# Builds data/speciesCrosswalk.csv (LandR species code -> RSYC species code and group).
# Run once from the module folder, with LandR and RSYC installed:
#   Rscript data-raw/speciesCrosswalk.R
#
# - speciesCode: every LandR code in LandR::sppEquivalencies_CA (rows with a blank code dropped).
# - rsycSpecies: the code's NFI code (first non-blank NFI value of its rows, in table order;
#   "ABIE_LAS" -> "ABIE.LAS", upper case, first two "_"-separated tokens), kept only when it is
#   one of RSYC's species codes (RSYC::RSYC_models$species), else blank. Hybrids by hand:
#   Pice_eng_gla -> PICE.GLA (yield-curve slot spec, RSYC decision 3; its NFI code
#   PICE_ENG_GLA would give PICE.ENG).
# - group: RSYC's group curve for the code's LandR Type: "coniferous" (Conifer) or "broadleaf"
#   (Deciduous), blank when the Type is blank (first non-blank Type of the code's rows).
library(data.table)

handMapped <- c(Pice_eng_gla = "PICE.GLA")

eq <- as.data.table(LandR::sppEquivalencies_CA)[nzchar(LandR), list(LandR, NFI, Type)]
firstNonBlank <- function(x) {
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x)) x[[1L]] else NA_character_
}
cw <- eq[, list(nfi = firstNonBlank(NFI), type = firstNonBlank(Type)), by = list(speciesCode = LandR)]
nfiToRsyc <- function(nfi) {
  tok <- strsplit(toupper(nfi), "_", fixed = TRUE)
  vapply(tok, function(t) if (length(t) >= 2L && !anyNA(t)) paste(t[1:2], collapse = ".") else NA_character_,
         character(1L))
}
rsycCodes <- unique(RSYC::RSYC_models$species)
cw[, rsycSpecies := nfiToRsyc(nfi)]
cw[!rsycSpecies %in% rsycCodes, rsycSpecies := NA_character_]
cw[speciesCode %in% names(handMapped), rsycSpecies := handMapped[speciesCode]]
stopifnot(all(cw$rsycSpecies %in% c(rsycCodes, NA)))
cw[, group := c(Conifer = "coniferous", Deciduous = "broadleaf")[type]]
# the genus the module uses for Table 14 is the code's first token in upper case: check it agrees
# with the NFI genus wherever the code has an NFI code
g <- cw[!is.na(nfi), toupper(sub("_.*", "", speciesCode)) == sub("_.*", "", toupper(nfi))]
stopifnot(all(g))
setorderv(cw, "speciesCode")
fwrite(cw[, list(speciesCode, rsycSpecies, group)], file.path("data", "speciesCrosswalk.csv"), na = "")
