# RSYC national yield curves -> yieldCurves.
#
# RSYC (CRAN, Tompalski et al.) publishes one table, RSYC::RSYC_models: one row per curve
# b1 * exp(-b4 * age) * (1 - exp(-b2 * age))^b3, for response "agb" (Mg/ha) or "volume" (total
# stem volume, m3/ha), by species (NFI codes such as "PICE.MAR", plus the groups "coniferous",
# "broadleaf" and "generic") and stratum (strata_level ecozone, ecoprovince, ecoregion,
# ecodistrict, or tile), fitted nationally (scale "national") or regionally. The functions here
# pick, for each (ecodistrict, LandR species), the finest national curve along RSYC's stratum
# hierarchy, evaluate it by age and build the shared yieldCurves table of integrationSchemas
# (yield-curve slot spec, section "RSYC provider: design", decisions 2, 5, 6 and 7).

# The strata levels used, finest first (RSYC's 150 km tiles are not used).
rsycLevels <- function() c("ecodistrict", "ecoregion", "ecoprovince", "ecozone")

# The generic Table 14 genus of each RSYC group curve.
rsycGroupGenus <- function() c(coniferous = "GENC", broadleaf = "GENH")

# readRsycCrosswalk(path): the module's species crosswalk (data/speciesCrosswalk.csv, built by
# data-raw/speciesCrosswalk.R) as a data.table with character columns speciesCode (LandR),
# rsycSpecies (RSYC species code, NA where RSYC has none) and group ("coniferous", "broadleaf"
# or NA, from the LandR Type). Stops on a missing column, a duplicated or blank speciesCode,
# or a group value other than those.
readRsycCrosswalk <- function(path) {
  cw <- data.table::fread(path, colClasses = "character", na.strings = c("", "NA"))
  need <- c("speciesCode", "rsycSpecies", "group")
  miss <- setdiff(need, names(cw))
  if (length(miss))
    stop("species crosswalk ", path, " lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  cw <- cw[, need, with = FALSE]
  if (anyNA(cw$speciesCode) || any(!nzchar(trimws(cw$speciesCode))))
    stop("species crosswalk ", path, " has a blank speciesCode", call. = FALSE)
  dup <- unique(cw$speciesCode[duplicated(cw$speciesCode)])
  if (length(dup))
    stop("species crosswalk ", path, " lists species more than once: ", paste(dup, collapse = ", "),
         call. = FALSE)
  bad <- unique(cw$group[!is.na(cw$group) & !cw$group %in% names(rsycGroupGenus())])
  if (length(bad))
    stop("species crosswalk ", path, ": group must be \"coniferous\", \"broadleaf\" or blank; got ",
         paste(bad, collapse = ", "), call. = FALSE)
  cw
}

# rsycSpeciesFor(speciesCode, crosswalk): one row per element of speciesCode, in that order:
# speciesCode, rsycSpecies (NA if RSYC has no curve code for it), group, and genus (the
# Boudewyn Table 14 genus of the species itself: its RSYC code's genus, else the LandR code's
# first part in upper case, e.g. Pinu_alb -> "PINU"). Stops naming the codes absent from the
# crosswalk, and the codes with neither an RSYC code nor a group (Review Focus 5: no curve of
# their own and no group curve to stand in for one).
rsycSpeciesFor <- function(speciesCode, crosswalk) {
  speciesCode <- as.character(speciesCode)
  if (anyNA(speciesCode)) stop("speciesCode must not contain NA", call. = FALSE)
  absent <- unique(setdiff(speciesCode, crosswalk$speciesCode))
  if (length(absent))
    stop("yieldCurves_RSYC: species not in the species crosswalk (data/speciesCrosswalk.csv): ",
         paste(absent, collapse = ", "), call. = FALSE)
  i <- match(speciesCode, crosswalk$speciesCode)
  out <- data.table::data.table(speciesCode = speciesCode,
                                rsycSpecies = as.character(crosswalk$rsycSpecies[i]),
                                group = as.character(crosswalk$group[i]))
  none <- unique(out$speciesCode[is.na(out$rsycSpecies) & is.na(out$group)])
  if (length(none))
    stop("yieldCurves_RSYC: species with neither an RSYC species code nor a group (LandR Type) in ",
         "the species crosswalk, so no RSYC curve can stand for them: ", paste(none, collapse = ", "),
         call. = FALSE)
  out[, genus := ifelse(is.na(rsycSpecies), toupper(sub("_.*$", "", speciesCode)),
                        sub("[.].*$", "", rsycSpecies))]
  out
}

# rsycSelectModels(models, ecodistrictIDs, species): for each ecodistrict in ecodistrictIDs,
# each species (a rsycSpeciesFor() table) and each response ("agb", "volume"), the national
# RSYC model to use: the first found, in this order (spec decision 5):
#   step "species": the species' RSYC code at the ecodistrict, its ecoregion, ecoprovince, ecozone;
#   step "group":   its group curve ("coniferous"/"broadleaf") at the same four levels;
#   step "generic": the "generic" curve at the same four levels.
# Per response: the step and level are found separately for agb and for volume, so each
# quantity comes from the finest curve RSYC has for it (RSYC does not always have both; e.g.
# TSUG.MER has volume curves only, so a Tsug_mer curve can take volume from its species curve
# and biomass from the coniferous group curve). The provenance has one row per response.
# Each ecodistrict's ecoregion, ecoprovince and ecozone come from RSYC's own ecodistrict rows
# (each carries its parents' IDs; the ecozone curve is the one named by the first part of its
# strata_id, so the two curves of a split ecozone, e.g. "Boreal Shield East" and
# "Boreal Shield West" (both ecozone_id 6), go to their own ecodistricts).
# Returns a data.table, one row per (ecodistrict_id, speciesCode, response), ordered by them:
# ecodistrict_id, speciesCode, response, step, strata_level, model_id, species (the RSYC code
# of the model), genus (Table 14 genus for converting its volume: GENC/GENH for a group curve,
# else the requested species' genus), ecozone_id (numeric ecozone, for Table 14),
# model_version, b1, b2, b3, b4. Stops naming ecodistricts that RSYC has no ecodistrict rows
# for, and (ecodistrict, species, response) with no curve at all.
rsycSelectModels <- function(models, ecodistrictIDs, species) {
  m <- data.table::as.data.table(models)
  need <- c("model_id", "model_version", "response", "strata_level", "strata_id", "ecozone_id",
            "ecoprovince_id", "ecoregion_id", "ecodistrict_id", "scale", "species",
            "b1", "b2", "b3", "b4")
  miss <- setdiff(need, names(m))
  if (length(miss)) stop("models lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  m <- m[m$scale == "national" & m$strata_level %in% rsycLevels(), need, with = FALSE]
  sp <- data.table::as.data.table(species)
  miss <- setdiff(c("speciesCode", "rsycSpecies", "group", "genus"), names(sp))
  if (length(miss)) stop("species lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  sp <- unique(sp[, list(speciesCode, rsycSpecies, group, genus)])
  if (anyDuplicated(sp$speciesCode)) stop("species lists a speciesCode twice", call. = FALSE)
  if (anyNA(ecodistrictIDs) || !length(ecodistrictIDs))
    stop("ecodistrictIDs must be one or more ecodistrict IDs, without NA", call. = FALSE)
  ids <- unique(as.integer(ecodistrictIDs))

  # each ecodistrict's parents, from RSYC's ecodistrict rows
  par <- unique(m[m$strata_level == "ecodistrict", list(
    ecodistrict_id = as.integer(ecodistrict_id), ecoregion_id = as.character(ecoregion_id),
    ecoprovince_id = as.character(ecoprovince_id), ecozone_id = as.integer(ecozone_id),
    ecozoneStratum = sub("/.*$", "", strata_id))])
  if (anyDuplicated(par$ecodistrict_id))
    stop("RSYC models give several parent strata for ecodistrict(s) ",
         paste(unique(par$ecodistrict_id[duplicated(par$ecodistrict_id)]), collapse = ", "), call. = FALSE)
  unknown <- setdiff(ids, par$ecodistrict_id)
  if (length(unknown))
    stop("yieldCurves_RSYC: ecodistrict(s) with no national RSYC curve, so their parent strata ",
         "are unknown: ", paste(unknown, collapse = ", "), call. = FALSE)
  par <- par[match(ids, par$ecodistrict_id)]

  # the stratum key of each model row and of each ecodistrict at each level
  m[, key := data.table::fcase(
    strata_level == "ecodistrict", as.character(ecodistrict_id),
    strata_level == "ecoregion", as.character(ecoregion_id),
    strata_level == "ecoprovince", as.character(ecoprovince_id),
    strata_level == "ecozone", as.character(strata_id))]
  m <- m[, list(model_id, model_version, response, strata_level, key, species, b1, b2, b3, b4)]
  lv <- rsycLevels()
  strata <- data.table::rbindlist(list(
    par[, list(ecodistrict_id, strata_level = lv[1], key = as.character(ecodistrict_id), levelRank = 1L)],
    par[, list(ecodistrict_id, strata_level = lv[2], key = ecoregion_id, levelRank = 2L)],
    par[, list(ecodistrict_id, strata_level = lv[3], key = ecoprovince_id, levelRank = 3L)],
    par[, list(ecodistrict_id, strata_level = lv[4], key = ecozoneStratum, levelRank = 4L)]))
  strata <- strata[par[, list(ecodistrict_id, ecozone_id)], on = "ecodistrict_id"]

  # the curve codes to try for each species, by step
  gg <- rsycGroupGenus()
  steps <- data.table::rbindlist(list(
    sp[!is.na(rsycSpecies), list(speciesCode, step = "species", code = rsycSpecies, genus, stepRank = 1L)],
    sp[!is.na(group), list(speciesCode, step = "group", code = group, genus = unname(gg[group]), stepRank = 2L)],
    sp[, list(speciesCode, step = "generic", code = "generic", genus, stepRank = 3L)]))

  cand <- crossJoin(crossJoin(strata, steps), data.table::data.table(response = c("agb", "volume")))
  hits <- m[cand, on = c(species = "code", strata_level = "strata_level", key = "key",
                         response = "response"), nomatch = NULL]
  data.table::setorderv(hits, c("ecodistrict_id", "speciesCode", "response", "stepRank", "levelRank"))
  out <- hits[, .SD[1L], by = c("ecodistrict_id", "speciesCode", "response")]

  want <- data.table::CJ(ecodistrict_id = ids, speciesCode = sp$speciesCode, response = c("agb", "volume"),
                         sorted = FALSE)
  none <- want[!out, on = c("ecodistrict_id", "speciesCode", "response")]
  if (nrow(none))
    stop("yieldCurves_RSYC: no national RSYC curve (species, group or generic) for: ",
         paste0(none$ecodistrict_id, "|", none$speciesCode, " (", none$response, ")", collapse = ", "),
         call. = FALSE)
  out <- out[, list(ecodistrict_id = as.integer(ecodistrict_id), speciesCode, response, step,
                    strata_level, model_id, species, genus, ecozone_id = as.integer(ecozone_id),
                    model_version, b1, b2, b3, b4)]
  data.table::setorderv(out, c("ecodistrict_id", "speciesCode", "response"))
  out[]
}

# crossJoin(x, y): every row of data.table x with every row of data.table y (no shared columns).
crossJoin <- function(x, y) {
  i <- data.table::CJ(ix = seq_len(nrow(x)), iy = seq_len(nrow(y)))
  cbind(x[i$ix], y[i$iy])
}

# rsycPredict(b1, b2, b3, b4, age, holdAfterAge): RSYC's curve
# b1 * exp(-b4 * a) * (1 - exp(-b2 * a))^b3 at a = pmin(age, holdAfterAge): ages beyond
# holdAfterAge take the value at holdAfterAge (spec decision 7: RSYC is fitted for ages 1-150,
# and its decline term b4 would otherwise lower old stands' yields).
rsycPredict <- function(b1, b2, b3, b4, age, holdAfterAge) {
  if (anyNA(age) || any(age < 0)) stop("age must be 0 or more, without NA", call. = FALSE)
  if (length(holdAfterAge) != 1L || is.na(holdAfterAge) || holdAfterAge < 0)
    stop("holdAfterAge must be one number, 0 or more", call. = FALSE)
  a <- pmin(age, holdAfterAge)
  b1 * exp(-b4 * a) * (1 - exp(-b2 * a))^b3
}

# rsycSource(modelVersion): the `source` of the curves, "RSYC <package version> / <model_version>".
rsycSource <- function(modelVersion) {
  modelVersion <- unique(as.character(modelVersion))
  if (length(modelVersion) != 1L || is.na(modelVersion))
    stop("RSYC models of more than one model_version: ", paste(modelVersion, collapse = ", "), call. = FALSE)
  paste0("RSYC ", utils::packageVersion("RSYC"), " / ", modelVersion)
}

# rsycYieldCurves(ecodistrictIDs, speciesCode, crosswalk, jurisdiction, maxCurveAge,
#                 holdAfterAge, models = RSYC::RSYC_models):
# one curve for every (ecodistrict in ecodistrictIDs) x (species in speciesCode), each from the
# model rsycSelectModels() picks for agb and for volume, at ages 0..maxCurveAge, held flat after
# holdAfterAge. Returns list(
#   yieldCurves: integrationSchemas yieldCurves (validated), ordered by ecodistrict, speciesCode,
#     age: curveID "RSYC|<ecodistrict_id>|<speciesCode>"; biomass = RSYC agb (Mg/ha);
#     volumeTotal = RSYC volume (m3/ha); volume = merchantable volume from volumeTotal by
#     Boudewyn Table 14 (rsycMerchVolume(): the volume model's genus, the ecodistrict's ecozone,
#     `jurisdiction`; 0 below volmin; where Table 14 has no row for that genus, the generic
#     genus of the species' group, GENC or GENH, with a message); source
#     "RSYC <version> / <model_version>"; native "volumeTotal"; conversion rsycConversion(),
#     followed by "; <GENC|GENH> for <jurisdiction>/<ecozone>/<genus> (no Table 14 row)" for
#     the curves converted with the generic genus; utilisation "CanFI/<jurisdiction>" and
#     volumeBasis "unknown", as biomass_yieldTablesWS3 records its Boudewyn curves;
#   provenance: data.table(curveID, response, model_id, strata_level, step, conversionGenus),
#     one row per curve and response, in the same order; conversionGenus is the Table 14 genus
#     the volume was converted with (NA on the agb rows)).
# Stops (rsycSpeciesFor(), rsycSelectModels(), rsycMerchVolume()) naming species not in the
# crosswalk, ecodistricts unknown to RSYC, and Table 14 keys missing for the jurisdiction
# together with their group's generic genus.
rsycYieldCurves <- function(ecodistrictIDs, speciesCode, crosswalk, jurisdiction, maxCurveAge,
                            holdAfterAge, models = RSYC::RSYC_models) {
  if (!length(ecodistrictIDs) || anyNA(ecodistrictIDs))
    stop("ecodistrictIDs must be one or more ecodistrict IDs, without NA", call. = FALSE)
  if (!length(speciesCode) || anyNA(speciesCode))
    stop("speciesCode must be one or more LandR species codes, without NA", call. = FALSE)
  if (length(jurisdiction) != 1L || is.na(jurisdiction) || !nzchar(trimws(jurisdiction)))
    stop("jurisdiction must be one jurisdiction code, e.g. \"BC\"", call. = FALSE)
  if (length(maxCurveAge) != 1L || is.na(maxCurveAge) || maxCurveAge < 0 ||
      maxCurveAge != round(maxCurveAge))
    stop("maxCurveAge must be one whole number, 0 or more", call. = FALSE)
  if (length(holdAfterAge) != 1L || is.na(holdAfterAge) || holdAfterAge < 0)
    stop("holdAfterAge must be one number, 0 or more", call. = FALSE)

  sp <- rsycSpeciesFor(unique(as.character(speciesCode)), crosswalk)
  sel <- rsycSelectModels(models, ecodistrictIDs, sp)
  sel[, curveID := paste("RSYC", ecodistrict_id, speciesCode, sep = "|")]
  ages <- seq.int(0L, as.integer(maxCurveAge))

  # Table 14 gap: the generic genus of the species' group (GENC/GENH), same jurisdiction x ecozone
  sel[, fallbackGenus := unname(rsycGroupGenus()[sp$group[match(speciesCode, sp$speciesCode)]])]
  vol <- sel[response == "volume", list(age = ages,
                                        volumeTotal = rsycPredict(b1, b2, b3, b4, ages, holdAfterAge),
                                        genus = genus, fallbackGenus = fallbackGenus,
                                        ecozone_id = ecozone_id),
             by = c("ecodistrict_id", "speciesCode", "curveID")]
  agb <- sel[response == "agb", list(age = ages, biomass = rsycPredict(b1, b2, b3, b4, ages, holdAfterAge)),
             by = "curveID"]
  yc <- agb[vol, on = c("curveID", "age")]
  mv <- rsycMerchVolume(yc$volumeTotal, yc$genus, jurisdiction, yc$ecozone_id, yc$fallbackGenus)
  yc[, volume := as.vector(mv)]
  yc[, conversionGenus := attr(mv, "conversionGenus")]
  conv <- rsycConversion()
  yc[, conversion := conv]
  yc[conversionGenus != genus, conversion := paste0(
    conv, "; ", conversionGenus, " for ", jurisdiction, "/", ecozone_id, "/", genus, " (no Table 14 row)")]
  subst <- unique(yc[conversionGenus != genus, list(curveID, key = paste0(jurisdiction, "/", ecozone_id, "/", genus),
                                                   conversionGenus)])
  if (nrow(subst))
    message("yieldCurves_RSYC: Boudewyn (2007) Table 14 has no row for ",
            paste(subst[, list(txt = paste0(key[1L], " (converted with ", conversionGenus[1L], ": ",
                                            paste(curveID, collapse = ", "), ")")),
                        by = c("key", "conversionGenus")]$txt, collapse = "; "))
  data.table::setorderv(yc, c("ecodistrict_id", "speciesCode", "age"))

  out <- data.table::data.table(
    curveID = yc$curveID,
    age = as.integer(yc$age),
    volume = yc$volume,
    biomass = yc$biomass,
    source = rsycSource(sel$model_version),
    volumeTotal = yc$volumeTotal,
    native = "volumeTotal",
    conversion = yc$conversion,
    utilisation = paste0("CanFI/", jurisdiction),
    volumeBasis = "unknown"
  )
  integrationSchemas::validateYieldCurves(out)
  cg <- unique(yc[, list(curveID, response = "volume", conversionGenus)])
  prov <- cg[sel[, list(curveID, response, model_id, strata_level, step)], on = c("curveID", "response")]
  prov <- prov[, list(curveID, response, model_id, strata_level, step, conversionGenus)]
  list(yieldCurves = out, provenance = prov)
}
