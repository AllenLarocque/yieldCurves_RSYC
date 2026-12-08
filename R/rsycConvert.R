# Total -> merchantable volume: Boudewyn et al. (2007) Appendix 6, Table 14, through
# CanadaForestAllometry::vol_total_to_merchantable() (ptompalski/CanadaForestAllometry,
# pinned by commit in the module's reqdPkgs). Table 14 is keyed by jurisdiction x ecozone x
# genus (the species within a genus share one row; GENC and GENH are its generic conifer and
# broadleaf genera).

# rsycMerchVolume(volTotal, genus, jurisdiction, ecozone): merchantable volume (m3/ha) of each
# total volume volTotal (m3/ha), with Table 14's row for (jurisdiction, ecozone, genus); genus,
# jurisdiction and ecozone are recycled to the length of volTotal. genus is a four-letter NFI
# genus code ("PICE", "GENC", ...), passed on as "<genus>.SPP", the form
# CanadaForestAllometry's species-code standardisation accepts for a genus (it reads only the
# genus for Table 14); ecozone is the numeric ecozone (1-15).
# Below Table 14's volmin the merchantable volume is 0 (spec decision 6), where
# vol_total_to_merchantable() would extrapolate with a warning. Each key is converted twice:
# without a threshold (warn_outside = FALSE), which gives the result, and with clamp_x = TRUE,
# only to learn which values lie below volmin (its vol_total_used = max(vol_total, volmin) is
# above vol_total there); those are set to 0. At or above volmin the result is
# vol_total_to_merchantable()'s own. Where Table 14 has the coefficients but no volmin (34 rows
# of the table, e.g. ON / ecozone 6 / THUJ), clamp_x gives NA, so nothing is zeroed and the
# unthresholded conversion is used for every value.
# Where Table 14 has no row for (jurisdiction, ecozone, genus), the volumes convert with the
# row of fallbackGenus (the generic genus of the species' group, GENC for conifers, GENH for
# broadleaves) for the same jurisdiction and ecozone, when given (final review I1: a gap must
# not stop init for an ecodistrict x species pair that may hold no stand). The genus used for
# each value is returned in attribute "conversionGenus".
# Stops naming every (jurisdiction/ecozone/genus) key that Table 14 has no row for, and whose
# fallbackGenus row is missing too or not given (Review Focus 3), instead of an NA volume; any
# other CanadaForestAllometry error (e.g. an unknown jurisdiction code) stops naming the key
# and the module's `jurisdiction` parameter.
# Returns a numeric vector, one element per volTotal, with attribute "conversionGenus".
rsycMerchVolume <- function(volTotal, genus, jurisdiction, ecozone, fallbackGenus = NA_character_) {
  n <- length(volTotal)
  if (!n) return(structure(numeric(), conversionGenus = character()))
  volTotal <- as.numeric(volTotal)
  if (anyNA(volTotal) || any(volTotal < 0)) stop("volTotal must be 0 or more, without NA", call. = FALSE)
  if (!length(genus) || !length(jurisdiction) || !length(ecozone) ||
      anyNA(genus) || anyNA(jurisdiction) || anyNA(ecozone))
    stop("genus, jurisdiction and ecozone must be given, without NA", call. = FALSE)
  if (!length(fallbackGenus)) fallbackGenus <- NA_character_
  genus <- rep_len(toupper(as.character(genus)), n)
  fallbackGenus <- rep_len(toupper(as.character(fallbackGenus)), n)
  jurisdiction <- rep_len(as.character(jurisdiction), n)
  ecozone <- rep_len(as.integer(ecozone), n)
  key <- paste(jurisdiction, ecozone, genus, sep = "/")
  group <- paste(key, fallbackGenus)
  out <- numeric(n)
  used <- genus
  missing <- character()
  # the merchantable volume of volTotal[i] with Table 14's row for genus g, or NULL when the
  # table has no row for it
  convert <- function(i, g) {
    k <- paste(jurisdiction[i[1L]], ecozone[i[1L]], g, sep = "/")
    conv <- function(...) CanadaForestAllometry::vol_total_to_merchantable(
      volTotal[i], species = paste0(g, ".SPP"), jurisdiction = jurisdiction[i[1L]],
      ecozone = ecozone[i[1L]], warn_outside = FALSE, ...)
    r <- tryCatch(
      list(free = conv(), clamped = conv(clamp_x = TRUE)),
      ctae_missing_params_b14 = function(e) NULL,
      error = function(e)
        stop("yieldCurves_RSYC: converting total to merchantable volume for (jurisdiction/ecozone/",
             "genus) ", k, " failed (is the `jurisdiction` parameter a Table 14 province or ",
             "territory code?): ", conditionMessage(e), call. = FALSE))
    if (is.null(r)) return(NULL)
    merch <- r$free$vol_merchantable
    vu <- r$clamped$vol_total_used
    merch[!is.na(vu) & vu > volTotal[i]] <- 0
    if (anyNA(merch))
      stop("yieldCurves_RSYC: Table 14 conversion gave NA merchantable volume for ", k, call. = FALSE)
    merch
  }
  for (gk in unique(group)) {
    i <- which(group == gk)
    merch <- convert(i, genus[i[1L]])
    fb <- fallbackGenus[i[1L]]
    if (is.null(merch) && !is.na(fb) && fb != genus[i[1L]]) {
      merch <- convert(i, fb)
      if (!is.null(merch)) used[i] <- fb
      else {
        missing <- c(missing, paste0(key[i[1L]], " (nor ", jurisdiction[i[1L]], "/", ecozone[i[1L]],
                                     "/", fb, ")"))
        next
      }
    }
    if (is.null(merch)) {
      missing <- c(missing, key[i[1L]])
      next
    }
    out[i] <- merch
  }
  if (length(missing))
    stop("yieldCurves_RSYC: Boudewyn (2007) Appendix 6 Table 14 has no total-to-merchantable row ",
         "for (jurisdiction/ecozone/genus): ", paste(sort(unique(missing)), collapse = ", "),
         call. = FALSE)
  attr(out, "conversionGenus") <- used
  out
}

# rsycAllometryRef(desc = utils::packageDescription("CanadaForestAllometry")): the
# CanadaForestAllometry installed, as its full commit (RemoteSha) when installed from GitHub,
# else "v<version>". The curve cache is keyed on it (rsycCurveCacheKey()) and `conversion`
# names it (rsycConversion()), so both follow the same pin.
rsycAllometryRef <- function(desc = utils::packageDescription("CanadaForestAllometry")) {
  sha <- desc$RemoteSha
  if (!is.null(sha) && length(sha) == 1L && !is.na(sha) && nzchar(sha)) sha else paste0("v", desc$Version)
}

# rsycConversion(): the `conversion` of the curves, naming Table 14 and the
# CanadaForestAllometry commit installed (its first 7 characters; the version when the
# package was not installed from GitHub), e.g.
# "Boudewyn2007 App6 T14 / CanadaForestAllometry@953d980".
rsycConversion <- function(desc = utils::packageDescription("CanadaForestAllometry")) {
  ref <- rsycAllometryRef(desc)
  at <- if (startsWith(ref, "v")) ref else substr(ref, 1L, 7L)
  paste0("Boudewyn2007 App6 T14 / CanadaForestAllometry@", at)
}

# rsycCurveCacheKey(modVersion, desc): the .cacheExtra of the cached rsycYieldCurves() call:
# RSYC's version, CanadaForestAllometry's commit (rsycAllometryRef(), the one `conversion`
# names; its version only when not installed from GitHub) and the module version.
rsycCurveCacheKey <- function(modVersion, desc = utils::packageDescription("CanadaForestAllometry"))
  c(paste("RSYC", utils::packageVersion("RSYC")),
    paste("CanadaForestAllometry", rsycAllometryRef(desc)),
    as.character(modVersion))
