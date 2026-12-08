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
# Stops naming every (jurisdiction/ecozone/genus) key that Table 14 has no row for (Review
# Focus 3), instead of an NA volume; any other CanadaForestAllometry error (e.g. an unknown
# jurisdiction code) stops naming the key and the module's `jurisdiction` parameter.
rsycMerchVolume <- function(volTotal, genus, jurisdiction, ecozone) {
  n <- length(volTotal)
  if (!n) return(numeric())
  volTotal <- as.numeric(volTotal)
  if (anyNA(volTotal) || any(volTotal < 0)) stop("volTotal must be 0 or more, without NA", call. = FALSE)
  if (!length(genus) || !length(jurisdiction) || !length(ecozone) ||
      anyNA(genus) || anyNA(jurisdiction) || anyNA(ecozone))
    stop("genus, jurisdiction and ecozone must be given, without NA", call. = FALSE)
  genus <- rep_len(toupper(as.character(genus)), n)
  jurisdiction <- rep_len(as.character(jurisdiction), n)
  ecozone <- rep_len(as.integer(ecozone), n)
  key <- paste(jurisdiction, ecozone, genus, sep = "/")
  out <- numeric(n)
  missing <- character()
  for (k in unique(key)) {
    i <- which(key == k)
    conv <- function(...) CanadaForestAllometry::vol_total_to_merchantable(
      volTotal[i], species = paste0(genus[i[1L]], ".SPP"), jurisdiction = jurisdiction[i[1L]],
      ecozone = ecozone[i[1L]], warn_outside = FALSE, ...)
    r <- tryCatch(
      list(free = conv(), clamped = conv(clamp_x = TRUE)),
      ctae_missing_params_b14 = function(e) NULL,
      error = function(e)
        stop("yieldCurves_RSYC: converting total to merchantable volume for (jurisdiction/ecozone/",
             "genus) ", k, " failed (is the `jurisdiction` parameter a Table 14 province or ",
             "territory code?): ", conditionMessage(e), call. = FALSE))
    if (is.null(r)) {
      missing <- c(missing, k)
      next
    }
    merch <- r$free$vol_merchantable
    used <- r$clamped$vol_total_used
    merch[!is.na(used) & used > volTotal[i]] <- 0
    if (anyNA(merch))
      stop("yieldCurves_RSYC: Table 14 conversion gave NA merchantable volume for ", k, call. = FALSE)
    out[i] <- merch
  }
  if (length(missing))
    stop("yieldCurves_RSYC: Boudewyn (2007) Appendix 6 Table 14 has no total-to-merchantable row ",
         "for (jurisdiction/ecozone/genus): ", paste(sort(missing), collapse = ", "), call. = FALSE)
  out
}

# rsycConversion(): the `conversion` of the curves, naming Table 14 and the
# CanadaForestAllometry commit installed (its first 7 characters; the version when the
# package was not installed from GitHub), e.g.
# "Boudewyn2007 App6 T14 / CanadaForestAllometry@953d980".
rsycConversion <- function() {
  d <- utils::packageDescription("CanadaForestAllometry")
  sha <- d$RemoteSha
  at <- if (!is.null(sha) && !is.na(sha) && nzchar(sha)) substr(sha, 1L, 7L) else paste0("v", d$Version)
  paste0("Boudewyn2007 App6 T14 / CanadaForestAllometry@", at)
}
