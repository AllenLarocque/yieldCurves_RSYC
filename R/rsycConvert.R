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
# vol_total_to_merchantable() would extrapolate with a warning: it is called with
# clamp_x = TRUE (which reports vol_total_used = max(vol_total, volmin)) and warn_outside =
# FALSE, and values whose vol_total_used is above vol_total are set to 0; at or above volmin
# the result is vol_total_to_merchantable()'s own. Stops naming every (jurisdiction/ecozone/
# genus) key that Table 14 has no row for (Review Focus 3), instead of an NA volume.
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
    r <- tryCatch(
      CanadaForestAllometry::vol_total_to_merchantable(
        volTotal[i], species = paste0(genus[i[1L]], ".SPP"), jurisdiction = jurisdiction[i[1L]],
        ecozone = ecozone[i[1L]], clamp_x = TRUE, warn_outside = FALSE),
      ctae_missing_params_b14 = function(e) NULL)
    if (is.null(r)) {
      missing <- c(missing, k)
      next
    }
    merch <- r$vol_merchantable
    merch[r$vol_total_used > volTotal[i]] <- 0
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
