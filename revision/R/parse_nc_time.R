# --- verbatim logic of the original parse_nc_time() (final_6/02, L74-150) -----
parse_nc_time <- function(tt, tunits, calendar = "standard") {
  tunits_low <- tolower(tunits)
  calendar   <- tolower(ifelse(is.na(calendar), "standard", calendar))
  unit_part   <- trimws(sub("since.*$", "", tunits_low))
  origin_part <- trimws(sub("^.*since", "", tunits_low))
  origin_part <- trimws(gsub("t", " ", origin_part, fixed = TRUE))
  origin_date <- as.Date(sub(" .*$", "", origin_part))
  if (!unit_part %in% c("days", "day")) stop("Only 'days since' supported: ", tunits)
  if (calendar %in% c("standard", "gregorian", "proleptic_gregorian", "julian")) {
    return(origin_date + tt)
  }
  if (calendar %in% c("noleap", "365_day")) {
    y0 <- as.integer(format(origin_date, "%Y")); m0 <- as.integer(format(origin_date, "%m"))
    d0 <- as.integer(format(origin_date, "%d"))
    mdays <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
    doy0 <- sum(mdays[seq_len(m0 - 1)]) + d0
    total <- tt + (doy0 - 1)
    year <- y0 + floor(total / 365)
    doy  <- (total %% 365) + 1
    cum <- cumsum(mdays)
    month <- findInterval(doy - 1e-9, c(0, cum)) # equivalent to which(doy <= cum)[1]
    day <- doy - c(0, cum)[month]
    return(as.Date(sprintf("%04d-%02d-%02d", year, month, as.integer(floor(day)))))
  }
  stop("Unsupported calendar: ", calendar)
}
