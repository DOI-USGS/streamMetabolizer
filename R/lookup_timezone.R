#' Determine the local time zone from the coordinates
#'
#' Uses the \code{lutz} package (offline; no API key or internet connection
#' needed) and/or the package cache to determine the local timezone name and
#' standard-time offset of a site. \code{lutz} (and its dependencies \code{sf}
#' or \code{V8}) is not required for the \code{streamMetabolizer} package as a
#' whole. If it is not already installed, run \code{install.packages('lutz')}
#' before calling \code{lookup_timezone} for coordinates that are not in the
#' cache.
#'
#' @param latitude degrees latitude (positive for north) of the location to look
#'   up.
#' @param longitude degrees longitude (positive for east) of the location to
#'   look up.
#' @return a list with \code{tz} (Olson time zone name), \code{dst_offset}
#'   (hours of daylight savings in effect during standard time, i.e., 0), and
#'   \code{std_offset} (hours offset from UTC during standard time).
#' @export
#' @examples
#' lookup_timezone(41.33, -106.3)
lookup_timezone <- function(latitude, longitude) {
  # ask the cache first, which also holds values used in tests
  lookup_key <- sprintf("%.10f,%.10f", latitude, longitude)
  tz_info <- pkg.env$tz_lookups[[lookup_key]]

  if(is.null(tz_info)) {
    if(!requireNamespace("lutz", quietly = TRUE)) {
      stop("the lutz package must be installed to look up time zones")
    }
    tz <- lutz::tz_lookup_coords(latitude, longitude, method = "accurate", warn = FALSE)
    if(is.na(tz)) stop("sorry, could not find time zone for specified lat/long")

    # standard-time offset: whichever of Jan 1 / Jul 1 is not daylight savings
    offsets <- lutz::tz_offset(as.Date(c("2015-01-01", "2015-07-01")), tz)
    std_offset <- offsets$utc_offset_h[which(!offsets$is_dst)[1]]
    tz_info <- list(tz=tz, dst_offset=u(0, "hours"), std_offset=u(std_offset, "hours"))
    pkg.env$tz_lookups[[lookup_key]] <- tz_info
  }
  tz_info
}
