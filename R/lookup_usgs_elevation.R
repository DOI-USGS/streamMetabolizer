#' Use USGS API (USGS Elevation Point Query Service) to determine approximate 
#' local elevation
#' 
#' This is meant to supply an APPROXIMATE elevation, with no guarantees on 
#' precision or on the lifetime of the API service used by the function. This 
#' function uses the \code{jsonlite} package, which is not required for the 
#' \code{streamMetabolizer} package as a whole. If it is not already installed,
#' run \code{install.packages('jsonlite')} before calling 
#' \code{lookup_usgs_elevation}.
#' 
#' @param latitude degrees latitude (positive for north) of the location to look
#'   up.
#' @param longitude degrees longitude (positive for east) of the location to 
#'   look up.
#' @param units character, one of Meters or Feet, specifying the units in which
#'   to return the elevation
#' @references https://apps.nationalmap.gov/epqs/
#' @importFrom unitted u
#' @export
lookup_usgs_elevation <- function(
  latitude, longitude, units=c("Meters","Feet")) {
  
  # confirm that units are among the accepted values for ned.usgs.gov
  units <- match.arg(units)
  
  # check for required packages specific to this function
  if(!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("the jsonlite package must be installed to use this function")
  }
  
  # ask the USGS
  api.url <- sprintf(
    "https://epqs.nationalmap.gov/v1/json?x=%f&y=%f&units=%s&wkid=4326&includeDate=false",
    longitude, latitude, units)
  out <- jsonlite::fromJSON(api.url)
  elevation <- suppressWarnings(as.numeric(out$value))
  if(is.na(elevation) || elevation <= -1e6) {
    stop("USGS returned no elevation for this location")
  }
  return(list(
    data_source = "USGS Elevation Point Query Service",
    elevation = u(elevation, switch(units, "Feet"="ft", "Meters"="m"))
  ))
}
