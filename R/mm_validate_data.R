#' Evaluate whether the data argument is properly formatted.
#' 
#' Will most often be called from within a metab_model constructor.
#' 
#' @inheritParams metab
#' @param metab_class character the class name of the metab_model constructor
#' @param data_tests list of tests to conduct to determine whether the input
#'   data.frames are properly formatted to allow modeling to begin
#' @import dplyr
#' @importFrom lubridate is.POSIXct is.Date
#' @importFrom stats setNames
#' @examples
#' \dontrun{
#' mm_validate_data(dplyr::select(mm_data(),-temp.water), metab_class="metab_mle")
#' }
#' @export
mm_validate_data <- function(
  data=mm_data(NULL), data_daily=mm_data(NULL), #inheritParams metab
  metab_class, data_tests=c('missing_cols','extra_cols','na_times','units')
) {
  
  data_types <- setNames(c("data","data_daily"),c("data","data_daily"))
  dat_all <- lapply(data_types, function(data_type) {
    
    # pick out the data.frame for this loop
    dat <- get(data_type)
    
    # the data expectation is set by the default data argument to the specific metabolism class
    expected.data <- formals(metab_class)[[data_type]] %>% eval()
    optional.data <- attr(expected.data, 'optional')
    if('all' %in% optional.data) optional.data <- c('all', names(expected.data))
    
    # quick return if dat is NULL
    if(is.null(v(dat))) {
      if('all' %in% optional.data) {
        return(dat)
      } else {
        stop(paste0(data_type, " is NULL but required"), call.=FALSE)
      }
    }
    
    # check for missing or extra columns
    if('missing_cols' %in% data_tests) {
      missing.columns <- setdiff(names(expected.data), names(dat))
      missing.columns <- setdiff(missing.columns, optional.data) # optional cols don't count
      if(length(missing.columns) > 0) {
        stop(paste0(data_type, " is missing these columns: ", paste0(missing.columns, collapse=", ")), call.=FALSE)
      }
    }
    if('extra_cols' %in% data_tests) {
      extra.columns <- setdiff(names(dat), names(expected.data))
      if(length(extra.columns) > 0) {
        stop(paste0(data_type, " should omit these extra columns: ", paste0(extra.columns, collapse=", ")), call.=FALSE)
      }
    }
    
    # check for NA timestamps, better to run after missing_cols so the best 
    # error can be thrown if timecol is missing. check here, too, in case 
    # missing_cols was not among the data_tests or the metab_model data were 
    # specified without a timestamp column
    if('na_times' %in% data_tests) {
      # match against the known timestamp column names rather than a
      # substring grep for 'date'/'time', which would also match non-
      # timestamp columns such as 'travel.time'
      timecol <- intersect(c('solar.time','date'), names(dat))
      if(length(timecol) != 1) stop("in ", data_type, " found ", length(timecol), " possible timestamp columns", call.=FALSE)
      na.times <- which(is.na(dat[[timecol]]))
      if(length(na.times) > 0) {
        stop(paste0(data_type, " has NA date stamps in these rows: ", paste0(na.times, collapse=", ")), call.=FALSE)
      }
      if(timecol=='solar.time' && !lubridate::is.POSIXct(dat[[timecol]])) stop("expecting 'solar.time' to be of class 'POSIXct'", call.=FALSE)
      if(timecol=='solar.time' && !(lubridate::tz(dat[[timecol]]) %in% c('UTC','GMT'))) stop("expecting 'solar.time' to have timezone 'UTC'", call.=FALSE)
      if(timecol=='date' && !lubridate::is.Date(dat[[timecol]])) stop("expecting 'date' to be of class 'Date'", call.=FALSE)
    }
    
    # put the data columns in the same order as expected.data and eliminate any 
    # extra columns. accommodate (don't try to include) missing columns, which
    # will necessarily be optional if missing_cols was tested above
    keeper.columns <- names(expected.data)[names(expected.data) %in% names(dat)]
    dat <- dat[keeper.columns]
    expected.data <- expected.data[keeper.columns]
    
    # check for units mismatches. column names will already match exactly.
    if('units' %in% data_tests) {
      mismatched.units <- which(get_units(expected.data) != get_units(dat))
      if(length(mismatched.units) > 0) {
        data.units <- get_units(dat)[mismatched.units]
        expected.units <- get_units(expected.data)[mismatched.units]
        stop(paste0("unexpected units in ", data_type, ": ", paste0(
          "(", 1:length(mismatched.units), ") ",
          names(data.units), " = ", data.units, ", expected ", expected.units,
          collapse="; ")), call.=FALSE)
      }
    }

    # check travel.time positivity, if present. only two-station models supply
    # this column, so this is a no-op for other model types: the column filter
    # above has already dropped travel.time from any dat whose metab_class
    # doesn't declare it. A zero or negative travel time makes the upstream
    # lag meaningless, so this is a structural error.
    #
    # No upper bound is enforced here. Long travel times are handled per day:
    # days whose light windows reach light in an earlier day are dropped
    # during alignment rather than rejecting the whole dataset.
    if('travel.time' %in% names(dat)) {
      travel.time <- v(dat$travel.time)
      if(any(travel.time <= 0)) {
        stop('travel.time must be > 0', call.=FALSE)
      }
    }

    # return the data, whose columns may be reordered/filtered
    dat
  })

  # return the data.frames, which may have had their columns reordered during validation and are packaged as a list
  return(dat_all)
}


#' Two-station-specific data validation
#'
#' Checks the lead-in existence requirement specific to
#' \code{\link{metab_bayes_2s}}: at least one row must have a real upstream
#' observation at its target travel-time offset, per \code{\link{mm_lag_2s}}'s
#' timestep-bin matching. This is a structural question -- is there any data
#' at all to lag from? -- and so belongs with validation's other fail-fast
#' checks.
#'
#' Rows that individually lack lead-in are not an error; they are dropped as
#' lead-in rows by \code{mm_align_2s} (see \code{mm_lag_2s.R}), which also
#' drops the days that fail the light-window check. Column presence,
#' timestamp validity, and travel.time positivity are expected to have
#' already been checked by \code{\link{mm_validate_data}}.
#'
#' Aligned data (class \code{aligned_2s}) is checked per row and per day
#' instead, since each row already holds its upstream values: a UTC
#' \code{solar.time}, a recorded day start hour, a \code{date} matching each
#' \code{solar.time}'s 24-hour day from that hour, strictly ascending
#' \code{solar.time}, the same number of rows every day, a single regular
#' timestep across the whole data.frame, positive \code{travel.time}, a
#' \code{light_check} attribute that is \code{TRUE}, \code{FALSE}, or absent,
#' and a \code{light_tolerance} attribute that is a number from 0 to 0.1 or
#' absent.
#' \code{NA}s in the data columns are left to the day-validity tests.
#'
#' @param data data.frame as returned by \code{\link{mm_validate_data}} for
#'   \code{\link{metab_bayes_2s}}: must contain \code{solar.time} and
#'   \code{travel.time}, sorted ascending by \code{solar.time}; or an
#'   \code{aligned_2s} data.frame.
#' @keywords internal
mm_validate_data_2station <- function(data) {

  if(inherits(data, 'aligned_2s')) {
    missing_cols <- setdiff(c('date', 'solar.time', 'travel.time'), names(data))
    if(length(missing_cols) > 0) {
      stop('aligned data is missing these columns: ', paste(missing_cols, collapse=', '), call.=FALSE)
    }
    if(nrow(data) == 0) stop('aligned data has no rows', call.=FALSE)

    solar_time <- v(data[['solar.time']])
    date <- v(data[['date']])
    travel_time <- v(data[['travel.time']])

    if(!lubridate::is.POSIXct(solar_time) || anyNA(solar_time)) {
      stop("aligned data must have a non-NA 'solar.time' column of class POSIXct", call.=FALSE)
    }
    if(!(lubridate::tz(solar_time) %in% c('UTC','GMT'))) {
      stop("expecting 'solar.time' to have timezone 'UTC'", call.=FALSE)
    }
    if(!lubridate::is.Date(date) || anyNA(date)) {
      stop("aligned data must have a non-NA 'date' column of class Date", call.=FALSE)
    }
    day_start_hour <- attr(data, 'day_start_hour')
    if(is.null(day_start_hour)) {
      stop(paste0(
        "aligned data has no recorded day_start_hour; re-align it with ",
        "mm_align_data_2s() or mark it with mm_as_aligned_2s() (pieces combined ",
        "from different day start hours also have none)"), call.=FALSE)
    }
    mm_check_day_start_hour_2s(day_start_hour)
    if(!isTRUE(all(date == mm_date_2s(solar_time, day_start_hour)))) {
      stop(paste0(
        "'date' must label each row with the 24-hour day, starting at hour ",
        day_start_hour, ", that its solar.time falls in"), call.=FALSE)
    }
    if(is.unsorted(solar_time, strictly=TRUE)) {
      stop('aligned data must be sorted by solar.time, with no duplicate timestamps', call.=FALSE)
    }

    # the Stan model's n_obs x n_days matrices need every day the same length
    n_by_day <- table(date)
    if(length(unique(n_by_day)) != 1) {
      stop(paste0(
        'every day of aligned data must hold the same number of rows; got between ',
        min(n_by_day), ' and ', max(n_by_day)), call.=FALSE)
    }

    # one timestep across the whole frame, measured between consecutive rows
    # of the same day so gaps between days don't count. 1-second tolerance,
    # as for the snap-to-bin grid check
    steps <- diff(as.numeric(solar_time))[date[-1] == date[-length(date)]]
    if(length(steps) > 0 && diff(range(steps)) > 1) {
      stop(paste0(
        'aligned data must have a single regular timestep; found steps from ',
        signif(min(steps) / 60, 3), ' to ', signif(max(steps) / 60, 3), ' minutes'), call.=FALSE)
    }

    if(any(travel_time <= 0, na.rm=TRUE)) {
      stop('travel.time must be > 0', call.=FALSE)
    }
    light_check <- attr(data, 'light_check')
    if(!is.null(light_check) && !(is.logical(light_check) && length(light_check) == 1 && !is.na(light_check))) {
      stop(paste0(
        "aligned data has a malformed 'light_check' attribute; it must be TRUE, FALSE, ",
        "or absent. Re-align the data with mm_align_data_2s()"), call.=FALSE)
    }
    light_tolerance <- attr(data, 'light_tolerance')
    if(!is.null(light_tolerance) && !(
      is.numeric(light_tolerance) && length(light_tolerance) == 1 && !is.na(light_tolerance) &&
      light_tolerance >= 0 && light_tolerance <= mm_prev_light_tolerance_2s_cap)) {
      stop(paste0(
        "aligned data has a malformed 'light_tolerance' attribute; it must be a number from 0 to ",
        mm_prev_light_tolerance_2s_cap, ", or absent. Re-align the data with mm_align_data_2s()"),
        call.=FALSE)
    }

    return(invisible(NULL))
  }

  data_v <- v(data)

  # raw (not yet aligned) data, reached only when aligning. mm_lag_2s() is the
  # same lag the alignment applies, so the two can't disagree
  lagged <- mm_lag_2s(data_v$solar.time, data_v$travel.time)

  if(!any(lagged$has_leadin)) {
    max_lag <- max(lagged$lag)
    stop(paste0(
      'insufficient lead-in data for upstream DO: no row has a real upstream ',
      'observation at its target travel-time offset. The longest travel.time implies a lag of ',
      max_lag, ' timestep(s), but only ', nrow(data), ' row(s) were supplied; this usually means ',
      'lead-in upstream data is needed before the first row to be modeled, though sufficiently ',
      'sparse or gappy data could produce the same error'), call.=FALSE)
  }

  invisible(NULL)
}
