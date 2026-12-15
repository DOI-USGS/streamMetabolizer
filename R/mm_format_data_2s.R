#' @include mm_lag_2s.R mm_fill_gaps_2s.R
NULL

#' Combine raw two-station upstream/downstream/light data into
#' \code{metab_bayes_2s}'s expected shape
#'
#' Takes the three raw, unaligned two-station data.frames -- upstream DO,
#' downstream DO/temp/depth/travel time, and a single light series
#' (see \code{\link{two_station_raw_example}} for the expected input shape)
#' -- and produces the single data.frame that \code{\link{mm_validate_data}}
#' (including its two-station-specific lead-in check) and
#' \code{\link{metab_bayes_2s}} expect (see \code{\link{two_station_example}}).
#' Formatting data by hand to that same shape works equally well; this
#' function is a convenience for the common case of separate
#' upstream/downstream/light, not a requirement.
#'
#' "Raw" here means unaligned: inputs must already use
#' package-convention column names (\code{timestamp}, \code{DO.obs},
#' \code{DO.sat}, etc.).
#'
#' \code{downstream} sets the rows of the output: each downstream row within
#' the shared deployment window is kept, and gap filling, if requested, may
#' add rows. \code{upstream} and \code{light} are matched to it by timestep
#' bin, on the timestep detected from \code{downstream}; where either has no
#' observation, its columns are \code{NA} unless the gap is filled.
#'
#' All three inputs are trimmed to the window shared by \code{upstream} and
#' \code{downstream}, with a message reporting how many rows of each were
#' dropped. \code{light} need not cover the whole window or be gap-free, but
#' see the light section below for how missing light is treated.
#'
#' All three inputs' timestamps are snapped onto a common bin grid before
#' matching, so that sensor deployments concatenated at slightly different
#' clock-minute offsets don't read as unmatched. Timestamps are otherwise
#' used as \code{solar.time} unchanged: convert them to mean solar time
#' (with \code{\link{calc_solar_time}}, or
#' \code{\link{convert_UTC_to_solartime}} with
#' \code{time.type='mean solar'}) before calling this function. Apparent
#' solar time does not work here, because its offset from clock time changes
#' through the year and breaks the regular timestep.
#'
#' @section Light: \code{light} is converted from a raw per-timestep value
#'   into the within-day, travel-time-weighted proportion
#'   \code{\link{metab_bayes_2s}} requires: each row's light summed over its
#'   upstream travel-time window, divided by that day's total light. Its
#'   units are set to \code{NA}, since the result is unitless. The proportion
#'   is \code{NA} for rows without upstream lead-in and for days that do not
#'   fill their 24-hour window. Raw light that is \code{NA} (after gap
#'   filling, if requested) drops its own day when the data are fitted, and
#'   drops the next day when the data are aligned if it falls in that day's
#'   travel-time light windows. Light recorded as \code{NA} in darkness
#'   should be set to 0 before formatting.
#'
#'   Before that conversion, raw light is checked: a day fails if any of its
#'   rows' travel-time light windows includes light from the previous day
#'   amounting to more than \code{prev_light_tolerance} of the day's own total
#'   light, or reaches previous-day light that is \code{NA}. A day whose own
#'   total light is zero or \code{NA} fails if any light from the previous day
#'   reaches it. \code{\link{mm_align_data_2s}} drops those days. Light from
#'   the previous day under the tolerance stays in the row's light proportion.
#'
#' @section Travel time: \code{travel.time} is the reach travel time, in
#'   days, for water arriving at the downstream station at each row's time.
#'   It sets both the upstream row paired with each downstream row and each
#'   row's light window, rounded to whole timesteps. With
#'   \code{fill_gaps = TRUE} it is gap-filled like the other columns;
#'   \code{NA} values that remain are an error when the data are aligned or
#'   fitted.
#'
#' @section Gap filling: Gaps are not filled by default. Set
#'   \code{fill_gaps = TRUE} to bridge short interruptions (missing
#'   timesteps or \code{NA} values) by linear interpolation; gaps longer
#'   than \code{max_gap_hours} are left in place. Days with unfilled gaps in
#'   any column other than \code{travel.time}, light included, are dropped
#'   when the data are aligned or fitted. A warning lists days on which more than
#'   \code{warn_fill_share} of a day's values were filled.
#'
#'   Filling here happens while \code{light} is still a raw per-timestep
#'   value, before the within-day proportion is computed -- the accurate
#'   order, since the proportion is then formed from a complete series
#'   divided by a complete day total. For that reason, fill with
#'   \code{fill_gaps = TRUE} rather than by calling
#'   \code{\link{mm_fill_gaps_2s}} on this function's output.
#'
#' @param upstream data.frame or unitted data.frame with columns
#'   \code{timestamp} (POSIXct, UTC), \code{DO.obs}, \code{DO.sat}
#' @param downstream data.frame or unitted data.frame with columns
#'   \code{timestamp} (POSIXct, UTC), \code{DO.obs}, \code{DO.sat},
#'   \code{temp.water}, \code{depth}, \code{travel.time}. \code{depth} and
#'   \code{temp.water} may be reach averages or averages over each row's
#'   preceding travel time; they are used as given.
#' @param light data.frame or unitted data.frame with columns
#'   \code{timestamp} (POSIXct, UTC), \code{light} (raw light, a single
#'   value per timestep)
#' @param fill_gaps logical. If \code{TRUE}, interpolate short gaps; see the
#'   Gap filling section. Defaults to \code{FALSE}.
#' @param max_gap_hours the gap-filling tolerance, in hours; applies only
#'   when \code{fill_gaps = TRUE}. Runs of missing data spanning no more than
#'   this are interpolated, longer runs are left in place. Defaults to 1 hour
#'   and may not be set above 2.
#' @param warn_fill_share applies only when \code{fill_gaps = TRUE}: warn when
#'   more than this share of a day's values in any column was filled; see
#'   \code{\link{mm_fill_gaps_2s}}. Defaults to 0.20; 1 turns the warning
#'   off.
#' @param day_start_hour hour of the day, in [0, 24), at which each 24-hour
#'   two-station day begins; sets the day whose total light each proportion
#'   is divided by. Defaults to 6 (06:00-06:00). Recorded on the result, so
#'   \code{\link{mm_align_data_2s}} can reject a different value.
#' @param prev_light_tolerance the largest share of a day's total light that
#'   any one row's light window may draw from the previous day, from 0 to 0.1
#'   (0 allows none); the upper limit caps how much previous-day light can
#'   enter a row's light proportion. See the Light section. Recorded on the
#'   result and in the fitted model's specs.
#' @return a unitted data.frame with columns \code{solar.time},
#'   \code{DO.obs.up}, \code{DO.sat.up}, \code{DO.obs.down},
#'   \code{DO.sat.down}, \code{light}, \code{depth}, \code{temp.water},
#'   \code{travel.time}, sorted ascending by \code{solar.time}, and
#'   \code{day_start_hour}, \code{light_check_failed} (the days failing
#'   the light-window check, with the tolerance used), and \code{fill_share} (see
#'   \code{\link{mm_fill_gaps_2s}}; every share is 0 when
#'   \code{fill_gaps = FALSE}) attributes, ready for
#'   \code{\link{mm_align_data_2s}}
#' @importFrom unitted v u get_units
#' @export
mm_format_data_2s <- function(upstream, downstream, light,
                              fill_gaps=FALSE,
                              max_gap_hours=mm_max_gap_hours_default,
                              warn_fill_share=0.20,
                              day_start_hour=mm_day_start_2s,
                              prev_light_tolerance=0.01) {

  mm_check_day_start_hour_2s(day_start_hour)
  mm_check_prev_light_tolerance_2s(prev_light_tolerance)
  if(!is.logical(fill_gaps) || length(fill_gaps) != 1 || is.na(fill_gaps)) {
    stop('fill_gaps must be TRUE or FALSE', call.=FALSE)
  }
  # checked even when fill_gaps is FALSE, so a bad value fails now rather than
  # when filling is later switched on
  mm_check_max_gap_hours(max_gap_hours)
  mm_check_warn_fill_share(warn_fill_share)
  if(!fill_gaps && (!missing(max_gap_hours) || !missing(warn_fill_share))) {
    message('max_gap_hours and warn_fill_share are ignored because fill_gaps is FALSE')
  }

  mm_check_required_cols(upstream, c('timestamp','DO.obs','DO.sat'), 'upstream')
  mm_check_required_cols(downstream, c('timestamp','DO.obs','DO.sat','temp.water','depth','travel.time'), 'downstream')
  mm_check_required_cols(light, c('timestamp','light'), 'light')

  # inputs must already be the expected types -- malformed types are an
  # error here, not something this function fixes
  check_types <- function(df, arg_name) {
    df <- v(df)
    if(!lubridate::is.POSIXct(df$timestamp)) {
      stop(paste0(arg_name, '$timestamp must be of class POSIXct'), call.=FALSE)
    }
    if(!(lubridate::tz(df$timestamp) %in% c('UTC','GMT'))) {
      stop(paste0(arg_name, "$timestamp must have timezone 'UTC'"), call.=FALSE)
    }
    for(col in setdiff(names(df), 'timestamp')) {
      if(!is.numeric(df[[col]])) {
        stop(paste0(
          arg_name, '$', col, ' must be numeric, but is ', class(df[[col]])[1]), call.=FALSE)
      }
    }
    df
  }
  upstream <- check_types(upstream, 'upstream')
  downstream <- check_types(downstream, 'downstream')
  light <- check_types(light, 'light')

  # --- trim to the upstream/downstream shared deployment window -----------
  # rows outside this window could never be matched to anything; comparing
  # the two ranges up front gives one clear message about what was dropped
  # and why, rather than a scattered NA in every unmatched row

  overlap_start <- max(min(upstream$timestamp), min(downstream$timestamp))
  overlap_end <- min(max(upstream$timestamp), max(downstream$timestamp))
  if(overlap_start > overlap_end) {
    stop(
      'upstream and downstream have no overlapping deployment window: upstream spans ',
      min(upstream$timestamp), ' to ', max(upstream$timestamp), ', downstream spans ',
      min(downstream$timestamp), ' to ', max(downstream$timestamp), call.=FALSE)
  }

  # each downstream row is paired with the upstream row one travel time
  # earlier, so overlapping clocks are not enough: at least one of those
  # departure times must fall within upstream's record. rows without a
  # finite travel.time are skipped here; NA travel.time is reported later
  has_tt <- is.finite(downstream$travel.time)
  departure <- downstream$timestamp[has_tt] -
    as.difftime(downstream$travel.time[has_tt], units='days')
  if(any(has_tt) &&
     !any(departure >= min(upstream$timestamp) & departure <= max(upstream$timestamp))) {
    stop(
      'no downstream observation has a matching upstream observation once travel time is ',
      'accounted for: upstream spans ', min(upstream$timestamp), ' to ',
      max(upstream$timestamp), ', downstream spans ', min(downstream$timestamp), ' to ',
      max(downstream$timestamp), call.=FALSE)
  }

  in_window <- function(df) df$timestamp >= overlap_start & df$timestamp <= overlap_end
  keep_upstream <- in_window(upstream)
  keep_downstream <- in_window(downstream)
  keep_light <- in_window(light)
  n_dropped <- sum(!keep_upstream) + sum(!keep_downstream) + sum(!keep_light)
  if(n_dropped > 0) {
    message(paste0(
      'trimming to the shared upstream/downstream deployment window (', overlap_start, ' to ',
      overlap_end, '): dropping ', sum(!keep_upstream), ' upstream row(s), ',
      sum(!keep_downstream), ' downstream row(s), ', sum(!keep_light), ' light row(s)'))
  }
  upstream <- upstream[keep_upstream, ]
  downstream <- downstream[keep_downstream, ]
  light <- light[keep_light, ]

  # --- snap all three onto a common bin grid, then match by timestep bin --

  downstream <- downstream[order(downstream$timestamp), ]
  upstream <- upstream[order(upstream$timestamp), ]
  light <- light[order(light$timestamp), ]
  downstream$timestamp <- mm_snap_to_bin_2s(downstream$timestamp)
  upstream$timestamp <- mm_snap_to_bin_2s(upstream$timestamp)
  light$timestamp <- mm_snap_to_bin_2s(light$timestamp)

  # the timestep is detected from downstream alone and applied to all three
  # series, so that upstream and light are binned onto downstream's grid.
  # deliberately not routed through mm_bin_grid_2s(), which would re-detect
  # per series -- a real difference if the three have different modal timesteps
  timestep_days <- unlist(mm_get_timestep(downstream$timestamp, format='modal'))
  if(length(timestep_days) != 1 || is.na(timestep_days)) {
    stop('could not detect a single nominal timestep for downstream$timestamp', call.=FALSE)
  }

  bin_down <- mm_bin_index_2s(downstream$timestamp, timestep_days)
  bin_up <- mm_bin_index_2s(upstream$timestamp, timestep_days)
  bin_light <- mm_bin_index_2s(light$timestamp, timestep_days)
  mm_check_unique_bins_2s(bin_down, 'downstream')
  mm_check_unique_bins_2s(bin_up, 'upstream')
  mm_check_unique_bins_2s(bin_light, 'light')

  shift_idx_up <- match(bin_down, bin_up)
  shift_idx_light <- match(bin_down, bin_light)

  # --- assemble onto downstream's row structure, no row ever dropped ------

  out <- data.frame(
    solar.time = downstream$timestamp,
    DO.obs.up = upstream$DO.obs[shift_idx_up],
    DO.sat.up = upstream$DO.sat[shift_idx_up],
    DO.obs.down = downstream$DO.obs,
    DO.sat.down = downstream$DO.sat,
    light = light$light[shift_idx_light],
    depth = downstream$depth,
    temp.water = downstream$temp.water,
    travel.time = downstream$travel.time)

  # --- fill short gaps, while light is still raw --------------------------
  #
  # order matters: the within-day proportion computed below divides each row's
  # travel-time window sum by that day's total light. Filling first means both
  # the numerator and the denominator are computed from a complete series;
  # interpolating the proportion afterwards could not repair the denominator,
  # which would still be short by the missing terms
  if(fill_gaps) {
    out <- mm_fill_gaps_2s(
      out, max_gap_hours=max_gap_hours, warn_fill_share=warn_fill_share,
      day_start_hour=day_start_hour)
    # taken now, since selecting the template columns below drops it
    fill_share <- attr(out, 'fill_share')
  } else {
    # nothing filled: every day gets a share of 0, so the output has the same
    # shape either way
    no_fills <- matrix(FALSE, nrow=nrow(out), ncol=0)
    fill_share <- mm_fill_share_2s(out$solar.time, no_fills, round(1 / timestep_days), day_start_hour)
  }

  # light still NA here makes its day's proportions NA, so the fit drops the
  # day; warn now, since darkness logged as NA can be fixed before formatting
  na_light <- is.na(out$light)
  if(any(na_light)) {
    na_dates <- sort(unique(mm_date_2s(out$solar.time[na_light], day_start_hour)))
    listed <- utils::head(as.character(na_dates), 10)
    warning(paste0(
      'light is NA on ', sum(na_light), ' row(s), on ', length(na_dates), ' day(s): ',
      paste(listed, collapse=', '),
      if(length(na_dates) > length(listed)) paste0(', and ', length(na_dates) - length(listed), ' more') else '',
      '. Days with missing light (and possibly the day after) will be dropped when ',
      'fitted. Light recorded as NA in darkness should be set to 0 before formatting.'),
      call.=FALSE)
  }

  # the light-window check needs raw light, so it runs before light becomes
  # the within-day proportion; alignment drops the failing days
  light_check_failed <- mm_light_check_2s(
    out$solar.time, out$light, out$travel.time, day_start_hour, prev_light_tolerance)
  out$light <- mm_lag_light_2s(out$solar.time, out$light, out$travel.time, day_start_hour)

  template <- mm_data(solar.time, DO.obs.up, DO.sat.up, DO.obs.down, DO.sat.down,
                       light, depth, temp.water, travel.time)
  for(col in names(template)) {
    out[[col]] <- u(out[[col]], get_units(template[[col]]))
  }
  # light here is the within-day proportion, not raw PAR -- see
  # metab_bayes_2s()'s data default, which overrides units the same way
  out$light <- u(v(out$light), NA)

  out <- as.data.frame(out[names(template)])
  attr(out, 'day_start_hour') <- day_start_hour
  attr(out, 'light_check_failed') <- light_check_failed
  attr(out, 'fill_share') <- fill_share
  out
}

#' Error clearly if a data.frame is missing any of a set of required columns
#'
#' @param df data.frame to check
#' @param required_cols character vector of column names \code{df} must have
#' @param arg_name used in the error message to identify which input failed
#' @keywords internal
#' @noRd
mm_check_required_cols <- function(df, required_cols, arg_name) {
  missing_cols <- setdiff(required_cols, names(df))
  if(length(missing_cols) > 0) {
    stop(paste0(arg_name, ' is missing these columns: ', paste(missing_cols, collapse=', ')), call.=FALSE)
  }
}
