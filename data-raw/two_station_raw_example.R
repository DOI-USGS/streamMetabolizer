# Builds data/two_station_raw_example.rda from the paper authors' model
# inputs for the Glen Canyon reach. Not run automatically as
# part of the package build/check; run manually (with the package root as the
# working directory, after devtools::load_all()) whenever the example dataset
# needs to be regenerated. data-raw/two_station_example.R builds
# two_station_example from this dataset, so run this script first.
#
# Source: Glen_Canyon_sM_model_inputs.rds, the paper authors' model inputs
# (Bishop et al. 2026, doi:10.1002/lom3.70066). The
# published version of these data is the data release doi:10.5066/P13UHLAB;
# this file is not part of that release. Not included in the package; the
# script expects it at ../2_station/Data_2.0/ relative to the package root.
#
# The source is already split into the three tables this dataset ships
# (upstream, downstream, light) and uses package column names apart from its
# time column. Source times are Arizona clock time (America/Phoenix, UTC-7
# year round). This script renames, cleans, trims, and converts them to mean
# solar time with calc_solar_time() at the downstream sonde's longitude; mean
# solar time is a constant offset here, so stamps keep 15-minute spacing but
# fall off the quarter hour, and mm_format_data_2s() snaps them. No joining,
# lagging, gap filling, or light conversion -- those belong to
# mm_format_data_2s().

library(dplyr)
library(unitted)

# In the source, depth and travel.time (both derived from Lees Ferry
# discharge) sit 7 hours late relative to DO and light: discharge stamped in
# UTC was joined to Arizona-time rows. Each row takes the values stored
# TRAVEL_SHIFT_STEPS 15-minute steps later, putting them back on the sonde
# clock to match the timing of the published model runs. Applied to clock
# times, before conversion, so steps stay exact whole seconds.
TRAVEL_SHIFT_STEPS <- 28

# downstream sonde, Bishop et al. (2026) Methods. All three tables share one
# clock, so one longitude converts them all
SITE_LONGITUDE <- -111.584648

# The source runs to 2025; the example keeps about its first three years to
# keep the package data small.
# window_end is the last clock time whose solar time snaps before 06:00 solar
# on 2011-01-20, so the record ends on a whole 06:00-06:00 day (the default
# day_start_hour)
window_end <- as.POSIXct('2011-01-20 06:15:00', tz='America/Phoenix')
last_bin <- as.POSIXct('2011-01-20 05:45:00', tz='UTC')

src <- readRDS(file.path('..', '2_station', 'Data_2.0', 'Glen_Canyon_sM_model_inputs.rds'))

# --- rename, clean ----------------------------------------------------------

# depth and travel.time arrive with a stray names attribute; drop it
clean <- function(df) {
  df <- as.data.frame(df)
  for(col in names(df)) names(df[[col]]) <- NULL
  df <- rename(df, timestamp = datetime)
  if(lubridate::tz(df$timestamp) != 'America/Phoenix') stop('expected source times in America/Phoenix')
  df
}
upstream <- clean(src$upstream)
downstream <- clean(src$downstream)
light <- clean(src$light)

if(TRAVEL_SHIFT_STEPS != 0) {
  # matched by time, not row position, so a shift never crosses a gap
  # silently. Rows whose shifted source time is missing have no depth or
  # travel.time and are dropped, leaving an ordinary gap
  idx <- match(
    as.numeric(downstream$timestamp) + TRAVEL_SHIFT_STEPS * 15 * 60,
    as.numeric(downstream$timestamp))
  downstream$depth <- downstream$depth[idx]
  downstream$travel.time <- downstream$travel.time[idx]
  downstream <- downstream[!is.na(idx), ]
}

# --- trim -------------------------------------------------------------------

# start at the first timestamp upstream and downstream share, so formatting
# has nothing to trim
window_start <- min(as.POSIXct(
  intersect(upstream$timestamp, downstream$timestamp), tz='America/Phoenix'))
in_window <- function(df) filter(df, timestamp >= window_start, timestamp <= window_end)
upstream <- in_window(upstream)
downstream <- in_window(downstream)
light <- in_window(light)

# --- checks (on clock times, where steps are whole seconds) -----------------

check_times <- function(df, name) {
  steps <- diff(as.numeric(df$timestamp))
  if(any(duplicated(df$timestamp))) stop(name, ': duplicate timestamps')
  if(any(steps <= 0) || any(steps %% 900 != 0)) stop(name, ': timestamps not on ascending 15-minute steps')
  if(max(df$timestamp) != window_end) stop(name, ': does not end at ', window_end)
}
check_times(upstream, 'upstream')
check_times(downstream, 'downstream')
check_times(light, 'light')
tt <- downstream$travel.time
if(anyNA(tt) || any(tt < 0.05 | tt > 1)) stop('travel.time outside 0.05-1 day, or NA')

# --- convert to mean solar time ---------------------------------------------

to_solar <- function(df) {
  df$timestamp <- calc_solar_time(df$timestamp, longitude=SITE_LONGITUDE)
  df
}
upstream <- to_solar(upstream)
downstream <- to_solar(downstream)
light <- to_solar(light)

if(max(mm_snap_to_bin_2s(downstream$timestamp)) != last_bin) {
  stop('downstream does not end in the ', last_bin, ' solar-time bin')
}

# --- attach units -----------------------------------------------------------

# timestamp is mean solar time with a nominal UTC timezone, tagged NA and
# still named "timestamp" rather than reusing mm_data()'s 'solar.time'
# column. light is raw incident PPFD, so it takes mm_data()'s 'light' units
# as is
attach_mm_units <- function(df, ...) {
  template <- mm_data(...)
  for(col in names(template)) {
    df[[col]] <- u(df[[col]], get_units(template[[col]]))
  }
  df$timestamp <- u(df$timestamp, NA)
  as.data.frame(df[c('timestamp', names(template))])
}

upstream <- attach_mm_units(upstream, DO.obs, DO.sat)
downstream <- attach_mm_units(downstream, DO.obs, DO.sat, temp.water, depth, travel.time)
light <- attach_mm_units(light, light)

# --- save -------------------------------------------------------------------

two_station_raw_example <- list(
  upstream = upstream,
  downstream = downstream,
  light = light)

usethis::use_data(two_station_raw_example, overwrite=TRUE, compress='xz')
