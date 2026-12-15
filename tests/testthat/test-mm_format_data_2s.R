
# Small, hourly, traceable upstream/downstream/light data.frames -- easier to
# reason about exact drop counts and NA positions than the real (15-min,
# gappy) two_station_raw_example.
make_hourly <- function(start, n, ...) {
  data.frame(
    timestamp = as.POSIXct(start, tz="UTC") + as.difftime(seq_len(n) - 1, units="hours"),
    ...
  )
}

test_that("mm_format_data_2s errors clearly on missing required columns", {
  upstream <- make_hourly("2050-06-01 00:00:00", 3, DO.obs=1:3, DO.sat=4:6)
  downstream <- make_hourly("2050-06-01 00:00:00", 3, DO.obs=1:3, DO.sat=4:6,
                             temp.water=20, depth=0.5, travel.time=0.01)
  light <- make_hourly("2050-06-01 00:00:00", 3, light=100)

  expect_error(
    mm_format_data_2s(dplyr::select(upstream, -DO.sat), downstream, light),
    "upstream is missing these columns: DO.sat")
  expect_error(
    mm_format_data_2s(upstream, dplyr::select(downstream, -travel.time), light),
    "downstream is missing these columns: travel.time")
  expect_error(
    mm_format_data_2s(upstream, downstream, dplyr::select(light, -light)),
    "light is missing these columns: light")
})

test_that("a non-numeric column, including character DO.sat with literal \"NA\" strings, is a clear error rather than a silent fix", {
  upstream <- make_hourly("2050-06-01 00:00:00", 3, DO.obs=c(9.1, 9.2, 9.3),
                           DO.sat=c("9.9", "NA", "10.1"))
  downstream <- make_hourly("2050-06-01 00:00:00", 3, DO.obs=c(8.1, 8.2, 8.3), DO.sat=c(8.9, 9.0, 9.1),
                             temp.water=20, depth=0.5, travel.time=0.01)
  light <- make_hourly("2050-06-01 00:00:00", 3, light=c(100, 200, 300))

  expect_error(
    mm_format_data_2s(upstream, downstream, light),
    "upstream\\$DO.sat must be numeric, but is character")
})

test_that("a non-POSIXct timestamp, or a POSIXct timestamp with the wrong timezone, is a clear error", {
  downstream <- make_hourly("2050-06-01 00:00:00", 3, DO.obs=1:3, DO.sat=1:3 + 10,
                             temp.water=20, depth=0.5, travel.time=0.01)
  light <- make_hourly("2050-06-01 00:00:00", 3, light=1:3)

  upstream_char_ts <- make_hourly("2050-06-01 00:00:00", 3, DO.obs=1:3, DO.sat=1:3 + 10)
  upstream_char_ts$timestamp <- as.character(upstream_char_ts$timestamp)
  expect_error(
    mm_format_data_2s(upstream_char_ts, downstream, light),
    "upstream\\$timestamp must be of class POSIXct")

  upstream_wrong_tz <- make_hourly("2050-06-01 00:00:00", 3, DO.obs=1:3, DO.sat=1:3 + 10)
  upstream_wrong_tz$timestamp <- lubridate::with_tz(upstream_wrong_tz$timestamp, "America/Denver")
  expect_error(
    mm_format_data_2s(upstream_wrong_tz, downstream, light),
    "upstream\\$timestamp must have timezone 'UTC'")
})

test_that("upstream/downstream deployment windows are trimmed to their overlap, with one message naming the counts", {
  # downstream: 00:00-09:00 (10 rows). upstream & light both extend 2 hours
  # before and 2 hours after that window (14 rows each); only the 4
  # out-of-window rows in each should be dropped, and downstream (already
  # inside the overlap) should lose none.
  downstream <- make_hourly("2050-06-01 00:00:00", 10, DO.obs=1:10, DO.sat=1:10 + 10,
                             temp.water=20, depth=0.5, travel.time=0.01)
  upstream <- make_hourly("2050-05-31 22:00:00", 14, DO.obs=1:14, DO.sat=1:14 + 10)
  light <- make_hourly("2050-05-31 22:00:00", 14, light=1:14 * 10)

  expect_message(
    out <- mm_format_data_2s(upstream, downstream, light),
    "dropping 4 upstream row\\(s\\), 0 downstream row\\(s\\), 4 light row\\(s\\)")

  expect_equal(nrow(out), 10)
  # every downstream row still has a real upstream match after trimming (the
  # trimmed-in upstream rows fully cover downstream's window); light itself
  # is separately NA here because these 10 hourly rows don't fill either of
  # the two partial 06:00-06:00 days they span
  expect_false(any(is.na(v(out$DO.obs.up))))
})

test_that("no trimming and no dropped rows when inputs already share one deployment window (two_station_raw_example)", {
  down <- two_station_raw_example$downstream
  formatted <- formatted_raw_example_2s()
  out <- formatted$data

  # nothing is trimmed: the three inputs already share one deployment window
  expect_false(any(grepl('trimming to the shared', formatted$messages)))

  # no downstream row is dropped; filling bridges this record's short gaps,
  # so the output is a superset of downstream's timestamps
  expect_true(all(v(mm_snap_to_bin_2s(down$timestamp)) %in% v(out$solar.time)))
  expect_gte(nrow(out), nrow(down))
})

test_that("day_start_hour sets the day each light proportion is divided by", {
  # two midnight-to-midnight days: complete at day_start_hour=0, so no NA
  # light, while the default 06:00 boundary would leave partial edge days
  downstream <- make_hourly("2050-06-01 00:00:00", 48, DO.obs=8, DO.sat=9,
                             temp.water=20, depth=0.5, travel.time=0.01)
  upstream <- make_hourly("2050-06-01 00:00:00", 48, DO.obs=8, DO.sat=9)
  light <- make_hourly("2050-06-01 00:00:00", 48, light=1:48)
  out <- mm_format_data_2s(upstream, downstream, light, day_start_hour=0)
  day_sums <- tapply(v(out$light), mm_date_2s(v(out$solar.time), 0), sum)
  expect_equal(unname(as.vector(day_sums)), c(1, 1))
})

test_that("aligning with a different day_start_hour than formatting is an error", {
  downstream <- make_hourly("2050-06-01 00:00:00", 48, DO.obs=8, DO.sat=9,
                             temp.water=20, depth=0.5, travel.time=0.01)
  upstream <- make_hourly("2050-06-01 00:00:00", 48, DO.obs=8, DO.sat=9)
  light <- make_hourly("2050-06-01 00:00:00", 48, light=1:48)
  out <- mm_format_data_2s(upstream, downstream, light, day_start_hour=0)
  expect_error(mm_align_data_2s(out), "formatted with day_start_hour=0 but are being aligned with day_start_hour=6")
  expect_no_error(suppressMessages(mm_align_data_2s(out, day_start_hour=0)))
  # gap-filling formatted data keeps the recorded hour, so the check still applies
  expect_error(
    mm_align_data_2s(suppressMessages(mm_fill_gaps_2s(out))),
    "formatted with day_start_hour=0")
  # without the recorded hour, the light-window record can't be matched to days
  attr(out, 'day_start_hour') <- NULL
  expect_error(mm_align_data_2s(out), "malformed 'light_check_failed' attribute")
  attr(out, 'light_check_failed') <- NULL
  expect_no_error(suppressMessages(mm_align_data_2s(out)))
})

test_that("upstream and downstream with no overlapping window is an error", {
  downstream <- make_hourly("2050-06-01 00:00:00", 3, DO.obs=1:3, DO.sat=1:3 + 10,
                             temp.water=20, depth=0.5, travel.time=0.01)
  upstream <- make_hourly("2050-06-05 00:00:00", 3, DO.obs=1:3, DO.sat=1:3 + 10)
  light <- make_hourly("2050-06-01 00:00:00", 3, light=1:3)

  expect_error(mm_format_data_2s(upstream, downstream, light), "no overlapping deployment window")
})

test_that("records that overlap on the clock by less than the travel time are an error", {
  # upstream 00:00-05:00, downstream 05:00-10:00: one shared hour, but a
  # 0.5-day (12-hour) travel time sends every departure before 00:00
  upstream <- make_hourly("2050-06-01 00:00:00", 6, DO.obs=1:6, DO.sat=1:6 + 10)
  downstream <- make_hourly("2050-06-01 05:00:00", 6, DO.obs=1:6, DO.sat=1:6 + 10,
                             temp.water=20, depth=0.5, travel.time=0.5)
  light <- make_hourly("2050-06-01 00:00:00", 11, light=1:11)

  expect_error(
    mm_format_data_2s(upstream, downstream, light),
    "no downstream observation has a matching upstream observation once travel time is accounted for")
})

test_that("a downstream timestamp with no matching upstream/light bin is interpolated when short, NA when too long", {
  # upstream/light are missing bins that downstream has -- a real mid-series
  # gap. At an hourly timestep the 1-hour tolerance spans exactly one bin,
  # so one missing bin is bridged and two consecutive ones are not
  downstream <- make_hourly("2050-06-01 00:00:00", 8, DO.obs=1:8, DO.sat=1:8 + 10,
                             temp.water=20, depth=0.5, travel.time=0.01)
  drop_bins <- function(df, drop) df[!(v(df$timestamp) %in% drop), ]
  make_up <- function(drop) drop_bins(
    make_hourly("2050-06-01 00:00:00", 8, DO.obs=1:8, DO.sat=1:8 + 10), drop)
  make_lt <- function(drop) drop_bins(
    make_hourly("2050-06-01 00:00:00", 8, light=1:8 * 10), drop)

  one <- as.POSIXct("2050-06-01 02:00:00", tz="UTC")
  out <- suppressMessages(mm_format_data_2s(make_up(one), downstream, make_lt(one), fill_gaps=TRUE))

  # the row is still there and no longer NA: it is interpolated from its
  # neighbours (DO.obs.up 2 and 4 bracket the missing 3)
  expect_equal(nrow(out), 8)
  gap_row <- which(v(out$solar.time) == one)
  expect_false(any(is.na(v(out$DO.obs.up))))
  expect_equal(v(out$DO.obs.up)[gap_row], 3)

  # two consecutive missing bins exceed the tolerance, so the unmatched bin
  # is NA, never a lost row
  two <- one + as.difftime(c(0, 1), units="hours")
  expect_warning(
    out2 <- suppressMessages(mm_format_data_2s(make_up(two), downstream, make_lt(two), fill_gaps=TRUE)),
    "light is NA on 2 row\\(s\\)")

  expect_equal(nrow(out2), 8)
  gap_rows <- which(v(out2$solar.time) %in% two)
  expect_true(all(is.na(v(out2$DO.obs.up)[gap_rows])))
  expect_true(all(is.na(v(out2$DO.sat.up)[gap_rows])))
  expect_false(any(is.na(v(out2$DO.obs.up)[-gap_rows])))
})

test_that("gaps are not filled by default", {
  # the same one-bin gap that fill_gaps=TRUE bridges stays NA, and every share
  # in the fill-share table is 0
  downstream <- make_hourly("2050-06-01 00:00:00", 8, DO.obs=1:8, DO.sat=1:8 + 10,
                             temp.water=20, depth=0.5, travel.time=0.01)
  one <- as.POSIXct("2050-06-01 02:00:00", tz="UTC")
  upstream <- make_hourly("2050-06-01 00:00:00", 8, DO.obs=1:8, DO.sat=1:8 + 10)
  upstream <- upstream[upstream$timestamp != one, ]
  light <- make_hourly("2050-06-01 00:00:00", 8, light=1:8 * 10)

  expect_no_message(out <- mm_format_data_2s(upstream, downstream, light), message='filling gaps')
  expect_equal(nrow(out), 8)
  gap_row <- which(v(out$solar.time) == one)
  expect_true(is.na(v(out$DO.obs.up)[gap_row]))
  expect_true(is.na(v(out$DO.sat.up)[gap_row]))
  expect_true(all(attr(out, 'fill_share')$share == 0))
  # same as filling with a tolerance too short to bridge any gap
  zero_bins <- suppressMessages(mm_format_data_2s(upstream, downstream, light, fill_gaps=TRUE, max_gap_hours=1/60))
  expect_identical(out, zero_bins)

  expect_error(mm_format_data_2s(upstream, downstream, light, fill_gaps=NA), 'fill_gaps must be TRUE or FALSE')
  expect_error(mm_format_data_2s(upstream, downstream, light, fill_gaps=1), 'fill_gaps must be TRUE or FALSE')
})

test_that("gap-filling arguments set while fill_gaps is FALSE are reported as ignored", {
  downstream <- make_hourly("2050-06-01 00:00:00", 8, DO.obs=1:8, DO.sat=1:8 + 10,
                             temp.water=20, depth=0.5, travel.time=0.01)
  upstream <- make_hourly("2050-06-01 00:00:00", 8, DO.obs=1:8, DO.sat=1:8 + 10)
  light <- make_hourly("2050-06-01 00:00:00", 8, light=1:8 * 10)
  ignored <- 'ignored because fill_gaps is FALSE'

  expect_message(mm_format_data_2s(upstream, downstream, light, max_gap_hours=0.5), ignored)
  expect_message(mm_format_data_2s(upstream, downstream, light, warn_fill_share=0.5), ignored)
  expect_no_message(mm_format_data_2s(upstream, downstream, light), message=ignored)
  expect_no_message(
    mm_format_data_2s(upstream, downstream, light, fill_gaps=TRUE, max_gap_hours=0.5, warn_fill_share=0.5),
    message=ignored)
  # still validated, so a bad value fails before filling is switched on
  expect_error(suppressMessages(mm_format_data_2s(upstream, downstream, light, max_gap_hours=3)), "max_gap_hours")
})

test_that("the timestep is taken from downstream alone, so a coarser upstream/light is binned onto downstream's grid", {
  # downstream is hourly, upstream/light are 2-hourly: the three series have
  # different modal timesteps. Only downstream's is used, for all three, so
  # upstream's rows land on every other hourly bin. Were the timestep instead
  # re-detected per series, upstream's 2-hour bins would be numbered half as
  # far apart and would match downstream's hourly bins at the wrong rows.
  make_2hourly <- function(start, n, ...) {
    data.frame(
      timestamp = as.POSIXct(start, tz="UTC") + as.difftime((seq_len(n) - 1) * 2, units="hours"),
      ...
    )
  }
  downstream <- make_hourly("2050-06-01 00:00:00", 9, DO.obs=1:9, DO.sat=1:9 + 10,
                             temp.water=20, depth=0.5, travel.time=0.01)
  upstream <- make_2hourly("2050-06-01 00:00:00", 5, DO.obs=c(100,102,104,106,108), DO.sat=200)
  light <- make_2hourly("2050-06-01 00:00:00", 5, light=c(10,12,14,16,18))

  out <- suppressMessages(mm_format_data_2s(upstream, downstream, light, fill_gaps=TRUE))

  # downstream's row structure is preserved exactly
  expect_equal(nrow(out), 9)
  expect_equal(v(out$solar.time), downstream$timestamp)

  # upstream landed on bins 0,2,4,6,8 of downstream's hourly grid; the odd
  # bins in between are single-bin gaps, bridged by interpolation
  expect_equal(v(out$DO.obs.up), c(100,101,102,103,104,105,106,107,108))

  # (light is NA throughout here only because mm_lag_light_2s() reports a
  # within-day proportion and this 9-row fixture spans no 06:00-06:00 day)
})

test_that("a duplicate timestep bin in downstream is a clear error", {
  # 6 regularly-spaced rows (enough for mm_get_timestep()'s modal-timestep
  # detection to work cleanly) plus one extra row duplicating an existing bin
  downstream <- make_hourly("2050-06-01 00:00:00", 6, DO.obs=1:6, DO.sat=1:6 + 10,
                             temp.water=20, depth=0.5, travel.time=0.01)
  downstream <- rbind(downstream, downstream[3, ])
  upstream <- make_hourly("2050-06-01 00:00:00", 6, DO.obs=1:6, DO.sat=1:6 + 10)
  light <- make_hourly("2050-06-01 00:00:00", 6, light=1:6)

  expect_error(
    mm_format_data_2s(upstream, downstream, light),
    "downstream has more than one row in the same timestep bin")
})

test_that("mm_format_data_2s()'s output passes validation and runs end-to-end through mm_align_data_2s()/prepdata_bayes_2s() on the real, gappy two_station_raw_example", {
  out <- formatted_raw_example_2s()$data

  dat_list <- mm_validate_data(out, metab_class="metab_bayes_2s")
  expect_no_error(mm_validate_data_2station(dat_list$data))

  # the same route a fit takes: align, then drop days whose modeled values
  # fail day_tests, then prep. Skipping the middle step leaves NAs in the
  # matrices, mostly from upstream outages, and Stan rejects those outright
  sp <- specs(mm_name('bayes_2s'))
  aligned <- suppressMessages(mm_align_data_2s(out))
  filtered <- suppressMessages(mm_filter_valid_days_2s(aligned, day_tests=sp$day_tests))
  expect_gt(nrow(filtered$removed), 0) # this record does exercise the filter

  prep <- suppressMessages(prepdata_bayes_2s(filtered$data, specs=sp))
  expect_equal(prep$n_obs, 96) # 15-min timestep -> 96 obs per 06:00-06:00 day
  expect_gt(prep$n_days, 0)
  expect_equal(prep$n_days, length(unique(filtered$data$date)))
  for(varname in c('DO_obs_up','DO_sat_up','DO_obs_down','DO_sat_down','light','depth','temp_water','travel_time')) {
    expect_equal(dim(prep[[varname]]), c(prep$n_obs, prep$n_days), info=varname)
    expect_false(anyNA(prep[[varname]]), info=varname)
  }
})

test_that("mm_format_data_2s() output carries the fill-share table, one row per day present", {
  dat <- formatted_raw_example_2s()$data
  fill_share <- attr(dat, 'fill_share')
  days <- unique(mm_date_2s(unitted::v(dat$solar.time), mm_day_start_2s))
  expect_equal(nrow(fill_share), 964)
  expect_equal(fill_share$date, sort(days))
  expect_equal(sum(fill_share$share > formals(mm_format_data_2s)$warn_fill_share), 8)
})

test_that("a user's own already-formatted data (not built via mm_format_data_2s) passes validation independently", {
  # matches two_station_example's shape directly, with no provenance marker
  dat <- data.frame(
    solar.time = as.POSIXct("2050-06-01 00:00:00", tz="UTC") + as.difftime(0:9 * 5, units="mins"),
    DO.obs.up = rep(9, 10), DO.sat.up = rep(10, 10),
    DO.obs.down = rep(8.8, 10), DO.sat.down = rep(9.9, 10),
    light = rep(0.1, 10), depth = rep(0.5, 10), temp.water = rep(20, 10),
    travel.time = rep(0.01, 10))

  dat_list <- mm_validate_data(dat, metab_class="metab_bayes_2s")
  expect_no_error(mm_validate_data_2station(dat_list$data))
})

test_that("the formatted example's timestamps fall exactly on the 15-minute grid", {
  stamps <- as.numeric(v(two_station_example$solar.time))
  expect_true(all(stamps %% (15 * 60) == 0))
})

# missing light -----------------------------------------------------------

# two full 06:00-06:00 days of 5-minute data, dark at night, formatted, aligned,
# and passed through the default day tests. light_na gives the times whose raw
# light is NA
format_and_filter_2s <- function(light_na=NULL, ...) {
  raw <- as_raw_2s(make_2station_data(n=3 + 2 * 288))
  raw$light$light[raw$light$timestamp %in% light_na] <- NA
  out <- suppressMessages(mm_format_data_2s(raw$upstream, raw$downstream, raw$light, ...))
  suppressMessages(mm_filter_valid_days_2s(mm_align_data_2s(out)))
}

test_that("a day with missing light is dropped, and other days are unchanged", {
  noon <- as.POSIXct("2050-06-02 12:00:00", tz="UTC")
  expect_warning(
    gappy <- format_and_filter_2s(noon),
    "light is NA on 1 row\\(s\\), on 1 day\\(s\\): 2050-06-02\\. Days with missing light \\(and possibly the day after\\) will be dropped when fitted")
  complete <- format_and_filter_2s()

  expect_equal(gappy$removed$date, as.Date("2050-06-02"))
  expect_equal(gappy$removed$errors, "NAs in light")
  expect_identical(
    as.data.frame(gappy$data)[gappy$data$date == as.Date("2050-06-01"), ],
    as.data.frame(complete$data)[complete$data$date == as.Date("2050-06-01"), ])

  # filled while light is raw, the same gap keeps the day
  expect_no_warning(filled <- format_and_filter_2s(noon, fill_gaps=TRUE))
  expect_equal(nrow(filled$removed), 0)
  expect_equal(unique(filled$data$date), as.Date(c("2050-06-01", "2050-06-02")))
  expect_identical(filled$data$light, complete$data$light)

  # nighttime NA too long to fill (22:00-23:55, past the default one-hour
  # max_gap_hours) stays NA and still drops the day
  night <- as.POSIXct("2050-06-02 22:00:00", tz="UTC") +
    as.difftime((0:23) * 5, units="mins")
  expect_warning(
    unfilled <- format_and_filter_2s(night, fill_gaps=TRUE),
    "Light recorded as NA in darkness should be set to 0 before formatting", fixed=TRUE)
  expect_equal(unfilled$removed$date, as.Date("2050-06-02"))
  expect_equal(unfilled$removed$errors, "NAs in light")
})

test_that("prev_light_tolerance must be a single number from 0 to 0.1, and its default matches the internal constant", {
  expect_identical(formals(mm_format_data_2s)$prev_light_tolerance, mm_prev_light_tolerance_2s_default)
  raw <- as_raw_2s(make_2station_data())
  for(bad in list(NA_real_, -0.01, 0.11, c(0.01, 0.02), '0.01')) {
    expect_error(
      mm_format_data_2s(raw$upstream, raw$downstream, raw$light, prev_light_tolerance=bad),
      'prev_light_tolerance must be a single number from 0 to 0.1', fixed=TRUE)
  }
  expect_silent(mm_check_prev_light_tolerance_2s(0))
  expect_silent(mm_check_prev_light_tolerance_2s(0.1))
})
