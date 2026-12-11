#' Example two-station (VFTS) input data
#'
#' Example input for fitting a two-station (upstream/downstream, Variable Flow
#' Two-Station) metabolism model with \code{\link{metab_bayes_2s}}, for a
#' reach of the Colorado River in Glen Canyon. It is
#' \code{\link{two_station_raw_example}} formatted by
#' \code{\link{mm_format_data_2s}} with \code{fill_gaps = TRUE} and
#' otherwise default arguments.
#'
#' The record runs from 2008-03-01 19:00 to 2011-01-20 05:45 mean solar time
#' at a 15-minute timestep and includes gaps, some lasting days. Short gaps are
#' filled during formatting; longer gaps are left in place, and the days they
#' affect are dropped and reported when the data are aligned or fitted.
#'
#' At the default \code{day_start_hour} of 6, most March-October days are
#' also dropped at alignment: travel-time light windows at the start of
#' those days reach early-morning light before 06:00, which belongs to the
#' previous day. About 300 of the 964 days are kept.
#'
#' The upstream and downstream oxygen columns are contemporaneous: the
#' \code{DO.obs.up} value on a given row was measured at that row's own
#' \code{solar.time}, not at the earlier time the water left the upstream
#' station. Pairing each downstream observation with the upstream water that
#' became it is done during fitting, using \code{travel.time}; rows with no
#' upstream observation one travel time earlier (at the start of the record
#' and after each gap) are not modeled. Stored data must not have that shift
#' already applied.
#'
#' @format A data.frame with the 9 columns expected by
#'   \code{\link{metab_bayes_2s}}'s \code{data} argument, each carrying
#'   \code{\link[unitted]{unitted}} units:
#'   \describe{
#'     \item{solar.time}{POSIXct timestamp in mean solar time, with a
#'       nominal UTC timezone: the raw example's \code{timestamp}, snapped to
#'       the nearest 15-minute step}
#'     \item{DO.obs.up}{dissolved oxygen observed at the upstream station,
#'       mgO2 L^-1; \code{NA} where no upstream observation exists}
#'     \item{DO.sat.up}{dissolved oxygen at equilibrium saturation at the
#'       upstream station, mgO2 L^-1; \code{NA} where no upstream observation
#'       exists}
#'     \item{DO.obs.down}{dissolved oxygen observed at the downstream
#'       station, mgO2 L^-1}
#'     \item{DO.sat.down}{dissolved oxygen at equilibrium saturation at the
#'       downstream station, mgO2 L^-1}
#'     \item{light}{within-day light proportion: light summed over each row's
#'       upstream travel-time window and divided by that day's total light
#'       (Bishop et al. 2026 Eq. 2); unitless, range 0-1. \code{NA} for rows
#'       without upstream lead-in and for days that do not fill a 24-hour
#'       window. This is not the photosynthetically active radiation
#'       documented for \code{light} in \code{\link{mm_data}}.}
#'     \item{depth}{reach depth, m}
#'     \item{temp.water}{water temperature at the downstream station, degC}
#'     \item{travel.time}{reach travel time between the upstream and
#'       downstream stations, d}
#'   }
#'
#'   The data.frame also carries the attributes \code{day_start_hour} (6),
#'   \code{light_check_failed}, and \code{fill_share} that
#'   \code{\link{mm_format_data_2s}} records for
#'   \code{\link{mm_align_data_2s}}.
#'
#'   Fitting the full record at once is a long computation; subset to a few
#'   days for interactive use.
#'
#' @source Model inputs provided by the authors of Bishop, I.W., Deemer,
#'   B.R., Kennedy, T.A., Payn, R.A., Hall Jr, R.O. and Yackulic, C.B., 2026.
#'   A simplified two-station approach for modeling metabolism in dam
#'   tailwaters subject to diel flow variation. Limnology and Oceanography:
#'   Methods, p.e70066. \doi{10.1002/lom3.70066}
#'
#'   The published version of these data is the associated data release,
#'   \doi{10.5066/P13UHLAB}.
"two_station_example"

#' Raw, unformatted two-station (VFTS) input data
#'
#' The unformatted input from which \code{\link{two_station_example}} is
#' built: separate upstream, downstream, and light tables, not joined or
#' gap-filled, with light still as raw values rather than the within-day
#' proportion. Pass the three tables to \code{\link{mm_format_data_2s}},
#' with \code{fill_gaps = TRUE}, to produce
#' \code{\link{two_station_example}}.
#'
#' The upstream and downstream oxygen values at a given timestamp are
#' contemporaneous observations; the upstream travel-time shift is applied
#' during model fitting, not to stored data.
#'
#' \code{depth} and \code{travel.time} are shifted 7 hours earlier than in
#' the source to correct a time-zone mismatch in how its discharge was
#' joined; rows whose shifted values fall in a source gap are dropped.
#'
#' @format A named list of three data.frames. All three run from 2008-03-01
#'   19:04:53 to 2011-01-20 05:49:53 mean solar time at a 15-minute timestep,
#'   with gaps. Each has a \code{timestamp} column (POSIXct, mean solar time
#'   with a nominal UTC timezone, converted from the source's Arizona clock
#'   time at the downstream sonde's longitude) and measurement columns
#'   carrying \code{\link[unitted]{unitted}} units matching
#'   \code{\link{mm_data}}:
#'   \describe{
#'     \item{upstream}{\code{timestamp}; \code{DO.obs}, \code{DO.sat}
#'       (dissolved oxygen observed and at equilibrium saturation, mgO2
#'       L^-1)}
#'     \item{downstream}{\code{timestamp}; \code{DO.obs}, \code{DO.sat}
#'       (mgO2 L^-1); \code{temp.water} (degC); \code{depth} (m, with some
#'       \code{NA}s); \code{travel.time} (reach travel time, d)}
#'     \item{light}{\code{timestamp}; \code{light} (incident photosynthetic
#'       photon flux density, umol m^-2 s^-1), on the downstream sonde's
#'       timestamps, including rows dropped from \code{downstream} by the
#'       shift}
#'   }
#'
#' @source Model inputs for the Glen Canyon reach of the Colorado River,
#'   provided by the authors of Bishop et al. (2026),
#'   \doi{10.1002/lom3.70066}. The published version of these data is the
#'   associated data release, \doi{10.5066/P13UHLAB}.
"two_station_raw_example"
