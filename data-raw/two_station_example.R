# Builds data/two_station_example.rda by formatting two_station_raw_example
# with mm_format_data_2s(), gap filling on, otherwise default arguments. Not run automatically as part of
# the package build/check; run manually (with the package root as the working
# directory, after devtools::load_all()) whenever the example dataset needs to
# be regenerated, and after data-raw/two_station_raw_example.R.
#
# Source data and their corrections (including the depth/travel.time time
# shift) are described in data-raw/two_station_raw_example.R.
#
# The saved object is the formatted (not aligned) data: unitted columns, with
# the day_start_hour, light_check_failed, and fill_share attributes that
# mm_align_data_2s() reads. Because it is built by the package's own
# formatting, regenerate it whenever mm_format_data_2s() changes behavior.

# read from disk, not the lazy-loaded copy, so a raw example regenerated in
# this session is the one formatted
load(file.path('data', 'two_station_raw_example.rda'))
raw <- two_station_raw_example

two_station_example <- mm_format_data_2s(raw$upstream, raw$downstream, raw$light, fill_gaps=TRUE)

usethis::use_data(two_station_example, overwrite=TRUE, compress='xz')
