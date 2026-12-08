# Change Interval

Trapezoidal integration of a time series

## Usage

``` r
changeInterval(
  ts,
  dt = 1,
  Interval = "Daily",
  start = 0,
  end = 0,
  offset = 0,
  option = "fmean",
  rounded = TRUE,
  decimals = 3
)
```

## Arguments

- ts:

  dataframe of posixct time (time in seconds) and an instantaneous value
  (per second i.e. cumecs), and optionally a quality code

- dt:

  datatype of the input data, 1 = inst; 2 = fmean; 6 = insttotal default
  is 1 for instantaenous, the inputs can be randomly spaced in time. 2
  for fmean when you are converting evenly spaced forward means such as
  daily averages. 6 for rainfall, i.e. the total at this minute is 1
  tip.

- Interval:

  string or number, "Hourly", "Daily", "Monthly", "Annual", or a number
  of minutes.

- start:

  a timestamp written, that can be converted to posixct. i.e.
  "2016-12-17 05:00" or numeric, seconds since "1970-01-01" i.e.
  1481914800

- end:

  same as start

- offset:

  minutes to offset the averaging window, not the result for Interval
  "Annual", offset is the start month, i.e. 10 for October

- option:

  "fmean", "inst", "sum", "resample" fmean Calcaulte a forward mean,
  i.e. the daily mean for this day inst Calculate instantaenous values
  sum Accumulate daily i.e. to calculate a total or volume, units
  unchanged resample interpolate at intervals, no transformation

- rounded:

  round the time to the hour

- linearInterp:

  adds linearly interpolated points at new interval timestep leave as
  true, unpredictable result with false, particularly over long gaps

## Value

dataframe with tiemstamp as posixct a trapezoidal integrated rate and
quality code if included.

## Details

For downsampling intervals, for example hourly to daily.

## Examples

``` r

data(xy_data)
D <- within(xy_data, {
  x <- as.POSIXct(x * 60 * 60 * 24, origin = "1970-01-01")
})

plot(D[50:100, ])

# daily average of forward means
daily <- changeInterval(D, Interval = "Daily")
head(daily)
#>         Date  FMean
#> 2 2016-12-18 -2.175
#> 3 2016-12-19 -2.272
#> 4 2016-12-20 -0.503
#> 5 2016-12-21 -0.745
#> 6 2016-12-22 -2.691
#> 7 2016-12-23 -3.818
lines(daily)


#the same interval, but without automatically adjusting the offset to
#output by using "Daily" as interval
twentyfourhour <- changeInterval(D, Interval = 24 * 60)
head(twentyfourhour)
#>                  Date  FMean
#> 1 2016-12-17 01:00:00 -1.212
#> 2 2016-12-18 01:00:00 -1.997
#> 3 2016-12-19 01:00:00 -2.072
#> 4 2016-12-20 01:00:00 -0.283
#> 5 2016-12-21 01:00:00 -0.711
#> 6 2016-12-22 01:00:00 -2.634


# output an hourly forward mean (timestamp at beginning of period ),
hourly <- changeInterval(D, Interval = "Hourly", option = "fmean")
f.hourly <- approxfun(hourly$Date, hourly$FMean, method = "constant")
ts <- seq(hourly$Date[1], hourly$Date[nrow(hourly)], by = 10 * 60)
lines(ts, f.hourly(ts), col = "red")

# output an hourly instanaenous (timestamp in middle of averaging period ),
# offset average window by 30 minutes to output datapoints on the hour.
# essentially it is the average of the period 30 mins before and 30 mins
# after the timestamp.
hourlyInst <- changeInterval(D, Interval = "Hourly", offset = 0, option = "inst")
head(hourlyInst)
#>                  Date    Inst
#> 1 2016-12-17 02:00:00 -23.017
#> 2 2016-12-17 03:00:00  24.074
#> 3 2016-12-17 04:00:00  35.593
#> 4 2016-12-17 05:00:00  20.775
#> 5 2016-12-17 06:00:00  10.742
#> 6 2016-12-17 07:00:00   0.709
lines(hourlyInst, col = "orange")
```
