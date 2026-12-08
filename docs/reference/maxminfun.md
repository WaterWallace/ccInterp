# MaxMin Function

function for looking up the maximum y-value in a reference dataset, for
a time at time of newts

## Usage

``` r
maxminfun(refx, refy, newts, option = "max", dt = 2, inputdt = 1)
```

## Arguments

- refx:

  source x input.

- refy:

  source y input.

- newts:

  target x interval i.e. hourly/daily.

- option:

  "max" or "min" to return interval max or interval min.

- dt:

  data type, 1 = inst, 2 = forward mean, 6 = insttotal

## Value

vector of interpolated ref data at time of newts

## Details

newts will be a forward looking mean, i.e. 10:00, 11:00, 12:00.. 10:00
will be the mean between 10:00 and 11:00 And the function result will be
the maximum in the reference period between 10:00 and 11:00 This is
useful for quality coded data that has been averaged. the maximum
quality code can be extracted from the original data and applied to the
averaged data. also useful for a daily maximum value or a daily minimum
value

## Examples

``` r
longts <- seq(0, 500, by = 1)
# create a random timeseries
randts <- runif(length(longts), min = 0, max = 1000)

plot(longts, randts)
lines(longts, randts, col = "grey")

# new interval timeseries
intervalts <- seq(0, 500, by = 20)

intervalMax <- maxminfun(longts, randts, intervalts)
f.max <- approxfun(intervalMax, method = "constant")
lines(f.max(longts), col = "red")

intervalMin <- maxminfun(longts, randts, intervalts, option = "min")
f.min <- approxfun(intervalMin, method = "constant")
lines(f.min(longts), col = "red")

```
