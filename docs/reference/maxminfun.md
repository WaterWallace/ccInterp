# Maximum or Minimum Value Within Aggregation Intervals

Looks up the maximum or minimum value in a reference time series
(\`refy\`) for each interval defined by \`newts\`.

## Usage

``` r
maxminfun(refx, refy, newts, option = "max", dt = 2, inputdt = 1)
```

## Arguments

- refx:

  Source timestamps.

- refy:

  Source values.

- newts:

  Target timestamps defining the output interval (e.g. hourly or daily).

- option:

  Character string specifying whether to return interval maxima
  (\`"max"\`) or interval minima (\`"min"\`).

- dt:

  Output data type:

  1

  :   Instantaneous

  2

  :   Forward mean

  3

  :   Trailing mean

  6

  :   Instantaneous total

- inputdt:

  Input data type of \`refx\`/\`refy\`:

  1

  :   Instantaneous

  2

  :   Forward mean

  3

  :   Trailing mean

  6

  :   Instantaneous total

  For example, if the input data are instantaneous observations
  (\`inputdt = 1\`) and hourly forward means are being produced (\`dt =
  2\`), the function will return the maximum or minimum value within
  each hourly averaging interval.

## Value

A vector containing the maximum or minimum value for each interval
defined by \`newts\`.

## Details

This is primarily intended for propagating quality codes when averaging
data. For example, if hourly means are calculated from instantaneous
observations, the maximum quality code within each averaging period can
be assigned to the aggregated value.

For forward means, a timestamp of 10:00 represents the period from 10:00
to 11:00. The function will therefore return the maximum or minimum
value occurring within that interval.

The function can also be used to calculate interval maxima or minima,
such as daily maximum or daily minimum values.

## Examples

``` r
longts <- seq(0, 500, by = 1)

# Create a random time series
randts <- runif(length(longts), min = 0, max = 1000)

plot(longts, randts)
lines(longts, randts, col = "grey")

# New interval time series
intervalts <- seq(0, 500, by = 20)

intervalMax <- maxminfun(
  longts,
  randts,
  intervalts,
  option = "max"
)

f.max <- approxfun(intervalts, intervalMax, method = "constant")
lines(longts, f.max(longts), col = "red")

intervalMin <- maxminfun(
  longts,
  randts,
  intervalts,
  option = "min"
)

f.min <- approxfun(intervalts, intervalMin, method = "constant")
lines(longts, f.min(longts), col = "purple")

```
