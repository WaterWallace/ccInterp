# Combined Cumulative Interpolation Filter

Derivative of overlapping trapezoidally integrated datasets

## Usage

``` r
butterworthFilter(data)
```

## Arguments

- data:

  dataframe of posixct time (time in seconds) and an instantaneous value
  (per second i.e. cumecs)

## Value

dataframe with timestamp as posixct a trapezoidal integrated rate and
quality code if included.

## Details

Useful for detiding or denoising of data The overlapping averaging
windows allow multiple recalculations of the same data Which provides an
estimate of the uncertainty in applying the filter

## Examples

``` r
# set.seed(999)
# Generate some random data
df <- StevesCoolRandomTS()
#> [1] 0.9429238

# must be hourly intervals
bwf <- butterworthFilter(data.frame(df$Time, df$Signal+df$Noise))
plot(Signal+Noise ~ Time, data = df, col="grey")
lines(Signal ~ Time, data = df, col="red")
lines(Filtered ~ Date, data = bwf, col = "blue")

```
