# Combined Cumulative Interpolation Filter

Derivative of overlapping trapezoidally integrated datasets

## Usage

``` r
godinFilter(x)
```

## Arguments

- x:

  vector of equally spaced interval data

## Value

dataframe with timestamp as posixct a trapezoidal integrated rate and
quality code if included.

## Details

Useful for detiding or denoising of data The overlapping averaging
windows allow multiple recalculations of the same data Which provides an
estimate of the uncertainty in applying the filter

## Examples

``` r
data <- cumsum(rnorm(1000))
data <- data * c(0, data[-length(data)])
plot(data)
lines(godinFilter(data), col="red")
```
