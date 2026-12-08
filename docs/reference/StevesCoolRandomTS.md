# Steves Cool Random Timeseries

Generates a timeseries of random freshwater and tidal discharge

## Usage

``` r
StevesCoolRandomTS(
  maxFlow = 500 * runif(1),
  maxNoise = 500 * runif(1),
  obs = 1000,
  smoothed = TRUE,
  randomtimes = FALSE,
  tideInteractions = TRUE,
  d1d2ratio = NULL,
  eventmagnitude = NULL
)
```

## Arguments

- maxFlow:

  The upper limit of generated freshwater data

- maxNoise:

  The upper limit of generated tidal data

- obs:

  Roughly how many hours to simulate

- smoothed:

  applies godin filter to simulated flow when TRUE

## Value

dataframe with timestamp as posixct a trapezoidal integrated rate and
quality code if included.

## Details

Useful for examples and evaluating tide filters

## Examples

``` r
par(mfrow=c(3,1))
set.seed(999)
smoothPlot <- StevesCoolRandomTS(obs=1000)
#> [1] 1.077063
set.seed(999)
rough <- StevesCoolRandomTS(obs=1000, smoothed=FALSE)
#> [1] 1.077063
#> Error in approx(laggedts$Time, laggedts$TideInteraction, df$Time): need at least two non-NA values to interpolate
 plot(smoothPlot$Time, smoothPlot$Signal)
 lines(rough$Time, rough$Signal, col="red")
#> Error: object 'rough' not found
 plot(smoothPlot$Time, smoothPlot$Noise)
 plot(smoothPlot$Time, smoothPlot$Signal+smoothPlot$Noise)

 lines(rough$Time, rough$Signal+rough$Noise, col='red')
#> Error: object 'rough' not found
```
