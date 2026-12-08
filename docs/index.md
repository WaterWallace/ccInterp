# ccInterp

An R package implementing Cascading Cumulative Interpolation (CCI) for
hydrological and estuarine time-series processing.

## Installation

``` r
remotes::install_github("StephenWallace/ccInterp")
```

## Features

- Interval conversion using trapezoidal integration
- Quality-code propagation
- Despiking utilities
- CCI tidal filtering
- Godin filter implementation
- Butterworth filter implementation

## Example

``` r
library(ccInterp)
filtered <- ccInterpFilter(mydata)
```
