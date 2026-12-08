#' Maximum or Minimum Value Within Aggregation Intervals
#'
#' Looks up the maximum or minimum value in a reference time series
#' (`refy`) for each interval defined by `newts`.
#'
#' This is primarily intended for propagating quality codes when
#' averaging data. For example, if hourly means are calculated from
#' instantaneous observations, the maximum quality code within each
#' averaging period can be assigned to the aggregated value.
#'
#' For forward means, a timestamp of 10:00 represents the period from
#' 10:00 to 11:00. The function will therefore return the maximum or
#' minimum value occurring within that interval.
#'
#' The function can also be used to calculate interval maxima or minima,
#' such as daily maximum or daily minimum values.
#'
#' @param refx Source timestamps.
#' @param refy Source values.
#' @param newts Target timestamps defining the output interval
#'   (e.g. hourly or daily).
#' @param option Character string specifying whether to return interval
#'   maxima (`"max"`) or interval minima (`"min"`).
#' @param dt Output data type:
#'   \describe{
#'     \item{1}{Instantaneous}
#'     \item{2}{Forward mean}
#'     \item{3}{Trailing mean}
#'     \item{6}{Instantaneous total}
#'   }
#' @param inputdt Input data type of `refx`/`refy`:
#'   \describe{
#'     \item{1}{Instantaneous}
#'     \item{2}{Forward mean}
#'     \item{3}{Trailing mean}
#'     \item{6}{Instantaneous total}
#'   }
#'
#'   For example, if the input data are instantaneous observations
#'   (`inputdt = 1`) and hourly forward means are being produced
#'   (`dt = 2`), the function will return the maximum or minimum value
#'   within each hourly averaging interval.
#'
#' @return A vector containing the maximum or minimum value for each
#'   interval defined by `newts`.
#'
#' @examples
#' longts <- seq(0, 500, by = 1)
#'
#' # Create a random time series
#' randts <- runif(length(longts), min = 0, max = 1000)
#'
#' plot(longts, randts)
#' lines(longts, randts, col = "grey")
#'
#' # New interval time series
#' intervalts <- seq(0, 500, by = 20)
#'
#' intervalMax <- maxminfun(
#'   longts,
#'   randts,
#'   intervalts,
#'   option = "max"
#' )
#'
#' f.max <- approxfun(intervalts, intervalMax, method = "constant")
#' lines(longts, f.max(longts), col = "red")
#'
#' intervalMin <- maxminfun(
#'   longts,
#'   randts,
#'   intervalts,
#'   option = "min"
#' )
#'
#' f.min <- approxfun(intervalts, intervalMin, method = "constant")
#' lines(longts, f.min(longts), col = "purple")
#'
#' @export
maxminfun <- function(refx, refy, newts, option = "max", dt = 2, inputdt = 1) {
  # dt is output datatrans, default 2 (forward mean)
  # assuming you're inputting instantaenous data
  originalnewts <- newts
  newts <- as.data.frame(newts)
  oldts <- data.frame(refx, refy)

  # outputting instantaneous data isn't really possible, it's just a forward
  #mean that has been offset in time.
  if (dt == 1) {
    offs <- median(diff(as.numeric(newts[,1])))
    newts[,1] <- newts[,1] - offs / 2
  }

  if(inputdt == 3 | inputdt == 1) # trailing mean
  {
    offs <- median(diff(as.numeric(newts[,1])))
    newts[,1] <- newts[,1] + offs
  }
  if(inputdt == 6) {
    # max neighbor
    lagged <- oldts %>% mutate(lag = lag(refy,1)) %>% mutate(lead = lead(refy,1))
    if (option == "max"){
      oldts$refy <- pmax(lagged$lag, lagged$lead, na.rm = TRUE)
    }else if (option == "min"){
      oldts$refy <- pmin(lagged$lag, lagged$lead, na.rm = TRUE)
    }else{
      stop("option must be min or max")
    }
  }
  targetfloor <- approx(newts[,1], lag(newts[,1],1), oldts[,1], f=1, method = "constant", rule = 2)$y %>% as.POSIXct() #floor of target timeseries
  targetceiling <- approx(newts[,1], lead(newts[,1],1), oldts[,1], f=0, method = "constant", rule = 2)$y %>% as.POSIXct() #ceiling of target timeseries

  if(dt == 1 | dt == 6 | dt == 2)
  {
    targethour <- targetfloor
  }else if(dt == 3)
  {
    targethour <- targetceiling
  }

  # add max QC for period to df
  QC <- maxfun(targethour, oldts[, 2], newts[, 1], option = option)

  return(QC)
}
