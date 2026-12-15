#' moveLocError calculator for state space model locations with latlon confidence intervals
#'
#' Converts per-location latitude and longitude confidence limits (e.g. from a state space model
#' fitted with aniMotum, or posterior percentiles from a Bayesian geolocation model) into the
#' standard deviation of the location error in metres, which is what movegroup(moveLocError)
#' expects. For each location it measures the distance from the centre point (lon, lat) to the
#' four limit points (lon, lat975), (lon975, lat), (lon, lat025) and (lon025, lat), takes their
#' mean, and divides it by the normal quantile matching the confidence level `ci` (1.96 for 95
#' percent limits).
#'
#' @author Simon Dedman, \email{simondedman@@gmail.com}
#'
#' @importFrom dplyr select
#' @importFrom rlang set_names
#' @importFrom sf st_as_sf st_set_crs st_transform st_distance
#' @importFrom stats qnorm
#' @importFrom tidyselect everything
#'
#' @export moveLocErrorCalc
#'
#' @param x Data frame or tibble with lats and lons and their high and low confidence interval 
#' counterparts.
#' @param loncol Name of longitude column in x, character. Default "lon".
#' @param latcol Name of latitude column in x, character. Default "lat".
#' @param latloncrs CRS of x, default 4326, numeric.
#' @param projectedcrs Default NULL: distances are measured on the globe (great circle distance in
#' metres, via sf), so no projection is needed and results are correct anywhere. Optionally a
#' metric CRS (numeric EPSG code) to project to and measure straight-line distances in, as in
#' versions before 2026.11 (which defaulted to 32617, UTM zone 17N). A projection that doesn't
#' preserve distance in your region (e.g. Web Mercator, 3857, or a UTM zone far from your data)
#' distorts the result.
#' @param lon025 Name of the lower confidence limit longitude column in x (the 2.5 percent limit
#' when ci = 0.95), character. Default "lon025".
#' @param lon975 Name of the upper confidence limit longitude column in x (the 97.5 percent limit
#' when ci = 0.95), character. Default "lon975".
#' @param lat025 Name of the lower confidence limit latitude column in x (the 2.5 percent limit
#' when ci = 0.95), character. Default "lat025".
#' @param lat975 Name of the upper confidence limit latitude column in x (the 97.5 percent limit
#' when ci = 0.95), character. Default "lat975".
#' @param ci Confidence level of the limits in x, a single number between 0 and 1. Default 0.95,
#' i.e. limits at about +-1.96 standard errors, as produced by adding and subtracting 1.96 x SE to
#' aniMotum state space model locations, or by 2.5 and 97.5 percent posterior percentiles. Use
#' 0.6827 (i.e. pnorm(1) - pnorm(-1)) if your limits are +-1 SE.
#'
#' @return Numeric vector, one value per row of x: the standard deviation of the location error in
#' metres, for use in movegroup::movegroup(moveLocError). Rows whose limits
#' equal the location (e.g. exact GPS fixes) return 0, which movegroup replaces with 0.00001.
#'
#' @details Use on your data object from movegroup::movegroup(data). The functions movegroup passes
#' moveLocError to (move::brownian.bridge.dyn, move::brownian.motion.variance.dyn, move::dynBGB,
#' move::dynBGBvariance) treat it as the standard deviation of a normally distributed location
#' error, not as a confidence interval half-width. Versions of moveLocErrorCalc before 2026.11
#' returned the half-width (about 1.96 x SE for 95 percent limits), overestimating the location
#' error by that factor. The conversion assumes normally distributed errors, with limits placed
#' symmetrically around the location. If your limits are percentiles of a skewed posterior
#' distribution, the result is an approximation of the standard deviation.
#'
#' If you have no confidence limits (raw GPS, raw Argos without a state space model, acoustic
#' telemetry), do not use this function: pass a standard deviation in metres directly to
#' movegroup(moveLocError). See the "Location error" section of the vignette for values by data
#' type. The sources, quotes, and arithmetic behind those values are in
#' system.file("Misc", "location_error_sources.md", package = "movegroup") and, for boat GPS in
#' active tracking, system.file("Misc", "boat_gps_sources.md", package = "movegroup").
#'
#' @examples
#' data(argosFiltered)
#' myMoveLocError <- moveLocErrorCalc(argosFiltered)
#' # limits built as +-1 SE instead of +-1.96 SE:
#' # myMoveLocError <- moveLocErrorCalc(myData, ci = pnorm(1) - pnorm(-1))
#'

# moveLocError calculator for ARGOS / state space models resulting in 95% latlon confidence intervals
# Simon Dedman, simondedman@gmail.com, simondedman.com, 2023-07-26
moveLocErrorCalc <- function(x,
                             loncol = "lon",
                             latcol = "lat",
                             latloncrs = 4326,
                             projectedcrs = NULL,
                             lon025 = "lon025",
                             lon975 = "lon975",
                             lat025 = "lat025",
                             lat975 = "lat975",
                             ci = 0.95
) { # open moveLocErrorCalc function

  # confidence level of the limits in x, e.g. 0.95 for limits at +-1.96 SE
  if (!is.numeric(ci) || length(ci) != 1 || is.na(ci) || ci <= 0 || ci >= 1) {
    stop("ci must be a single number between 0 and 1, e.g. 0.95 for 95% confidence limits")
  }

  # build reproject function for later use
  reproject <- function(x,
                        loncol = loncol,
                        latcol = latcol,
                        latloncrs = latloncrs,
                        projectedcrs = projectedcrs) {
    x <- sf::st_as_sf(x, coords = c(loncol, latcol)) |>
      sf::st_set_crs(latloncrs) # latlon degrees sf object
    # projectedcrs NULL: stay in latlon, so st_distance returns great circle distances in metres.
    # 2026-11-23: previously always projected (default UTM 17N), distorting distances far from it.
    if (!is.null(projectedcrs)) x <- sf::st_transform(x, projectedcrs) # eastings northings metres
    x <- dplyr::select(x, -tidyselect::everything()) # remove all columns. Geometry protected & retained
    return(x)
  }
  
  tracksfmean <- reproject(x = x,
                           loncol = loncol,
                           latcol = latcol,
                           latloncrs = latloncrs,
                           projectedcrs = projectedcrs)
  
  meanMoveLocDist <- list(
    # x[[col]] not x[, col]: on a tibble x[, col] stays a named tibble column, breaking the static names
    data.frame(loncol = x[[loncol]], latcol = x[[lat975]]), # U
    data.frame(loncol = x[[lon975]], latcol = x[[latcol]]), # R
    data.frame(loncol = x[[loncol]], latcol = x[[lat025]]), # D # static names since this is only internal use
    data.frame(loncol = x[[lon025]], latcol = x[[latcol]]) # L # allows static name call in reproject function below
  ) |>
    rlang::set_names(c("U", "R", "D", "L")) |> # set names of list elements
    lapply(function(x) reproject(x = x,
                                 loncol = "loncol", # x[1]
                                 latcol = "latcol", # x[2]
                                 latloncrs = latloncrs,
                                 projectedcrs = projectedcrs
    )) |>
    lapply(
      function(vertextrack) { # distance from vertices to centre
        sf::st_distance(
          x = tracksfmean,
          y = vertextrack,
          by_element = TRUE
        )
      }
    ) |>
    lapply(as.numeric) |> # drop units
    do.call(what = cbind) |> # matrix of 4 columns, one row per location
    rowMeans() # make row means
  # 2026-11-23: was purrr::map_df(~.x) |> rowMeans(), which for a 1-row x returned the 4 distances
  # instead of their mean.

  rm(tracksfmean)

  # convert CI half-width to standard deviation, which is what move::brownian.bridge.dyn() and
  # move::dynBGB() expect as location error (they square it and use it as a normal variance).
  # Vital Heim, 2026-11-16: half-widths were previously returned, overestimating by ~1.96x.
  meanMoveLocSD <- meanMoveLocDist / stats::qnorm(1 - (1 - ci) / 2)

  return(meanMoveLocSD)
} # close moveLocErrorCalc function
