#' International equity-market loss innovations
#'
#' A processed panel of daily loss innovations for 39 international equity
#' markets paired with the United States equity market. Daily log-returns were
#' obtained from Yahoo Finance. For each country, an AR(1)-GARCH(1,1) model
#' with Student-t innovations was fitted separately to the country returns and
#' to the United States returns observed on the corresponding common trading
#' dates. The standardized residuals were multiplied by minus one so that large
#' positive values represent unusually large market losses.
#'
#' @format A data frame with 173,130 rows and four variables:
#' \describe{
#'   \item{name}{
#'     Character identifier of the country or equity market.
#'   }
#'   \item{date}{
#'     Trading date.
#'   }
#'   \item{X1}{
#'     Negative standardized AR(1)-GARCH(1,1) residual for the United States
#'     equity-market return, fitted using the dates shared with the corresponding
#'     country.
#'   }
#'   \item{X2}{
#'     Negative standardized AR(1)-GARCH(1,1) residual for the corresponding
#'     country equity-market return.
#'   }
#' }
#'
#' @source Daily equity-index prices were downloaded from
#'   \url{https://finance.yahoo.com/}.
#'
#' @examples
#' data(finance_data)
#'
#' head(finance_data)
#' length(unique(finance_data$name))
#'
#' @keywords datasets
"finance_data"


#' Daily rain, snowmelt and runoff triplets for Swiss catchments
#'
#' Daily event-scale hydrometeorological variables for the 182 catchments of
#' hydrologic Switzerland analysed in the Swiss catchment application of the
#' accompanying paper. They are derived from the observation-based time series
#' of CAMELS-CH version 0.8 over 1 September 1998 to 31 December 2020, the
#' period in which snow water equivalent is available.
#'
#' For catchment \eqn{i} and day \eqn{t}, let \eqn{p}, \eqn{T}, \eqn{s} and
#' \eqn{q} denote catchment-mean precipitation (mm/d), mean air temperature
#' (degrees Celsius), snow water equivalent (mm) and observed specific
#' discharge (mm/d). With the liquid fraction \eqn{f(T) = \min\{1,
#' \max(0, T/2)\}},
#' \deqn{L_{i,t} = \sum_{j=0}^{2} p_{i,t-j} f(T_{i,t-j}),\qquad
#' M_{i,t} = \max(s_{i,t-3} - s_{i,t}, 0),\qquad
#' Q^\star_{i,t} = \max_{h \in \{0,1,2\}} q_{i,t+h}.}
#' Negative precipitation, snow water equivalent and discharge values were
#' treated as missing, missing values were never replaced, and only days on
#' which all three quantities are defined are included.
#'
#' Catchments were selected on data availability only: at least 3,650
#' complete days and at least 50 declustered extreme events under each of the
#' radial thresholds (upper 2.5, 5 and 10 percent) and declustering run
#' lengths (2, 3 and 6 days) considered in the paper. The construction is
#' reproduced by `data-raw/camels_ch.R` in the package sources.
#'
#' @format A data frame with 1,456,579 rows and five variables, sorted by
#'   catchment and date:
#' \describe{
#'   \item{catchment}{Character CAMELS-CH gauge identifier (`gauge_id`).}
#'   \item{date}{Date of the observation, \eqn{t}.}
#'   \item{rain}{\eqn{L}: liquid precipitation accumulated over days
#'     \eqn{t-2}, \eqn{t-1} and \eqn{t}, in mm.}
#'   \item{melt}{\eqn{M}: positive net depletion of snow water equivalent
#'     between days \eqn{t-3} and \eqn{t}, in mm. A proxy for snowpack water
#'     release, not a measured melt flux.}
#'   \item{runoff}{\eqn{Q^\star}: largest observed specific discharge on days
#'     \eqn{t}, \eqn{t+1} and \eqn{t+2}, in mm/d.}
#' }
#'
#' @source Höge, M., Kauzlaric, M., Siber, R., Schönenberger, U., Horton, P.,
#'   Schwanbeck, J., Floriancic, M. G., Viviroli, D., Wilhelm, S.,
#'   Sikorska-Senoner, A. E., Addor, N., Brunner, M., Pool, S., Zappa, M.
#'   and Fenicia, F. (2023). Catchment attributes and hydro-meteorological
#'   time series for large-sample studies across hydrologic Switzerland
#'   (CAMELS-CH), version 0.8. Zenodo. \doi{10.5281/zenodo.10354485}.
#'   Licensed under CC BY 4.0
#'   (\url{https://creativecommons.org/licenses/by/4.0/}); the variables
#'   above are derived from the original series. Precipitation and
#'   temperature: MeteoSwiss; snow water equivalent: WSL Institute for Snow
#'   and Avalanche Research SLF; discharge: Swiss Federal Office for the
#'   Environment (FOEN) and agencies of neighbouring countries.
#'
#' @references Höge, M. et al. (2023). CAMELS-CH: hydro-meteorological time
#'   series and landscape attributes for 331 catchments in hydrologic
#'   Switzerland. *Earth System Science Data*, 15, 5755--5784.
#'   \doi{10.5194/essd-15-5755-2023}.
#'
#' @seealso [catchment_attributes], [catchment_boundaries],
#'   [catchment_distance].
#'
#' @examples
#' data(catchment_data)
#'
#' head(catchment_data)
#' length(unique(catchment_data$catchment))
#'
#' @keywords datasets
"catchment_data"


#' Attributes and locations of the Swiss catchments
#'
#' Names, locations and selected static attributes of the 182 catchments in
#' [catchment_data], taken from CAMELS-CH version 0.8. None of these
#' attributes is used to construct angular measures or clusters; they serve
#' for mapping and for interpreting clusters afterwards.
#'
#' @format A data frame with 182 rows and 11 variables:
#' \describe{
#'   \item{catchment}{Character CAMELS-CH gauge identifier, as in
#'     [catchment_data].}
#'   \item{gauge_name}{Name of the gauging station.}
#'   \item{water_body_name}{Name of the gauged river.}
#'   \item{country}{Country of the gauging station (ISO code).}
#'   \item{lon, lat}{Longitude and latitude (WGS 84, degrees) of a point
#'     guaranteed to lie inside the catchment polygon.}
#'   \item{area}{Catchment area, in km\eqn{^2}.}
#'   \item{elev_mean}{Mean catchment elevation, in m above sea level.}
#'   \item{slope_mean}{Mean catchment slope, in degrees.}
#'   \item{frac_snow}{Fraction of precipitation falling while the
#'     temperature is below 0 degrees Celsius (observation based).}
#'   \item{hfd_mean}{Mean half-flow date: number of days after 1 October
#'     needed for cumulative discharge to reach half of the annual
#'     discharge.}
#' }
#'
#' @source CAMELS-CH version 0.8 (Höge et al., 2023),
#'   \doi{10.5281/zenodo.10354485}, licensed under CC BY 4.0. Point
#'   locations were derived from the catchment delineations with
#'   `sf::st_point_on_surface()`; see `data-raw/camels_ch.R`.
#'
#' @seealso [catchment_data], [catchment_boundaries].
#'
#' @examples
#' data(catchment_attributes)
#'
#' summary(catchment_attributes$elev_mean)
#'
#' @keywords datasets
"catchment_attributes"


#' Simplified outlines of the Swiss catchments
#'
#' Polygon vertices of the 182 catchments in [catchment_data], for drawing
#' maps with [ggplot2::geom_polygon()] without spatial packages. Catchments
#' are nested, so outlines overlap.
#'
#' @format A data frame with one row per polygon vertex and four variables:
#' \describe{
#'   \item{catchment}{Character CAMELS-CH gauge identifier.}
#'   \item{piece}{Integer identifying one polygon; use it as the `group`
#'     aesthetic.}
#'   \item{lon, lat}{Longitude and latitude (WGS 84, degrees).}
#' }
#'
#' @source CAMELS-CH version 0.8 catchment delineations (Höge et al., 2023),
#'   \doi{10.5281/zenodo.10354485}, licensed under CC BY 4.0. Exterior rings
#'   simplified with a 250 m tolerance; see `data-raw/camels_ch.R`.
#'
#' @examples
#' data(catchment_boundaries)
#'
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggplot2::ggplot(
#'     catchment_boundaries,
#'     ggplot2::aes(lon, lat, group = piece)
#'   ) +
#'     ggplot2::geom_polygon(fill = NA, colour = "grey60") +
#'     ggplot2::coord_quickmap()
#' }
#'
#' @keywords datasets
"catchment_boundaries"


#' Wasserstein-Aitchison distances between the Swiss catchments
#'
#' Precomputed pairwise distances between the empirical angular measures of
#' the 182 catchments in [catchment_data], provided because their
#' computation takes several minutes. They are obtained exactly as in the
#' paper and can be recomputed with:
#'
#' ```
#' events <- decluster_runs(
#'   angular_data(
#'     catchment_data,
#'     id = "catchment",
#'     vars = c("rain", "melt", "runoff"),
#'     extreme_fraction = 0.05,
#'     ties = "random",
#'     seed = 1992,
#'     quantile_type = 8
#'   ),
#'   time = catchment_data$date,
#'   run_length = 3
#' )
#'
#' angular_distance(events, geometry = "aitchison")
#' ```
#'
#' @format A `dist` object of size 182 labelled with catchment identifiers,
#'   as returned by [angular_distance()]. Its `"angular_settings"` attribute
#'   records the preparation settings.
#'
#' @source Derived from [catchment_data]; see `data-raw/camels_ch.R`.
#'
#' @examples
#' data(catchment_distance)
#'
#' fit <- angular_cluster(catchment_distance, k = 2)
#' fit
#'
#' @keywords datasets
"catchment_distance"
