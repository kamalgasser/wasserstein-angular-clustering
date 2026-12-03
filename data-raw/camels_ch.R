###############################################################################
# data-raw/camels_ch.R
#
# Builds the Swiss catchment datasets shipped with WAC from CAMELS-CH v0.8:
#
#   catchment_data        daily rain / melt / runoff triplets (L, M, Q*)
#   catchment_attributes  one row per catchment: names, location, attributes
#   catchment_boundaries  simplified catchment outlines for maps
#   catchment_distance    precomputed Wasserstein-Aitchison distances
#
# Source
#   Hoege, M. et al. (2023). Catchment attributes and hydro-meteorological
#   time series for large-sample studies across hydrologic Switzerland
#   (CAMELS-CH), version 0.8. Zenodo. doi:10.5281/zenodo.10354485.
#   Licence: Creative Commons Attribution 4.0 International (CC BY 4.0).
#
# The construction follows the Swiss catchment application of
#   Gasser, Segers and Ragone, "Clustering extremal dependence structures via
#   Wasserstein distances between angular measures".
#
# Usage (from the package root):
#   Rscript data-raw/camels_ch.R
# The CAMELS-CH archive (about 250 MB) is downloaded to data-raw/cache unless
# the environment variable CAMELS_CH_ZIP points to an existing copy of
# camels_ch.zip. Extra packages needed only here: sf, usethis, pkgload.
# Runtime: about 10 minutes, dominated by the pairwise distances.
###############################################################################

pkgload::load_all(".", quiet = TRUE)

# -----------------------------------------------------------------------------
# 1. Settings (identical to the paper)
# -----------------------------------------------------------------------------

zenodo_url <- "https://zenodo.org/records/10354485/files/camels_ch.zip?download=1"
zenodo_md5 <- "04f909d9904375647d030c4ab8ddfdbe"

analysis_start <- as.Date("1998-09-01")  # first month with SWE
analysis_end <- as.Date("2020-12-31")

minimum_days <- 3650L        # about ten years of complete triplets
minimum_events <- 50L        # declustered events, in every specification
seed <- 1992L                # master seed for randomized ranks
quantile_type <- 8L          # radial-threshold quantile used in the paper

# Baseline (first row) and the threshold / run-length specifications used in
# the paper; a catchment is retained when it has at least `minimum_events`
# declustered events under each of them.
specifications <- data.frame(
  extreme_fraction = c(0.05, 0.05, 0.05, 0.025, 0.10),
  run_length = c(3, 2, 6, 3, 3)
)

# -----------------------------------------------------------------------------
# 2. Obtain and unpack the archive
# -----------------------------------------------------------------------------

zip_path <- Sys.getenv("CAMELS_CH_ZIP", unset = "")

if (!nzchar(zip_path)) {
  dir.create(file.path("data-raw", "cache"), showWarnings = FALSE)
  zip_path <- file.path("data-raw", "cache", "camels_ch.zip")

  if (!file.exists(zip_path)) {
    old_timeout <- options(timeout = 3600)
    utils::download.file(zenodo_url, zip_path, mode = "wb")
    options(old_timeout)
  }
}

stopifnot(unname(tools::md5sum(zip_path)) == zenodo_md5)

unzip_dir <- file.path(tempdir(), "camels_ch")
listing <- utils::unzip(zip_path, list = TRUE)$Name
needed <- grep(
  paste0(
    "timeseries/observation_based/.*\\.csv$|",
    "static_attributes/CAMELS_CH_(topographic|climate_attributes_obs|",
    "hydrology_attributes_obs)|",
    "catchment_delineations/CAMELS_CH_catchments\\."
  ),
  listing,
  value = TRUE
)
utils::unzip(zip_path, files = needed, exdir = unzip_dir)

root <- file.path(unzip_dir, "camels_ch")

# -----------------------------------------------------------------------------
# 3. Daily event-scale triplets (L, M, Q*) for every catchment
# -----------------------------------------------------------------------------

lag <- function(x, k) c(rep(NA_real_, k), utils::head(x, -k))
lead <- function(x, k) c(utils::tail(x, -k), rep(NA_real_, k))

# Linear rain-snow partition: liquid fraction 0 below 0 C, 1 above 2 C.
liquid_fraction <- function(temperature) pmin(1, pmax(0, temperature / 2))

read_triplets <- function(path) {
  raw <- utils::read.csv(path, check.names = FALSE)
  raw$date <- as.Date(raw$date)
  raw <- raw[order(raw$date), , drop = FALSE]
  raw <- raw[raw$date >= analysis_start & raw$date <= analysis_end, ]

  clean <- function(x, nonnegative = TRUE) {
    x <- suppressWarnings(as.numeric(x))
    x[!is.finite(x)] <- NA_real_
    if (nonnegative) x[!is.na(x) & x < 0] <- NA_real_
    x
  }

  p <- clean(raw[["precipitation(mm/d)"]])
  temp <- clean(raw[["temperature_mean(degC)"]], nonnegative = FALSE)
  swe <- clean(raw[["swe(mm)"]])
  q <- clean(raw[["discharge_spec(mm/d)"]])

  liquid <- p * liquid_fraction(temp)

  # L: liquid precipitation on days t-2, t-1 and t (all three required).
  rain <- rowSums(cbind(liquid, lag(liquid, 1), lag(liquid, 2)))
  # M: positive net snow-water-equivalent depletion between t-3 and t.
  melt <- pmax(lag(swe, 3) - swe, 0)
  # Q*: largest specific discharge on days t, t+1 and t+2.
  runoff <- pmax(q, lead(q, 1), lead(q, 2))

  id <- sub("^CAMELS_CH_obs_based_([0-9]+)\\.csv$", "\\1", basename(path))
  complete <- is.finite(rain) & is.finite(melt) & is.finite(runoff)

  data.frame(
    catchment = rep(id, sum(complete)),
    date = raw$date[complete],
    rain = rain[complete],
    melt = melt[complete],
    runoff = runoff[complete],
    stringsAsFactors = FALSE
  )
}

files <- sort(list.files(
  file.path(root, "timeseries", "observation_based"),
  pattern = "\\.csv$",
  full.names = TRUE
))
stopifnot(length(files) == 331L)

triplets <- do.call(rbind, lapply(files, read_triplets))
triplets <- triplets[order(triplets$catchment, triplets$date), ]
rownames(triplets) <- NULL

# -----------------------------------------------------------------------------
# 4. Catchment selection (data availability only)
# -----------------------------------------------------------------------------

days <- table(triplets$catchment)
long_enough <- names(days)[days >= minimum_days]
candidates <- triplets[triplets$catchment %in% long_enough, ]
rownames(candidates) <- NULL

count_events <- function(extreme_fraction, run_length) {
  angular <- angular_data(
    candidates,
    id = "catchment",
    vars = c("rain", "melt", "runoff"),
    extreme_fraction = extreme_fraction,
    ties = "random",
    seed = seed,
    quantile_type = quantile_type
  )

  events <- decluster_runs(angular, time = candidates$date,
                           run_length = run_length)

  vapply(events, function(entity) sum(entity$extreme), integer(1))
}

event_counts <- mapply(
  count_events,
  specifications$extreme_fraction,
  specifications$run_length
)

retained <- rownames(event_counts)[apply(event_counts, 1L, min) >=
                                     minimum_events]

message(
  length(files), " catchments; ", length(long_enough), " with at least ",
  minimum_days, " complete days; ", length(retained), " retained."
)

catchment_data <- candidates[candidates$catchment %in% retained, ]
rownames(catchment_data) <- NULL

# -----------------------------------------------------------------------------
# 5. Precomputed baseline distances (upper 5 %, three-day runs)
# -----------------------------------------------------------------------------

catchment_events <- decluster_runs(
  angular_data(
    catchment_data,
    id = "catchment",
    vars = c("rain", "melt", "runoff"),
    extreme_fraction = 0.05,
    ties = "random",
    seed = seed,
    quantile_type = quantile_type
  ),
  time = catchment_data$date,
  run_length = 3
)

catchment_distance <- angular_distance(catchment_events,
                                       geometry = "aitchison")

# -----------------------------------------------------------------------------
# 6. Catchment attributes and locations
# -----------------------------------------------------------------------------

read_attributes <- function(name) {
  path <- file.path(root, "static_attributes", name)
  bytes <- readBin(path, "raw", file.size(path))
  encoding <- if (validUTF8(rawToChar(bytes))) "UTF-8" else "latin1"
  utils::read.csv(path, comment.char = "#", check.names = FALSE,
                  fileEncoding = encoding, stringsAsFactors = FALSE)
}

topography <- read_attributes("CAMELS_CH_topographic_attributes.csv")
climate <- read_attributes("CAMELS_CH_climate_attributes_obs.csv")
hydrology <- read_attributes("CAMELS_CH_hydrology_attributes_obs.csv")

attributes <- Reduce(
  function(a, b) merge(a, b, by = "gauge_id"),
  list(
    topography[, c("gauge_id", "gauge_name", "water_body_name", "country",
                   "area", "elev_mean", "slope_mean")],
    climate[, c("gauge_id", "frac_snow")],
    hydrology[, c("gauge_id", "hfd_mean")]
  )
)

attributes$gauge_id <- as.character(attributes$gauge_id)
attributes <- attributes[attributes$gauge_id %in% retained, ]
attributes$gauge_name <- gsub("_", " ", attributes$gauge_name)
attributes$water_body_name <- gsub("_", " ", attributes$water_body_name)

polygons <- sf::st_read(
  file.path(root, "catchment_delineations", "CAMELS_CH_catchments.shp"),
  quiet = TRUE
)
polygons$gauge_id <- as.character(polygons$gauge_id)
polygons <- polygons[polygons$gauge_id %in% retained, ]

# One representative point inside each catchment (as in the paper's map).
points <- sf::st_transform(
  suppressWarnings(sf::st_point_on_surface(polygons)),
  4326
)
coordinates <- data.frame(
  gauge_id = points$gauge_id,
  lon = round(sf::st_coordinates(points)[, "X"], 4),
  lat = round(sf::st_coordinates(points)[, "Y"], 4)
)

catchment_attributes <- merge(attributes, coordinates, by = "gauge_id")
names(catchment_attributes)[names(catchment_attributes) == "gauge_id"] <-
  "catchment"
catchment_attributes <- catchment_attributes[
  order(catchment_attributes$catchment),
  c("catchment", "gauge_name", "water_body_name", "country", "lon", "lat",
    "area", "elev_mean", "slope_mean", "frac_snow", "hfd_mean")
]
rownames(catchment_attributes) <- NULL
stopifnot(nrow(catchment_attributes) == length(retained))

# -----------------------------------------------------------------------------
# 7. Simplified outlines (exterior rings, about 250 m tolerance)
# -----------------------------------------------------------------------------

outlines <- sf::st_simplify(polygons, dTolerance = 250,
                            preserveTopology = TRUE)
outlines <- sf::st_transform(outlines, 4326)
outlines <- suppressWarnings(sf::st_cast(outlines, "POLYGON"))
outline_coordinates <- sf::st_coordinates(outlines)
outline_coordinates <- outline_coordinates[
  outline_coordinates[, "L1"] == 1, , drop = FALSE
]

feature <- outline_coordinates[, "L2"]
catchment_boundaries <- data.frame(
  catchment = outlines$gauge_id[feature],
  piece = as.integer(feature),
  lon = round(outline_coordinates[, "X"], 4),
  lat = round(outline_coordinates[, "Y"], 4),
  stringsAsFactors = FALSE
)
catchment_boundaries$piece <- as.integer(factor(
  catchment_boundaries$piece,
  levels = unique(catchment_boundaries$piece)
))
catchment_boundaries <- catchment_boundaries[
  order(catchment_boundaries$catchment, catchment_boundaries$piece),
]
rownames(catchment_boundaries) <- NULL

# -----------------------------------------------------------------------------
# 8. Save
# -----------------------------------------------------------------------------

usethis::use_data(
  catchment_data,
  catchment_attributes,
  catchment_boundaries,
  catchment_distance,
  compress = "xz",
  overwrite = TRUE
)
