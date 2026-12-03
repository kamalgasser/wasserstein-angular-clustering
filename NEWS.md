# WAC 0.0.0.9001

## New features

* `angular_data()` gains three arguments, all with backward-compatible
  defaults:
  - `ties = "random"` breaks tied values at random when computing empirical
    ranks, which avoids artificial point masses for margins with many zeros;
  - `seed` makes random tie-breaking reproducible, with an entity-specific
    seed so the result for one entity does not depend on the others;
  - `quantile_type` selects the `stats::quantile()` convention for the radial
    threshold (default `7`, as before).
* New `decluster_runs()` reduces serially dependent radial exceedances to one
  observation per extreme event (runs declustering).
* New `[` method for `angular_data` objects, so subsets of entities keep their
  class and settings.

## Data

* New CAMELS-CH-derived data sets for the Swiss catchment application of the
  accompanying paper: `catchment_data`, `catchment_attributes`,
  `catchment_boundaries` and the precomputed `catchment_distance`. They are
  redistributed under CC BY 4.0; `data-raw/camels_ch.R` rebuilds them from
  the original archive.

## Documentation

* The vignette has been restructured: a shorter methodological overview, a
  revised equity-market application (distance heatmap instead of printed
  matrices), a new Swiss catchment application with a map, and a checklist for
  applying WAC to new data. It uses a dedicated stylesheet.
