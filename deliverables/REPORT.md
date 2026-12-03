# WAC refinement — report

## Deliverables (this folder)

| File | Content |
|:--|:--|
| `WAC_0.0.0.9001.tar.gz` | Source package built with `R CMD build` (vignette included) |
| `getting-started-with-wac.html` | Rendered vignette |
| `getting-started-with-wac.Rmd`, `wac.css` | Vignette source and stylesheet (copies of `vignettes/`) |
| `R_CMD_check.log` | `R CMD check --as-cran --no-manual` log |

The revised package source is the repository itself; an unchanged copy of the original
is at `C:/GitHub/wasserstein-angular-clustering_ORIGINAL_2026-12-03`.
`PROGRESS.md` records decisions, and `NEWS.md` lists the user-visible changes.

## Package changes

All existing calls behave as before (the defaults reproduce the previous results; all 102
original tests pass). The additions are needed to reproduce the paper's Swiss analysis
exactly:

- `angular_data()` takes three new arguments:
  - `ties = c("average", "random")`, for random tie-breaking of zero-inflated margins;
  - `seed`, which makes tie-breaking reproducible with entity-specific seeds and leaves the session's RNG untouched;
  - `quantile_type`, for the radial threshold (default 7; the paper uses 8).
- `decluster_runs(x, time, run_length = 3)` is new: runs declustering that keeps the largest radius of each event.
- `[.angular_data` is new: subsets entities while keeping the class and settings.
- `print.angular_data()` reports random ties and declustering.
- There are 50 new tests (152 in total, all passing).

## New datasets (CAMELS-CH v0.8, CC BY 4.0, attribution in every help page)

| Object | Content |
|:--|:--|
| `catchment_data` | 1,456,579 daily triplets (rain L, melt M in mm; runoff Q* in mm/day) for 182 catchments, 1998-09-05 to 2020-12-29 |
| `catchment_attributes` | Names, location, area, mean elevation, slope, snow fraction, half-flow date |
| `catchment_boundaries` | Simplified catchment outlines (lon/lat) for maps |
| `catchment_distance` | Precomputed 182 × 182 Wasserstein–Aitchison `dist` |

- `data-raw/camels_ch.R` rebuilds all four datasets from the Zenodo archive. It checks the md5 and applies the paper's selection rule.
- The rebuilt distances equal the paper's matrix (maximum difference 5e-15).
- PAM with K = 2 gives medoids 2210 and 2181, cluster sizes 104 and 78, 123 and 133 events, and the same χ̂ values as the paper.

## Vignette

- **Structure:**
  - introduction with a workflow table;
  - a short methodology section (angular measures, Aitchison coordinates, W1, PAM and silhouette);
  - installation;
  - two applications;
  - "Using WAC with your own data".
- **Finance:**
  - removed: printed objects and matrices, the silhouette data frame, the verbose summaries, the MDS ellipses and the 270-line hidden illustration;
  - added: a distance heatmap, a silhouette plot, a membership table, a labelled MDS plot and restyled medoid densities.
- **Swiss application (new):**
  - context;
  - data;
  - ties and declustering, with an illustrative figure;
  - distances, with a verified recomputation of a sub-block;
  - silhouette and the choice of K = 2;
  - map;
  - medoid simplices annotated with χ̂;
  - external attributes.
  - The sensitivity analysis is omitted, as requested.
- **Presentation:**
  - one self-contained stylesheet and one common ggplot2 theme;
  - a colour-blind-safe two-cluster palette shared by both applications;
  - 10 numbered, captioned figures; long plotting code is folded into "Show the code" blocks.

## Check results

- **`R CMD check --as-cran`:** 0 errors, 0 warnings, 1 NOTE. The NOTE covers three things:
  - new submission;
  - development version number;
  - the GitHub URL returns 404, presumably because the repository is not public yet.
- **Tests:** 152 pass.
- **Vignette:** rebuilds in about 20–30 s.

## Limitations

- **Size:** installed size is 8.7 MB (data 7.5 MB) and the tarball is 8.6 MB. Both are above CRAN's usual 5 MB guideline if a submission is planned.
- **Precomputed distances:** the Swiss distances are precomputed, because a full recomputation takes about 6 minutes.
- **K = 2 vs K = 3:** the silhouette slightly favours K = 3 (0.2025 vs 0.2016). As in the paper's main text, K = 2 is retained for stability. The supplement's wording ("silhouette selected K = 3") is consistent with this but could be harmonized.
- **Map:** catchment symbols are points on the catchment surface, not gauge locations, and the outlines are simplified (250 m tolerance).
