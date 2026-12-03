# PROGRESS — package and vignette refinement

Working log kept for continuity across sessions. Newest decisions at the bottom of each section.

## Sources located

- Original project backed up (unchanged) to `C:/GitHub/wasserstein-angular-clustering_ORIGINAL_2026-12-03`.
- Paper (latest LaTeX source, arXiv bundle, 2026-10-15):
  `~/Downloads/Clustering_Extremal_Dependence_Structures_via_Wasserstein_Distances_Between_Angular_Measures_arXiv.zip`
  (main text: `DataApplication.tex`, `SwissCatchementShort.tex`; details: `Supp_application.tex`).
- Swiss application scripts: `C:/Project_Clustering/R/climate_camel_application/`
  (01 download, 03 prepare L/M/Q*, 04 randomized ranks + runs declustering + W1 + PAM,
  `camels_ch_sensitivity_min50_final.R` = final paper baseline with 182 catchments, K = 2).
- Raw data: `C:/Project_Clustering/Data/CAMELS_CH/` (CAMELS-CH v0.8, Zenodo record 10354485).

## Paper facts used as reference targets (Swiss application, baseline)

- CAMELS-CH v0.8, observation-based series, 1998-09-01 to 2020-12-31.
- L = 3-day liquid precipitation (linear phase partition 0-2 °C), M = (SWE[t-3] - SWE[t])+,
  Q* = max(q[t], q[t+1], q[t+2]).
- Per-catchment randomized ranks (master seed 1992, catchment-specific seed), Pareto margins,
  L1 radius, upper 5 % radial exceedances, 3-day runs declustering (event max radius),
  2-D Aitchison coordinates, W1, PAM.
- 182 retained catchments (>= 10 years of complete triplets and >= 50 declustered events under every
  threshold/declustering specification of the paper).
- K = 2 retained (silhouette: K=2 0.2016, K=3 0.2025; K=2 chosen for stability).
- Medoids: C1 = 2210 (104 catchments, n = 123 events, chi(L,M)=0.13, chi(L,Q)=0.38, chi(M,Q)=0.21);
  C2 = 2181 (78 catchments, n = 133, chi = 0.09, 0.60, 0.13).

## Licensing

- CAMELS-CH v0.8: CC BY 4.0 (Zenodo record 10354485, DOI 10.5281/zenodo.10354485;
  concept DOI 10.5281/zenodo.7784632). Redistribution allowed with attribution.

## Decisions

1. **Exact reproduction requires three small, backward-compatible API additions.**
   The paper's Swiss pipeline uses randomized tie-breaking (≈33 % of rain and ≈62 % of melt
   values are zero), a type-8 radial quantile and 3-day runs declustering. With the package's
   type-7 threshold, 53 catchments change event counts, distances move by up to 0.047 and the
   silhouette ordering of K = 2 vs K = 3 flips (0.2016 / 0.1998 instead of 0.2016 / 0.2025).
   Shipping that would be a silent change of the paper's results, so:
   `angular_data(ties =, seed =, quantile_type =)` (defaults = previous behaviour),
   `decluster_runs()` and `[.angular_data` were added. Methodology unchanged.
2. **Entity-specific seeds** reuse the paper's construction (`entity_seed()`, internal), so
   results do not depend on which other catchments are analysed; the caller's RNG state is restored.
3. **Ship triplets (L, M, Q\*) rather than raw CAMELS-CH variables**: 5.0 MB (xz) vs 7.8 MB, and
   they are exactly the data the method consumes. `data-raw/camels_ch.R` rebuilds everything from
   the original Zenodo archive (md5 checked).
4. **Ship `catchment_distance` precomputed** (16,471 transport problems, ≈6 min). The vignette shows
   the exact call and recomputes a 4-catchment sub-block, checked with `all.equal()`.
5. **Retain K = 2** as in the paper (stability), while showing honestly that silhouette widths for
   K = 2 and 3 are almost equal. The sensitivity analysis is not reproduced (as requested).
6. **Finance**: removed printed `angular_data`/`dist` objects, the 6 × 6 distance table, the printed
   silhouette data frame, the verbose cluster summary, MDS ellipses and the long hidden grid
   illustration; added a distance heatmap (average-linkage order, display only), a membership table,
   a silhouette plot and MDS without equal aspect (the second MDS axis carries little variance).
7. **Interpretation text follows the paper's wording**; statements not supported by the paper
   (e.g. "direct transport on the simplex can also be effective", an Alpine/north map reading) were
   removed.
8. **Styling**: one self-contained stylesheet (`vignettes/wac.css`), no web fonts or JS; common
   ggplot2 theme and a colour-blind-safe two-cluster palette (Okabe–Ito blue/vermillion,
   circle/triangle) shared by both applications.

## Completed

- Phase 1: examination of package, vignette, paper and Swiss pipeline.
- Phase 2: API additions + tests (152 tests pass); Swiss datasets built and verified
  (distance matrix equals the paper's to 5e-15; medoids 2210/2181; sizes 104/78; χ values match).
- Phase 3–5: vignette rewritten (methodology in brief, finance revised, Swiss application,
  "using WAC with your own data"); rendered and inspected in a browser; figures fixed iteratively.
- Phase 6: `R CMD build` + `R CMD check --as-cran --no-manual`: 0 errors, 0 warnings, 1 NOTE
  (new submission / development version / GitHub URL 404 while the repository is private).
- Phase 7: NEWS.md, deliverables in `deliverables/`.

## Remaining / limitations

- Installed size 8.7 MB (data 7.5 MB: finance 2.6 MB + Swiss 5.2 MB); tarball 8.6 MB, above the
  usual CRAN 5 MB guideline if CRAN submission is ever intended.
- Vignette build time ≈ 20–30 s (declustering of 182 catchments); distances are precomputed.
- The paper's supplement states the silhouette "selected K = 3" while the main text retains K = 2;
  the vignette follows the main text.
- Catchment point locations are points on the catchment surface (not gauges); outlines simplified (250 m).
