# Changelog

## bioregion 1.5.0.9000

This is a list of changes made in the development/GitHub version of the
package between **bioregion 1.5.0** (CRAN release 2026-10-10) and the
next CRAN release.

- New function
  [`eval_tree()`](https://bioRgeo.github.io/bioregion/reference/eval_tree.md)
  to evaluate the fit and the shape of a tree (output of `hclu_*()`
  functions, `hclust` object, or any tree convertible with
  [`stats::as.hclust()`](https://rdrr.io/r/stats/as.hclust.html)) with
  respect to a dissimilarity matrix. Six metrics are available:
  cophenetic correlation coefficient (`ccc`), mean squared difference
  (`msd`), space distortion ratio (`sdr`), agglomerative coefficient
  (`ac`), chaining coefficient (`cc`) and tree balance (`tb`). Metrics
  are computed in C++ without building the cophenetic matrix, and only
  the requested metrics are calculated. A per-site table can also be
  returned (`by_sites = TRUE`).
- Fixed a bug in `node_type` attribute in `netclu_` and
  [`site_species_subset()`](https://bioRgeo.github.io/bioregion/reference/site_species_subset.md)
  functions ([\#44](https://github.com/bioRgeo/bioregion/issues/44)).
- Added Infomap version 2.16.0.
- Multiple bug fixes following recent name changes in
  bioregionalization_metrics(): fixed
  [`print()`](https://rdrr.io/r/base/print.html) outputs of
  [`find_optimal_n()`](https://bioRgeo.github.io/bioregion/reference/find_optimal_n.md),
  fixed the `cluster_info` of
  [`hclu_diana()`](https://bioRgeo.github.io/bioregion/reference/hclu_diana.md),
  re-implemented the inclusion of the output of
  [`find_optimal_n()`](https://bioRgeo.github.io/bioregion/reference/find_optimal_n.md)
  into `n_clust` argument of
  [`cut_tree()`](https://bioRgeo.github.io/bioregion/reference/cut_tree.md),
  [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md)
  and
  [`hclu_diana()`](https://bioRgeo.github.io/bioregion/reference/hclu_diana.md)
  (documented but broke in recent updates), fixed
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`str()`](https://rdrr.io/r/utils/str.html) on the output of
  [`site_species_metrics()`](https://bioRgeo.github.io/bioregion/reference/site_species_metrics.md),
  which did not list the `silhouette` metric and, for
  [`str()`](https://rdrr.io/r/utils/str.html), the `prop_endemics`
  metric), fixed [`print()`](https://rdrr.io/r/base/print.html) on the
  output of
  [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md).
- New [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for all
  clustering outputs
  ([`?plot.bioregion.clusters`](https://bioRgeo.github.io/bioregion/reference/plot.bioregion.clusters.md)),
  with three types of plots (`plot_type`):
  - `"bars"`, for all algorithms: one bar per cluster, made of one
    square per site, and, if bipartite, one circle per species.
  - `"tree"`, for
    [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md),
    [`hclu_diana()`](https://bioRgeo.github.io/bioregion/reference/hclu_diana.md)
    and
    [`cut_tree()`](https://bioRgeo.github.io/bioregion/reference/cut_tree.md)
    (the default for these functions), and for nested partitions such as
    the levels of
    [`netclu_infomap()`](https://bioRgeo.github.io/bioregion/reference/netclu_infomap.md).
    The clusters are shown as colored bars under the tree (one bar per
    partition) instead of rectangles.
  - `"cluster_tree"`: the tree drawn down to the clusters, with the bar
    of each cluster at the tip of its branch (the default for
    hierarchical
    [`netclu_infomap()`](https://bioRgeo.github.io/bioregion/reference/netclu_infomap.md)).
  - cool customizations for all three plots, check out the visualization
    vignette.
  - arguments that do not apply to the chosen plot (e.g., `collapse` for
    bars) are ignored with a warning.
- **Breaking change**: in
  [`map_bioregions()`](https://bioRgeo.github.io/bioregion/reference/map_bioregions.md),
  a numeric `partition_index` now gives the number of the partition (`1`
  for the first partition) instead of its column in
  `bioregionalization$clusters` (where the first partition was `2`).
  Code using numbers must subtract 1 from them; names are not affected.
  A message recalls this change the first time numbers are used in a
  session.
- [`bioregion_colors()`](https://bioRgeo.github.io/bioregion/reference/bioregion_colors.md)
  now ranks clusters of the same size by name, with numbers sorted as
  numbers (`2.1`, `2.2`, …, `2.10`), instead of by their order of
  appearance, and its `colors` element lists clusters in the same order.
- With `map_as_output = TRUE`,
  [`map_bioregions()`](https://bioRgeo.github.io/bioregion/reference/map_bioregions.md)
  now adds the colors of
  [`bioregion_colors()`](https://bioRgeo.github.io/bioregion/reference/bioregion_colors.md)
  to its output when the bioregionalization has them: one column per
  partition, named after the partition with the suffix `_color` (e.g.,
  `K_3_color`), to reuse the colors in custom maps.
- [`map_bioregions()`](https://bioRgeo.github.io/bioregion/reference/map_bioregions.md)
  now uses the default colors of
  [`bioregion_colors()`](https://bioRgeo.github.io/bioregion/reference/bioregion_colors.md)
  when the bioregionalization has no colors (instead of the default
  colors of `sf`), so that colors match among the package visualization
  functions when default parameters are used.

## bioregion 1.5.0

This is a list of changes made in the development/GitHub version of the
package between **bioregion 1.4.0** (CRAN release 2026-03-29) and
**bioregion 1.5.0** (CRAN release 2026-10-10).

- The tree evaluation function is now implemented in C++ to be faster
  across all methods in
  [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md).
- The iterative hierarchical consensus tree is now available on its own
  with the new function
  [`ihct()`](https://bioRgeo.github.io/bioregion/reference/ihct.md). In
  [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md),
  the default of `optimal_tree_method` is now called `"ihct`“” which now
  runs 5 to 7 times faster. The former name `"iterative_consensus_tree"`
  is still accepted and gives the same result (PR
  [\#38](https://github.com/bioRgeo/bioregion/issues/38)).
- Integrated fixes for the upcoming release of dbscan 1.2.7 (PR
  [\#37](https://github.com/bioRgeo/bioregion/issues/37)).
- Minor fix to the map_bioregions() documentation
  ([\#35](https://github.com/bioRgeo/bioregion/issues/35)).
- Improved get_pairwise_membership efficiency (PR
  [\#32](https://github.com/bioRgeo/bioregion/issues/32)).
- Metric names have been changed to snake_case in
  [`site_species_metrics()`](https://bioRgeo.github.io/bioregion/reference/site_species_metrics.md),
  [`bioregion_metrics()`](https://bioRgeo.github.io/bioregion/reference/bioregion_metrics.md)
  and
  [`bioregionalization_metrics()`](https://bioRgeo.github.io/bioregion/reference/bioregionalization_metrics.md).
  The package is being progressively standardized on snake_case metric
  names. Old metric names are still accepted as inputs but are converted
  to snake_case in outputs.
- [`find_optimal_n()`](https://bioRgeo.github.io/bioregion/reference/find_optimal_n.md)
  has been updated. `bioregionalizations`argument changed to
  `evaluation_df`.
- [`bioregionalization_metrics()`](https://bioRgeo.github.io/bioregion/reference/bioregionalization_metrics.md)
  has been updated. The `anosim` metric (along with the associated
  p-value) is now computed with `vegan`. The `eval_metric` argument
  changed to `eval_metrics` and `net` to `comat`. `col_sites`,
  and`col_species` arguments are now deprecated.
- Relaxed matching controls in
  [`site_species_metrics()`](https://bioRgeo.github.io/bioregion/reference/site_species_metrics.md)
  and
  [`bioregion_metrics()`](https://bioRgeo.github.io/bioregion/reference/bioregion_metrics.md).

## bioregion 1.4.0

This is a list of changes made between **bioregion 1.3.0** (CRAN release
2026-01-23) and **bioregion 1.4.0** (CRAN release 2026-03-29).

- [`bioregion_metrics()`](https://bioRgeo.github.io/bioregion/reference/bioregion_metrics.md)
  has been updated. It now supports multiple bioregionpartitions and
  spatial coherence can be computed using either the size orthe area of
  the largest contiguous component. The `col_bioregion` argumentis now
  deprecated.
- `map_bioregion()` has been reformatted: `bioregionalization` argument
  changed to `partition_index`, `clusters` to `bioregionalization`,
  `geometry` to `map` and `write_clusters` to `map_as_output`.
- `map_bioregion()` can now handle `terra` inputs (`terra` added in
  `Suggests`).
- `clusters` argument changed to `bioregionalization` in
  [`site_species_subset()`](https://bioRgeo.github.io/bioregion/reference/site_species_subset.md).
- Added `seed` argument to
  [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md)
  (issue [\#10](https://github.com/bioRgeo/bioregion/issues/10)).
- Fixed invalid input, control and output in
  [`nhclu_affprop()`](https://bioRgeo.github.io/bioregion/reference/nhclu_affprop.md)
  (issue [\#14](https://github.com/bioRgeo/bioregion/issues/14)).

## bioregion 1.3.0

This is a list of changes made between **bioregion 1.2.0** (CRAN release
2025-01-31) and **bioregion 1.3.0** (CRAN release 2026-01-23).

***Function changes***

- Added the `inputs$data_type` field to all clustering outputs to
  explicitly track whether original co-occurrence data were
  occurrence-based or abundance-based. This field is automatically
  determined based on the algorithm type and the
  similarity/dissimilarity metric used.
- Added the `inputs$node_type` field to all clustering outputs to
  explicitly indicate whether the clustering includes only sites or both
  sites and species. This changes include the hidden `node_type`
  attributes.
- [`site_species_metrics()`](https://bioRgeo.github.io/bioregion/reference/site_species_metrics.md)
  has been thoroughly reformatted and now provides:
  species-per-bioregions metrics, species-in-bioregionalization metrics,
  site-per-chorotypes metrics, site-in-chorological classification
  metrics, site-per-bioregions metrics, and site-in-bioregionalization
  metrics, all of which are rigorously defined in the corresponding
  vignette.
- [`site_species_subset()`](https://bioRgeo.github.io/bioregion/reference/site_species_subset.md)
  has been simplified taking advantage on `inputs$node_type`.
- Renamed the class `bioregion.pairwise.metric` to `bioregion.pairwise`.
- Added a `verbose` argument to all talkative functions allowing users
  to control the display of progress messages.
- [`bioregionalization_metrics()`](https://bioRgeo.github.io/bioregion/reference/bioregionalization_metrics.md)
  now returns a `data.frame` (columns `partition`, `n_bioregions`, then
  one column per metric) instead of a `list` with an `evaluation_df`
  element. Code that used `x$evaluation_df` should now use `x` directly.

***New features***

- Added export of the function
  [`exportGDF()`](https://bioRgeo.github.io/bioregion/reference/exportGDF.md)
  with documentation and tests.
- Added
  [`bioregion_colors()`](https://bioRgeo.github.io/bioregion/reference/bioregion_colors.md)
  to provide consistent bioregion color palettes for use across multiple
  visualizations (maps, networks, graphs, etc.).
- Updated
  [`map_bioregions()`](https://bioRgeo.github.io/bioregion/reference/map_bioregions.md)
  to handle bioregion colors.
- Added a generic function
  [`summary()`](https://rdrr.io/r/base/summary.html) for a clearer
  display of results.
- Added
  [`bind_pairwise()`](https://bioRgeo.github.io/bioregion/reference/bind_pairwise.md)
  to combine pairwise (dis)similarity objects.
- Added
  [`as_bioregion_pairwise()`](https://bioRgeo.github.io/bioregion/reference/as_bioregion_pairwise.md)
  to replace and improve upon
  [`betapart_to_bioregion()`](https://bioRgeo.github.io/bioregion/reference/betapart_to_bioregion.md),
  which is now deprecated.
- Added a comparison with other R packages for computing dissimilarity
  metrics in tutorial 3 (*Pairwise similarity/dissimilarity metrics*).

***Bug fixes***

- Fixed an tibble input problem with
  [`net_to_mat()`](https://bioRgeo.github.io/bioregion/reference/net_to_mat.md)
  (issue [\#11](https://github.com/bioRgeo/bioregion/issues/11)).
- Fixed a problem in `inputs$pairwise_metric` when numeric `index` in
  all clustering outputs.
- Modified the `keep_trials` argument in
  [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md)
  and fixed a potential issue with randomized matrix storage.

## bioregion 1.2.0

This is a list of changes made between **bioregion 1.1.1** (CRAN release
2024-04-19) and **bioregion 1.2.0** (CRAN release 2025-01-31).

- Added affinity propagation algorithm
  ([`nhclu_affprop()`](https://bioRgeo.github.io/bioregion/reference/nhclu_affprop.md)).

- Added a new method in
  [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md)
  to construct a consensus tree called Iterative Hierarchical Consensus
  Tree (IHCT). This resolves issues related to the order of sites in the
  distance matrix and builds a consensus hierarchical tree with
  meaningful topology.

- Made many changes to functions related to
  [`hclu_hierarclust()`](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md)
  due to this major update.

- Updated generic functions to provide `plot` and `print` methods for
  [`hclu_diana()`](https://bioRgeo.github.io/bioregion/reference/hclu_diana.md).

- Added
  [`site_species_metrics()`](https://bioRgeo.github.io/bioregion/reference/site_species_metrics.md)
  to the package and workflow.

- Added
  [`bioregion_metrics()`](https://bioRgeo.github.io/bioregion/reference/bioregion_metrics.md)
  to the package and workflow.

- Renamed `subset_node()` to
  [`site_species_subset()`](https://bioRgeo.github.io/bioregion/reference/site_species_subset.md).

- Added indices `Cz` to
  [`site_species_metrics()`](https://bioRgeo.github.io/bioregion/reference/site_species_metrics.md).

- Updated
  [`install_binaries()`](https://bioRgeo.github.io/bioregion/reference/install_binaries.md):

  - Archive `bin.zip` now stored on GitHub and backed up on NextCloud.
  - Added Infomap version 2.8.0.
  - Added argument `download_only` to execute only the download step.  

- Added `check_install` argument to
  [`netclu_infomap()`](https://bioRgeo.github.io/bioregion/reference/netclu_infomap.md),
  [`netclu_louvain()`](https://bioRgeo.github.io/bioregion/reference/netclu_louvain.md),
  and
  [`netclu_oslom()`](https://bioRgeo.github.io/bioregion/reference/netclu_oslom.md).

- Added
  [`betapart_to_bioregion()`](https://bioRgeo.github.io/bioregion/reference/betapart_to_bioregion.md)
  to the package.

- Added
  [`compare_bioregionalizations()`](https://bioRgeo.github.io/bioregion/reference/compare_bioregionalizations.md)
  to the package.

- Added
  [`bioregionalization_metrics()`](https://bioRgeo.github.io/bioregion/reference/bioregionalization_metrics.md)
  to the package.

- Updated documentation, vignettes, and tests.

- Modified the way seeds are generated for
  [`nhclu_clara()`](https://bioRgeo.github.io/bioregion/reference/nhclu_clara.md)
  and
  [`nhclu_clarans()`](https://bioRgeo.github.io/bioregion/reference/nhclu_clarans.md).

## bioregion 1.1.1

This is a list of changes made between **bioregion 1.1.0** (CRAN release
2024-03-19) and **bioregion 1.1.1** (CRAN release 2024-04-19).

- Added hierarchy support for Louvain (C++).
- Added `seed` argument to stochastic algorithms (except Louvain C++).
- Added `cut_weight` argument to `netclu_*` functions.
- Changed value for sites without clusters from `0` to `NA`.
- Updated automated tests (code coverage \> 60%).
- Standardized controls, inputs, and outputs.
- Fixed a bug in
  [`find_optimal_n()`](https://bioRgeo.github.io/bioregion/reference/find_optimal_n.md)
  for cases where partition metrics did not vary.

## bioregion 1.1.0

This is a list of changes made between **bioregion 1.0.0** (CRAN release
2023-04-15) and **bioregion 1.1.0** (CRAN release 2024-03-19).

- Added the `resolution` parameter to the igraph Louvain implementation.
- Added options to
  [`mat_to_net()`](https://bioRgeo.github.io/bioregion/reference/mat_to_net.md)
  to exclude diagonal and lower triangular matrices using `include_diag`
  and `include_lower`.
- Added a function to extract a subset of nodes (sites or species) from
  `bioregion.clusters` objects containing both types.
- Added a generic function to maintain attributes of
  `bioregion.pairwise` objects and track the number of sites and
  species.
- Added new functions:
  [`nhclu_clara()`](https://bioRgeo.github.io/bioregion/reference/nhclu_clara.md)
  and
  [`nhclu_clarans()`](https://bioRgeo.github.io/bioregion/reference/nhclu_clarans.md).
- Edited vignettes to document new functions.
- Modified controls for `bioregion.pairwise` objects.
- Added the `include_formula` argument to
  `similarity_dissimilarity_conversion()` to (not) select formula
  metrics.
- Allowed negative values in
  [`similarity()`](https://bioRgeo.github.io/bioregion/reference/similarity.md)
  with the Euclidean metric.

## bioregion 1.0.0

First release on CRAN
