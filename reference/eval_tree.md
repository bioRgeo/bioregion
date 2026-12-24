# Evaluate the fit of a tree to a dissimilarity matrix

Evaluate the fit of a tree to a dissimilarity matrix

## Usage

``` r
eval_tree(tree, dist_mat, metrics = "all", by_sites = FALSE)
```

## Arguments

- tree:

  An output of the `hclu_*()` functions, an `hclust` object, or any tree
  that [`stats::as.hclust()`](https://rdrr.io/r/stats/as.hclust.html)
  can convert, such as a `dendrogram`, an ultrametric `phylo` object
  (ape) or an `agnes` or `diana` object (cluster).

- dist_mat:

  A square `matrix` of dissimilarities between sites, with the site
  names as row and column names. A `dist` object is also accepted and
  converted. It is required to compute `ccc`, `msd` and `sdr`. If
  `dist_mat = NULL`, only the metrics based on the tree alone (`ac`,
  `cc` and `tb`) are computed.

- metrics:

  A `character` vector or a single `character` string specifying the
  metrics to compute (see Details). Available options are `"ccc"`,
  `"msd"`, `"sdr"`, `"ac"`, `"cc"` and `"tb"`. The default, `"all"`,
  computes all the metrics (all but `"ccc"`, `"msd"` and `"sdr"` if
  `dist_mat = NULL`).

- by_sites:

  A `logical` value indicating whether a table with, for each site, the
  cophenetic correlation coefficient (`ccc`) and the height of its first
  merge (`first_merge`), should be returned. If `dist_mat = NULL`, `ccc`
  is not computed and the table only contains `first_merge`.

## Value

A named numeric vector with the requested metrics or, if
`by_sites = TRUE`, a list with the vector (`metrics`) and a `data.frame`
(`sites`) with one row per site, in the order of the sites in
`dist_mat`, and three columns: `sites` (site names), `ccc` and
`first_merge`. If `dist_mat = NULL`, the sites are in the order of the
tree and the `ccc` column is not returned.

## Details

Six metrics can be computed to describe how well a tree represents the
dissimilarities it was built from, or how it is shaped. They are
computed in C++ directly from the `merge` and `height` elements of the
tree, without ever building the cophenetic matrix, and only the
requested metrics are calculated. This implementation was inspired by
the descriptors of the
[mdendro](https://cran.r-project.org/package=mdendro) package (Fernández
& Gómez 2025).

**Fit to the dissimilarities**

- `ccc`: cophenetic correlation coefficient (Sokal & Rohlf 1962), the
  Pearson correlation between the dissimilarities and the cophenetic
  distances (the height at which two sites are first joined). It ranges
  from -1 to 1; higher values mean that the tree preserves the pairwise
  dissimilarities better. It is `NA` (with a warning) when all the
  dissimilarities, or all the heights, are equal.

- `msd`: mean squared difference between the dissimilarities and the
  cophenetic distances (Maire et al. 2015). Lower values indicate a
  better fit.

- `sdr`: space distortion ratio (Fernández & Gómez 2020), the range of
  the cophenetic distances divided by the range of the dissimilarities.
  Values above 1 indicate that the tree dilates the space, and values
  below 1 that it contracts it.

**Shape of the tree**

- `ac`: agglomerative coefficient (Rousseeuw 1986), between 0 and 1,
  measuring the strength of the clustering structure. It is computed as
  one minus the mean, over the sites, of the height of their first merge
  divided by the maximum height of the tree. Values close to 1 indicate
  a strong clustering structure. Note that this convention (heights
  measured from 0 and scaled by the maximum height) may differ from
  mdendro for trees with inversions.

- `cc`: chaining coefficient (Williams et al. 1966), between 0 and 1,
  measuring the tendency of clusters to grow by the addition of much
  smaller clusters rather than by fusion with clusters of comparable
  size. It is the sum, over all the merges, of the difference in number
  of sites between the two merged groups, divided by its maximum
  possible value for the number of sites (reached by a tree in which a
  single site is added at each merge). It is 0 for fewer than three
  sites.

- `tb`: tree balance (Fernández & Gómez 2020), between 0 and 1,
  measuring the equality in the number of sites of the two groups merged
  at each node. It is the mean, over all the merges, of the normalized
  entropy of the relative sizes of the two groups: 1 when all merges
  join groups of equal size, and values close to 0 for very unbalanced
  (chained) trees.

`ac`, `cc` and `tb` depend on the tree only (`ac` on its heights, `cc`
and `tb` on its topology alone) and are very fast to compute. `ccc` and
`msd` require a pass over all pairs of sites.

The dissimilarity matrix (`dist_mat`) is only needed by `ccc`, `msd` and
`sdr`. When it is not provided (`dist_mat = NULL`), only `ac`, `cc` and
`tb` are computed, and the checks on the matrix are skipped, which saves
time for large trees.

With `by_sites = TRUE`, the correlation between the dissimilarities of
each site to all the others and the cophenetic distances of this site to
all the others is also returned (`ccc`), together with the height of the
first merge of each site (`first_merge`, used to compute `ac`). The
per-site `ccc` is `NA` for sites whose cophenetic distances are all
equal, and it is not computed when `dist_mat = NULL`.

## References

Fernández A & Gómez S (2020) Versatile Linkage: A Family of
Space-Conserving Strategies for Agglomerative Hierarchical Clustering.
*Journal of Classification* 37, 584–597.
[10.1007/s00357-019-09339-z](https://doi.org/10.1007/s00357-019-09339-z)

Fernández A & Gómez S (2025) Mdendro: An R Package for Extended
Agglomerative Hierarchical Clustering. *Journal of Statistical Software*
114, 1–26.
[10.18637/jss.v114.i02](https://doi.org/10.18637/jss.v114.i02)

Lambert JM & Williams WT (1966) Multivariate Methods in Plant Ecology:
VI. Comparison of Information-Analysis and Association-Analysis.
*Journal of Ecology* 54, 635–664.
[10.2307/2257808](https://doi.org/10.2307/2257808)

Maire G E.and Grenouillet, Brosse S & Villéger S (2015) How many
dimensions are needed to accurately assess functional diversity? A
pragmatic approach for assessing the quality of functional spaces.
*Global Ecology and Biogeography* 24, 728–740.
[10.1111/geb.12299](https://doi.org/10.1111/geb.12299)

Rousseeuw PJ (1986) A visual display for hierarchical classification.
In: *Data analysis and informatics 4* (eds E Diday, Y Escoufier, L
Lebart, J Pagès, Y Schektman & R Tomassone) pp. 743–748. North-Holland,
Amsterdam.

Sokal RR & Rohlf FJ (1962) The Comparison of Dendrograms by Objective
Methods. *Taxon* 11, 33–40.
[10.2307/1217208](https://doi.org/10.2307/1217208)

## See also

Associated functions:
[hclu_hierarclust](https://bioRgeo.github.io/bioregion/reference/hclu_hierarclust.md)
[cut_tree](https://bioRgeo.github.io/bioregion/reference/cut_tree.md)

## Examples

``` r
comat <- matrix(sample(0:1000, size = 500, replace = TRUE, prob = 1/1:1001),
20, 25)
rownames(comat) <- paste0("Site",1:20)
colnames(comat) <- paste0("Species",1:25)

dissim <- dissimilarity(comat, metric = "Simpson")
dist_mat <- net_to_mat(dissim[, 1:3],
                       weight = TRUE,
                       squared = TRUE,
                       symmetrical = TRUE)

tree <- hclu_hierarclust(dissim,
                         n_clust = 5,
                         verbose = FALSE)

eval_tree(tree,
          dist_mat,
          metrics = "all",
          by_sites = TRUE)
#> $metrics
#>         ccc         msd         sdr          ac          cc          tb 
#> 0.554389253 0.002436208 0.468421053 0.739059159 0.526315789 0.768504771 
#> 
#> $sites
#>     sites       ccc first_merge
#> 1   Site1 0.4890435  0.00000000
#> 2   Site2 0.8705185  0.00000000
#> 3   Site3 0.6865144  0.04882155
#> 4   Site4 0.8238634  0.00000000
#> 5   Site5 0.6952875  0.09047619
#> 6   Site6 0.2978863  0.00000000
#> 7   Site7 0.2938769  0.05000000
#> 8   Site8 0.7449888  0.01449275
#> 9   Site9 0.6638492  0.00000000
#> 10 Site10 0.6331504  0.04761905
#> 11 Site11 0.8177763  0.00000000
#> 12 Site12 0.2757093  0.05000000
#> 13 Site13 0.7742756  0.02173913
#> 14 Site14 0.2953936  0.09468975
#> 15 Site15 0.7166273  0.00000000
#> 16 Site16        NA  0.13011696
#> 17 Site17 0.7230233  0.02380952
#> 18 Site18 0.5306293  0.00000000
#> 19 Site19 0.8705185  0.00000000
#> 20 Site20 0.4623222  0.10729167
#> 

# Without the dissimilarity matrix: only the metrics based on the tree
eval_tree(tree,
          dist_mat = NULL,
          metrics = c("ac", "cc", "tb"))
#>        ac        cc        tb 
#> 0.7390592 0.5263158 0.7685048 
```
