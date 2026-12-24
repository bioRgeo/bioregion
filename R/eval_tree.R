#' Evaluate the fit of a tree to a dissimilarity matrix
#'
#' @param tree An output of the `hclu_*()` functions, an `hclust` object, or any
#' tree that [stats::as.hclust()] can convert, such as a `dendrogram`, an
#' ultrametric `phylo` object (\pkg{ape}) or an `agnes` or `diana` object
#' (\pkg{cluster}).
#'
#' @param dist_mat A square `matrix` of dissimilarities between sites, with the
#' site names as row and column names. A `dist` object is also accepted and
#' converted. It is required to compute `ccc`, `msd` and `sdr`. If
#' `dist_mat = NULL`, only the metrics based on the tree alone (`ac`,
#' `cc` and `tb`) are computed.
#'
#' @param metrics A `character` vector or a single `character` string specifying
#' the metrics to compute (see Details). Available options are `"ccc"`, `"msd"`,
#' `"sdr"`, `"ac"`, `"cc"` and `"tb"`. The default, `"all"`, computes all the
#' metrics (all but `"ccc"`, `"msd"` and `"sdr"` if `dist_mat = NULL`).
#'
#' @param by_sites A `logical` value indicating whether a table with, for each
#' site, the cophenetic correlation coefficient (`ccc`) and the height of its
#' first merge (`first_merge`), should be returned. If `dist_mat = NULL`, `ccc`
#' is not computed and the table only contains `first_merge`.
#'
#' @return A named numeric vector with the requested metrics or, if
#' `by_sites = TRUE`, a list with the vector (`metrics`) and a `data.frame`
#' (`sites`) with one row per site, in the order of the sites in `dist_mat`, and
#' three columns: `sites` (site names), `ccc` and `first_merge`. If
#' `dist_mat = NULL`, the sites are in the order of the tree and the `ccc`
#' column is not returned.
#'
#' @details
#' Six metrics can be computed to describe how well a tree represents the
#' dissimilarities it was built from, or how it is shaped. They are
#' computed in C++ directly from the `merge` and `height` elements of the tree,
#' without ever building the cophenetic matrix, and only the requested metrics
#' are calculated. This implementation was inspired by the descriptors of
#' the [mdendro](https://cran.r-project.org/package=mdendro) package
#' (Fernández & Gómez 2025).
#'
#' **Fit to the dissimilarities**
#' \itemize{
#' \item{`ccc`: cophenetic correlation coefficient (Sokal & Rohlf 1962), the
#' Pearson correlation between the dissimilarities and the cophenetic
#' distances (the height at which two sites are first joined). It ranges from
#' -1 to 1; higher values mean that the tree preserves the pairwise
#' dissimilarities better. It is `NA` (with a warning) when all the
#' dissimilarities, or all the heights, are equal.}
#' \item{`msd`: mean squared difference between the dissimilarities and the
#' cophenetic distances (Maire et al. 2015). Lower values indicate a better fit.}
#' \item{`sdr`: space distortion ratio (Fernández & Gómez 2020), the range
#' of the cophenetic distances divided by the range of the dissimilarities.
#' Values above 1 indicate that the tree dilates the space, and values below 1
#' that it contracts it.}
#' }
#'
#' **Shape of the tree**
#' \itemize{
#' \item{`ac`: agglomerative coefficient (Rousseeuw 1986), between 0 and 1,
#' measuring the strength of the clustering structure. It is computed as
#' one minus the mean, over the sites, of the height of their first merge
#' divided by the maximum height of the tree. Values close to 1 indicate
#' a strong clustering structure. Note that this convention (heights measured
#' from 0 and scaled by the maximum height) may differ from \pkg{mdendro} for
#' trees with inversions.}
#' \item{`cc`: chaining coefficient (Williams et al. 1966), between 0 and 1,
#' measuring the tendency of clusters to grow by the addition of much smaller
#' clusters rather than by fusion with clusters of comparable size. It is
#' the sum, over all the merges, of the difference in number of sites between
#' the two merged groups, divided by its maximum possible value for the
#' number of sites (reached by a tree in which a single site is added at each
#' merge). It is 0 for fewer than three sites.}
#' \item{`tb`: tree balance (Fernández & Gómez 2020), between 0 and 1,
#' measuring the equality in the number of sites of the two groups merged at
#' each node. It is the mean, over all the merges, of the normalized entropy of
#' the relative sizes of the two groups: 1 when all merges join groups of
#' equal size, and values close to 0 for very unbalanced (chained) trees.}
#' }
#'
#' `ac`, `cc` and `tb` depend on the tree only (`ac` on its heights, `cc` and
#' `tb` on its topology alone) and are very fast to compute. `ccc` and `msd`
#' require a pass over all pairs of sites.
#'
#' The dissimilarity matrix (`dist_mat`) is only needed by `ccc`, `msd` and `sdr`.
#' When it is not provided (`dist_mat = NULL`), only `ac`, `cc` and `tb` are
#' computed, and the checks on the matrix are skipped, which saves time for
#' large trees.
#'
#' With `by_sites = TRUE`, the correlation between the dissimilarities of each
#' site to all the others and the cophenetic distances of this site to all the
#' others is also returned (`ccc`), together with the height of the first merge of
#' each site (`first_merge`, used to compute `ac`). The per-site `ccc` is `NA`
#' for sites whose cophenetic distances are all equal, and it is not computed
#' when `dist_mat = NULL`.
#'
#' @references
#' `r bib_refs(c("Fernandez2020", "Fernandez2025", "Lambert1966", "Maire2015", "Rousseeuw1986", "Sokal1962"))`
#'
#' @seealso
#' Associated functions:
#' [hclu_hierarclust] [cut_tree]
#'
#' @examples
#' comat <- matrix(sample(0:1000, size = 500, replace = TRUE, prob = 1/1:1001),
#' 20, 25)
#' rownames(comat) <- paste0("Site",1:20)
#' colnames(comat) <- paste0("Species",1:25)
#'
#' dissim <- dissimilarity(comat, metric = "Simpson")
#' dist_mat <- net_to_mat(dissim[, 1:3],
#'                        weight = TRUE,
#'                        squared = TRUE,
#'                        symmetrical = TRUE)
#'
#' tree <- hclu_hierarclust(dissim,
#'                          n_clust = 5,
#'                          verbose = FALSE)
#'
#' eval_tree(tree,
#'           dist_mat,
#'           metrics = "all",
#'           by_sites = TRUE)
#'
#' # Without the dissimilarity matrix: only the metrics based on the tree
#' eval_tree(tree,
#'           dist_mat = NULL,
#'           metrics = c("ac", "cc", "tb"))
#'
#' @export
eval_tree <- function(tree,
                      dist_mat,
                      metrics = "all",
                      by_sites = FALSE) {
  
  # Control tree
  if (inherits(tree, "bioregion.clusters")) {
    if (!tree$name %in% c("hclu_hierarclust", "hclu_diana", "hclu_optics") ||
        is.null(tree$algorithm$final.tree)) {
      stop("This bioregion.clusters object does not contain a tree: use the ",
           "output of hclu_*() functions.", call. = FALSE)
    }
    tree <- tree$algorithm$final.tree
  }
  if (!inherits(tree, "hclust")) {
    # as.hclust() methods are registered when the package defining the class
    # is loaded, so make sure it is (e.g. an object read from an .rds file)
    pkg_of_class <- c(phylo = "ape",
                      twins = "cluster",
                      agnes = "cluster",
                      diana = "cluster")
    pkgs <- unique(pkg_of_class[intersect(class(tree), names(pkg_of_class))])
    for (p in pkgs) {
      if (!requireNamespace(p, quietly = TRUE)) {
        stop("The package '", p, "' is needed to convert this tree.",
             call. = FALSE)
      }
    }
    # only objects with an as.hclust() method (stats, ape, cluster...) can be used
    has_method <- any(vapply(class(tree), function(cl) {
      !is.null(utils::getS3method("as.hclust", cl, optional = TRUE))
    }, logical(1)))
    if (!has_method) {
      stop("tree should be a tree: an output of hclu_*() functions, an hclust ",
           "object, or an object that can be converted with stats::as.hclust() ",
           "(e.g. dendrogram, phylo, agnes or diana).", call. = FALSE)
    }
    tree <- tryCatch(
      stats::as.hclust(tree),
      error = function(e) {
        stop("The tree (class '", class(tree)[1], "') could not be converted ",
             "to an hclust object: ", conditionMessage(e), call. = FALSE)
      })
  }
  if (is.null(tree$merge) || is.null(tree$height) ||
      nrow(tree$merge) != length(tree$height)) {
    stop("The tree must have a valid merge matrix and heights.", call. = FALSE)
  }
  n_sites <- nrow(tree$merge) + 1L
  
  # Control metrics
  all_metrics <- c("ccc", "msd", "sdr", "ac", "cc", "tb")
  controls(args = metrics, data = NULL, type = "character_vector")
  all_requested <- "all" %in% metrics
  if (all_requested) {
    metrics <- all_metrics
  }
  metrics <- unique(metrics)
  if (!all(metrics %in% all_metrics)) {
    stop(paste0("One or several metric(s) chosen are not",
                " available.\n",
                "Please choose from the following:\n",
                "ccc, msd, sdr, ac, cc and tb."),
         call. = FALSE)
  }
  
  # Control by_sites
  controls(args = by_sites, data = NULL, type = "boolean")
  
  # Control dist_mat
  if (is.null(dist_mat)) {
    # Without dist_mat, ccc, msd and sdr (and ccc by site) cannot be computed
    dist_metrics <- c("ccc", "msd", "sdr")
    if (all(metrics %in% dist_metrics)) {
      stop("dist_mat is required to compute ",
           paste(metrics, collapse = ", "), ".", call. = FALSE)
    }
    dropped <- intersect(metrics, dist_metrics)
    if (length(dropped) > 0) {
      if (!all_requested) {
        warning(paste(dropped, collapse = ", "),
                " not computed (dist_mat is NULL).", call. = FALSE)
      }
      metrics <- setdiff(metrics, dist_metrics)
    }
    leaf_site <- NULL
  } else {
    if (inherits(dist_mat, "dist")) dist_mat <- as.matrix(dist_mat)
    controls(args = NULL, data = dist_mat, type = "input_dist_mat")
    
    # Match the sites of the tree to the rows of dist_mat
    if (!is.null(tree$labels) && !is.null(rownames(dist_mat))) {
      leaf_site <- match(tree$labels, rownames(dist_mat))
    } else {
      leaf_site <- seq_len(n_sites)
    }
    if (anyNA(leaf_site) || n_sites != nrow(dist_mat)) {
      stop("The sites of the tree do not match those of the dissimilarity ",
           "matrix.", call. = FALSE)
    }
  }
  
  # Run eval_tree_cpp
  res <- eval_tree_cpp(tree$merge,
                       tree$height,
                       dist_mat,
                       leaf_site,
                       all_metrics %in% metrics,
                       by_sites)
  
  # Output
  out <- res$metrics[metrics]
  if ("ccc" %in% metrics && is.na(out[["ccc"]])) {
    warning("The standard deviation is zero.", call. = FALSE)
  }
  
  # Return
  if (by_sites) {
    labs <- if (!is.null(tree$labels)) tree$labels else seq_len(n_sites)
    if (is.null(dist_mat)) {
      # No ccc by site without dist_mat: sites in the order of the tree
      sites <- data.frame(sites = labs,
                          first_merge = res$first_merge)
    } else {
      # The C++ code returns the sites in the order of the leaves of the tree:
      # put them back in the order of dist_mat
      ord <- order(leaf_site)
      sites <- data.frame(sites = labs[ord],
                          ccc = res$ccc_site[ord],
                          first_merge = res$first_merge[ord])
    }
    out <- list(metrics = out, sites = sites)
  }
  return(out)
}