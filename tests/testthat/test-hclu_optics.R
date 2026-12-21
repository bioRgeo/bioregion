# Inputs -----------------------------------------------------------------------
dissim <- dissimilarity(fishmat, metric = "all")
dissim2 <- dissim[,1:2]

df <- data.frame(ID1=dissim$Site1, ID2=dissim$Site2, W=dissim$Eucl)

d <- dist(fishmat)
mat <- fishmat
rownames(mat) <- NULL
colnames(mat) <- NULL
d2 <- dist(mat)
d3 <- d
d3[1] <- "1"
d4 <- d
d4[1] <- NA

uni <- data.frame(
  Site1 = c("c", "b", "a"),
  Site2 = c("a", "c", "b"),
  Weight = c(10, 100, 1))

unina1 <- uni
unina1[1,1] <- NA

unina2 <- uni
unina2[1,3] <- NA

unichar <- uni
unichar$Weight <- unichar$Site1

uni2 <- data.frame(
  Site1 = c("a", "c", "a"),
  Site2 = c("a", "a", "b"),
  Weight = c(10, 100, 1))

uni3 <- data.frame(
  Site1 = c("c", "b", "a"),
  Site2 = c("a", "a", "b"),
  Weight = c(10, 100, 1))

uni4 <- data.frame(
  Site1 = c("c", "a", "a"),
  Site2 = c("a", "b", "b"),
  Weight = c(10, 100, 1))

# Tests for valid outputs ------------------------------------------------------
test_that("valid output", {
  
  clust <- hclu_optics(dissim,
                       index = "Simpson",
                       minPts = NULL,
                       eps = NULL,
                       xi = 0.05,
                       minimum = FALSE,
                       show_hierarchy = FALSE,
                       algorithm_in_output = TRUE)
  expect_equal(inherits(clust, "bioregion.clusters"), TRUE)
  expect_equal(clust$name, "hclu_optics")
  expect_equal(clust$args$index, "Simpson")
  expect_equal(clust$args$minPts, NULL)
  expect_equal(clust$args$eps, NULL)
  expect_equal(clust$args$xi, 0.05)
  expect_equal(clust$args$minimum, FALSE)
  expect_equal(clust$args$show_hierarchy, FALSE)
  expect_equal(clust$args$algorithm_in_output, TRUE)
  expect_equal(clust$inputs$bipartite, FALSE)
  expect_equal(clust$inputs$weight, TRUE)
  expect_equal(clust$inputs$pairwise, TRUE)
  expect_equal(clust$inputs$pairwise_metric, "Simpson")
  expect_equal(clust$inputs$dissimilarity, TRUE)
  expect_equal(clust$inputs$nb_sites, 338)
  expect_equal(clust$inputs$hierarchical, FALSE)
  expect_equal(clust$inputs$data_type, "occurrence")
  expect_equal(clust$inputs$node_type, "site")
  expect_equal(sum(attr(clust$clusters, "node_type")=="site"), 
               dim(clust$clusters)[1])
  expect_equal(dim(clust$clusters)[2], 2)
  
  clust <- hclu_optics(dissim,
                       index = 7,
                       minPts = NULL,
                       eps = NULL,
                       xi = 0.05,
                       minimum = FALSE,
                       show_hierarchy = FALSE,
                       algorithm_in_output = TRUE)
  expect_equal(clust$args$index, 7)
  expect_equal(clust$inputs$pairwise_metric, "Bray")
  
  clust <- hclu_optics(d,
                       index = 7,
                       minPts = NULL,
                       eps = NULL,
                       xi = 0.05,
                       minimum = FALSE,
                       show_hierarchy = FALSE,
                       algorithm_in_output = TRUE)
  expect_equal(clust$args$index, 7)
  expect_equal(clust$inputs$pairwise_metric, NA)

  
  clust1 <- hclu_optics(dissim,
                       index = "Simpson",
                       minPts = NULL,
                       eps = NULL,
                       xi = 0.05,
                       minimum = FALSE,
                       show_hierarchy = FALSE,
                       algorithm_in_output = TRUE)
  clust2 <- hclu_optics(dissim,
                       index = "Simpson",
                       minPts = NULL,
                       eps = NULL,
                       xi = 0.05,
                       minimum = FALSE,
                       show_hierarchy = FALSE,
                       algorithm_in_output = TRUE)
  # Both calls use identical settings, so they must give identical results.
  # We deliberately do not test hard-coded cluster counts or label order:
  # OPTICS leaf order and tie-breaking are implementation details of dbscan
  # that can change between versions without the clustering being wrong.
  expect_identical(clust1$clusters, clust2$clusters)
  
  clust1 <- hclu_optics(dissim,
                        index = 5,
                        show_hierarchy = FALSE)
  expect_equal(clust$inputs$hierarchical, FALSE)
  
  clust2 <- hclu_optics(dissim,
                        index = 5,
                        show_hierarchy = TRUE)
  expect_equal(clust2$inputs$hierarchical, TRUE)
  # The flat solution must not depend on show_hierarchy. Compare the two
  # partitions up to relabeling instead of using fixed cluster names/counts
  # (e.g., "K_19"), which depend on the dbscan version. In the cross-table of
  # the two partitions each row and column then has exactly one non-zero cell.
  k_flat <- colnames(clust1$clusters)[2]
  expect_true(k_flat %in% colnames(clust2$clusters))
  tab12 <- table(clust1$clusters[[k_flat]], clust2$clusters[[k_flat]])
  expect_true(all(rowSums(tab12 > 0) == 1))
  expect_true(all(colSums(tab12 > 0) == 1))
  
  # Test data_type with different dissimilarity metrics
  clust <- hclu_optics(dissim, index = "Simpson", minPts = 3, xi = 0.05)
  expect_equal(clust$inputs$data_type, "occurrence")
  
  clust <- hclu_optics(dissim, index = "Jaccard", minPts = 3, xi = 0.05)
  expect_equal(clust$inputs$data_type, "occurrence")
  
  clust <- hclu_optics(dissim, index = "Bray", minPts = 3, xi = 0.05)
  expect_equal(clust$inputs$data_type, "abundance")
  
  clust <- hclu_optics(dissim, index = "Euclidean", minPts = 3, xi = 0.05)
  expect_equal(clust$inputs$data_type, NA)
  
})

# Tests for invalid inputs -----------------------------------------------------
test_that("invalid inputs", {
  
  expect_error(
    hclu_optics(dissimilarity = "zz"),
    "^dissimilarity is not a bioregion.pairwise object")
  
  expect_error(
    hclu_optics(dissim2),
    "dissimilarity must be a data.frame with at least three columns.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(uni[,-3]),
    "dissimilarity must be a data.frame with at least three columns.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(unina1),
    "NA(s) detected in dissimilarity.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(unina2),
    "NA(s) detected in dissimilarity.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(uni4),
    "The first two columns of dissimilarity contain duplicated pairs of sites!",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(uni3),
    "The first two columns of dissimilarity contain (unordered) duplicated pairs of sites!",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(uni2),
    "dissimilarity contains rows with the same site on both columns!",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(unichar),
    "The weight column must be numeric.",
    fixed = TRUE)  
  
  expect_message(
    hclu_optics(d2),
    "No labels detected, they have been assigned automatically.",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(d3),
    "dissimilarity must be numeric.",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(d4),
    "NA(s) detected in dissimilarity.",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(dissim, index = c("zz",1)),
    "index must be of length 1.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(dissim, index = "zz"),
    "^If index is a character, it should be ")
  
  expect_error(
    hclu_optics(dissim, index = "Site1"),
    "^If index is a character, it should be ")
  
  expect_error(
    hclu_optics(dissim, index = 0.1),
    "If index is numeric, it should be an integer.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(dissim, index = 2),
    "index should be strictly higher than 2.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(uni, index = 4),
    "index should be lower or equal to 3.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(dissim, minPts =  c("zz","zz")),
    "minPts must be of length 1.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(dissim, minPts = "zz"),
    "minPts must be numeric.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(dissim, minPts = 1.1),
    "minPts must be an integer.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(dissim, minPts = -1),
    "minPts must be strictly higher than 0.",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(dissim, eps =  c("zz","zz")),
    "eps must be of length 1.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(dissim, eps = "zz"),
    "eps must be numeric.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(dissim, eps = -1),
    "eps must be strictly higher than 0.",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(dissim, xi =  c("zz","zz")),
    "xi must be of length 1.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(dissim, xi = "zz"),
    "xi must be numeric.",
    fixed = TRUE)  
  
  expect_error(
    hclu_optics(dissim, xi = -1),
    "xi must be strictly higher than 0.",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(dissim, xi = 0),
    "xi must be strictly higher than 0.",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(dissim, xi = 1),
    "xi must be in the interval (0,1), (see dbscan::optics())",
    fixed = TRUE) 
  
  expect_error(
    hclu_optics(dissim, minimum = 1),
    "minimum must be a boolean.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(dissim, minimum = c(TRUE,FALSE)),
    "minimum must be of length 1.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(dissim, minimum = 1),
    "minimum must be a boolean.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(dissim, show_hierarchy = c(TRUE,FALSE)),
    "show_hierarchy must be of length 1.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(dissim, show_hierarchy = 1),
    "show_hierarchy must be a boolean.",
    fixed = TRUE)
  
  expect_error(
    hclu_optics(dissim, algorithm_in_output = c("zz","zz")),
    "algorithm_in_output must be of length 1.",
    fixed = TRUE)
  
})
