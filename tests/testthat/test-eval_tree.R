# Inputs -----------------------------------------------------------------------
dissim <- dissimilarity(fishmat, metric = "Simpson")
dist_mat <- net_to_mat(dissim[, 1:3],
                       weight = TRUE,
                       squared = TRUE,
                       symmetrical = TRUE)

clust <- hclu_hierarclust(dissim,
                          index = "Simpson",
                          method = "average",
                          randomize = TRUE,
                          seed = NULL,
                          n_runs = 30,
                          keep_trials = "no",
                          optimal_tree_method = "best",
                          n_clust = c(1,2,3),
                          cut_height = NULL,
                          find_h = TRUE,
                          h_max = 1,
                          h_min = 0,
                          verbose = FALSE)

# Tests for valid outputs ------------------------------------------------------
test_that("valid output", {

  eval <- eval_tree(clust$algorithm$final.tree, 
                    dist_mat, 
                    metrics = c("ccc", "ccc", "msd","sdr", "ac"))
  eval <- as.numeric(eval)
  
  expect_equal(as.numeric(clust$algorithm$final.tree.coph.cor), 
               as.numeric(eval[1]))
  
  lave <- tree_eval(clust$algorithm$final.tree, 
                    dist_mat,
                    extra = TRUE)
  lave <- c(lave$cophcor, lave$msd, lave$sdr, lave$ac)
  expect_equal(sum(abs(eval - lave) < 0.00001), 4)
  
  bysite <- eval_tree(clust, 
                      dist_mat, 
                      metrics = "all",
                      by_sites = TRUE)
  expect_equal(length(bysite), 2)
  expect_equal(dim(bysite$sites)[1], dim(dist_mat)[1])
  expect_equal(dim(bysite$sites)[2], 3)
  expect_equal(sum(bysite$sites$sites==rownames(dist_mat)), dim(dist_mat)[1])
  
  
  bysite <- eval_tree(clust, 
                      dist_mat = NULL, 
                      metrics = "all",
                      by_sites = TRUE)
  expect_equal(length(bysite), 2)
  expect_equal(dim(bysite$sites)[1], dim(dist_mat)[1])
  expect_equal(dim(bysite$sites)[2], 2)
  
})

# Tests for extrenal package ---------------------------------------------------
test_that("mdendro", {
  
  skip_if_not_installed_quiet("mdendro")
  quietly(library(mdendro))

  #set.seed(1)
  X <- as.matrix(iris[, 1:4]) + matrix(rnorm(600, sd = 1e-6), 150)
  d <- dist(X)
  
  lnk <- mdendro::linkage(d, method = "complete")
  mdendro_eval <- c(lnk$cor,
                    lnk$sdr,
                    lnk$ac,
                    lnk$cc,
                    lnk$tb)
  
  eval <- eval_tree(as.hclust(lnk), 
                    as.matrix(d),
                    metrics = c("ccc", "sdr", "ac", "cc", "tb"))
  
  expect_equal(sum(abs(eval - mdendro_eval) < 0.00001), 5)

})

# Tests for invalid inputs -----------------------------------------------------
test_that("invalid inputs", {
  
  expect_error(
    eval_tree(1, 
              dist_mat = dist_mat, 
              metrics = "all",
              by_sites = TRUE),
    "^tree should be a tree:")
  
  expect_error(
    eval_tree(clust, 
              dist_mat = 1, 
              metrics = "all",
              by_sites = TRUE),
    "^dist_mat must be a square numeric matrix of dissimilarities")
  
  expect_error(
    eval_tree(clust, 
              dist_mat = dist_mat, 
              metrics = 1,
              by_sites = TRUE),
    "metrics must be a character.")
  
  expect_error(
    eval_tree(clust, 
              dist_mat = dist_mat, 
              metrics = c("ccc", "blabla"),
              by_sites = TRUE),
    "^One or several metric")
  
  expect_error(
    eval_tree(clust, 
              dist_mat = dist_mat, 
              metrics = c("all"),
              by_sites = 1),
    "by_sites must be a boolean.")
  
  expect_error(
    eval_tree(clust, 
              dist_mat = NULL, 
              metrics = c("ccc"),
              by_sites = FALSE),
    "^dist_mat is required to")
  
  expect_warning(
    eval_tree(clust, 
              dist_mat = NULL, 
              metrics = c("ccc", "ac"),
              by_sites = FALSE),
    "^ccc not computed")
  
})
