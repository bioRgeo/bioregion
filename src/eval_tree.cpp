// Evaluation of the fit of a tree to a dissimilarity matrix, see R/eval_tree.R
// Metric definitions follow the descriptors of the mdendro package 
// (Fernandez & Gomez 2025).
//
// A tree is described the way stats::hclust does: a "merge" matrix with one
// row per node (n - 1 rows for n sites), each row giving the two things joined
// at that node (a negative number -i means site number i, a positive number k
// means the node created at row k), and a "height" vector giving the level at
// which the two things are joined. Rows are ordered so that a node is always
// created before it is used.
//
// Six metrics are available, in this order in the `metrics` mask:
// - ccc: cophenetic correlation coefficient, i.e. the Pearson correlation
//   between the dissimilarities and the cophenetic distances (Sokal & Rohlf
//   1962);
// - msd: mean squared difference between them (Maire et al. 2015);
// - sdr: space distortion ratio, range of the cophenetic distances over the
//   range of the dissimilarities (Fernandez & Gomez 2020);
// - ac: agglomerative coefficient (Rousseeuw 1986), 1 - mean over the sites of
//   the height at which a site is first joined / the highest height;
// - cc: chaining coefficient (Williams, Lambert & Lance 1966), the sum over the
//   nodes of the difference in size of the two groups they join, divided by its
//   maximum (n - 1) (n - 2) / 2, which is reached by a tree that grows one site
//   at a time;
// - tb: tree balance (Fernandez & Gomez 2020), the mean over the nodes of the
//   entropy of the sizes of the two groups they join, scaled to 0-1.
//
// The cophenetic distance of two sites is the height of the node where they are
// first joined, so the pairs are listed node by node and no cophenetic matrix
// is ever built. Works for any linkage method. The cost is proportional to the
// number of pairs for ccc, msd and the per-site ccc, to the number of pairs for
// the range of the dissimilarities (sdr), and to the number of sites for ac, cc
// and tb. Only what is asked for is computed.
//
// `d` must be symmetric. `leaf_site` gives the row of `d` each site of the tree
// stands for (1-based), so that the dissimilarities are read from a larger
// matrix when needed.

#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include "tree_blocks.h"
using namespace Rcpp;

enum { M_CCC = 0, M_MSD = 1, M_SDR = 2, M_AC = 3, M_CC = 4, M_TB = 5, N_METRICS = 6 };

// A tree is only walked safely if every site appears once, every node is used
// once and only after it was created (so the root is the last row).
static void check_tree(const IntegerMatrix& merge, const NumericVector& height) {
  int n_nodes = merge.nrow();
  if (merge.ncol() != 2 || n_nodes < 1)
    stop("The merge matrix of the tree must have two columns and at least one row.");
  if (height.size() != n_nodes)
    stop("The tree must have as many heights as merges.");
  int n = n_nodes + 1;
  std::vector<char> leaf_used(n, 0), node_used(n_nodes, 0);
  for (int k = 0; k < n_nodes; k++) {
    if (!R_FINITE(height[k])) stop("The heights of the tree must be finite.");
    for (int side = 0; side < 2; side++) {
      int x = merge(k, side);
      if (x == NA_INTEGER || x == 0) stop("Invalid merge matrix.");
      if (x < 0) {
        if (-x > n || leaf_used[-x - 1]) stop("Invalid merge matrix.");
        leaf_used[-x - 1] = 1;
      } else {
        // node x was created by row x, which must come before row k
        if (x > k || node_used[x - 1]) stop(
            "Invalid merge matrix: a merge is used before it is created, "
            "so the last merge of the tree is not its root.");
        node_used[x - 1] = 1;
      }
    }
  }
}

// Keeps track of whether all the values met for a site are equal, so that the
// mean of equal values is exactly that value (as stats::cor() does).
static inline void track_same(std::vector<char>& seen, std::vector<double>& ref,
                              std::vector<char>& same, int i, double v) {
  if (!seen[i]) { seen[i] = 1; ref[i] = v; }
  else if (v != ref[i]) same[i] = 0;
}

// [[Rcpp::export]]
List eval_tree_cpp(IntegerMatrix merge, NumericVector height, NumericMatrix d,
                   IntegerVector leaf_site, LogicalVector metrics, bool detail) {
  check_tree(merge, height);
  int n_nodes = merge.nrow();
  int n = n_nodes + 1;
  if (metrics.size() != N_METRICS) stop("`metrics` must have one value per metric.");
  if (d.nrow() != d.ncol()) stop("The dissimilarity matrix must be square.");
  if (leaf_site.size() != n)
    stop("The sites of the tree do not match those of the dissimilarity matrix.");

  // where each site of the tree sits in `d`
  std::vector<int> row(n);
  {
    std::vector<char> seen(d.nrow(), 0);
    for (int i = 0; i < n; i++) {
      int s = leaf_site[i];
      if (s == NA_INTEGER || s < 1 || s > d.nrow() || seen[s - 1])
        stop("The sites of the tree do not match those of the dissimilarity matrix.");
      seen[s - 1] = 1;
      row[i] = s - 1;
    }
  }

  bool want[N_METRICS];
  for (int i = 0; i < N_METRICS; i++) want[i] = metrics[i] == 1;

  // ---- one pass over the nodes: sizes, first merges, heights, cc and tb ------
  const double ln2 = std::log(2.0);
  std::vector<int> size(n_nodes);
  std::vector<double> pairs(n_nodes);   // sites on the left x sites on the right
  NumericVector first_merge(n);
  long double n_pairs = 0, sum_c = 0, sum_first = 0;
  double sum_diff = 0, sum_entropy = 0;
  double h_min = height[0], h_max = height[0];
  bool same_c = true;
  for (int k = 0; k < n_nodes; k++) {
    int a = merge(k, 0), b = merge(k, 1);
    int size_a = a < 0 ? 1 : size[a - 1];
    int size_b = b < 0 ? 1 : size[b - 1];
    size[k] = size_a + size_b;
    pairs[k] = (double) size_a * (double) size_b;
    if (a < 0) { first_merge[-a - 1] = height[k]; sum_first += height[k]; }
    if (b < 0) { first_merge[-b - 1] = height[k]; sum_first += height[k]; }
    n_pairs += pairs[k];
    sum_c += pairs[k] * height[k];
    same_c = same_c && height[k] == height[0];
    h_min = std::min(h_min, height[k]);
    h_max = std::max(h_max, height[k]);
    sum_diff += std::abs(size_a - size_b);
    double p = (double) size_a / size[k], q = (double) size_b / size[k];
    sum_entropy -= (p * std::log(p) + q * std::log(q)) / ln2;
  }

  double ccc = NA_REAL, msd = NA_REAL, sdr = NA_REAL;
  double ac = NA_REAL, cc = NA_REAL, tb = NA_REAL;
  if (want[M_CC]) cc = n < 3 ? 0.0 : sum_diff / ((double) (n - 2) * (n - 1) / 2.0);
  if (want[M_TB]) tb = sum_entropy / n_nodes;
  if (want[M_AC] && h_max > 0) ac = 1.0 - (double) (sum_first / n) / h_max;

  // ---- ccc and sdr: first pass over the dissimilarities -----------------------
  // The correlation is computed in two passes, as stats::cor() does: the means
  // first, then the sums of products of the deviations from the means. The
  // one-pass formula (sum of squares minus squared sum over n) loses most of its
  // digits when the dissimilarities are close to each other compared to their
  // mean, e.g. when many are near 1, and all the more so where long double is
  // no wider than double (macOS arm64). The first pass is cheap: the mean of
  // the cophenetic distances comes from the heights and node sizes alone, and
  // the mean of the dissimilarities is read straight through the matrix, down
  // each column of `d`. For the same reason the msd sums the squared
  // differences themselves.
  long double mean_c = sum_c / n_pairs, mean_d = 0;
  if (same_c) mean_c = height[0];
  if (want[M_CCC] || want[M_SDR]) {
    std::vector<int> sorted_row(row);
    std::sort(sorted_row.begin(), sorted_row.end());
    const double* src = &d[0];
    R_xlen_t n_row = d.nrow();
    long double sum_d = 0;
    bool same_d = true;
    double d_first = src[(R_xlen_t) sorted_row[0] * n_row + sorted_row[1]];
    double d_min = std::numeric_limits<double>::infinity();
    double d_max = -std::numeric_limits<double>::infinity();
    for (int j = 0; j < n - 1; j++) {
      const double* column = src + (R_xlen_t) sorted_row[j] * n_row;
      for (int i = j + 1; i < n; i++) {
        double dij = column[sorted_row[i]];
        if (ISNAN(dij)) stop("The dissimilarity matrix contains missing values.");
        sum_d += dij;
        same_d = same_d && dij == d_first;
        d_min = std::min(d_min, dij);
        d_max = std::max(d_max, dij);
      }
    }
    mean_d = sum_d / n_pairs;
    // When all the values are equal, the sum divided by n can still be a hair
    // off that value, and every deviation from the mean would then be the same
    // tiny non-zero number: ccc would come out as some arbitrary value instead
    // of NA. stats::cor() avoids this by refining the mean; here the mean is
    // set to the value itself.
    if (same_d) mean_d = d_first;
    // every node joins at least one pair, so the cophenetic distances range
    // over the heights, whatever the order of the heights
    if (want[M_SDR] && d_max > d_min) sdr = (h_max - h_min) / (d_max - d_min);
  }

  // ---- ccc, msd and the per-site ccc: passes over the pairs, node by node -----
  NumericVector ccc_site;
  if (want[M_CCC] || want[M_MSD] || detail) {
    // the sites of every node are then the block of positions lo[k]..hi[k]
    std::vector<int> lo(n_nodes), hi(n_nodes), position(n), site_at(n);
    tree_blocks(merge, lo, hi, position, site_at);
    // the two children of node k are the blocks a_lo[k]..a_hi[k] and
    // b_lo[k]..b_hi[k], and node k joins every site of one to every site of the
    // other
    std::vector<int> a_lo(n_nodes), a_hi(n_nodes), b_lo(n_nodes), b_hi(n_nodes);
    for (int k = 0; k < n_nodes; k++) {
      int a = merge(k, 0), b = merge(k, 1);
      a_lo[k] = a < 0 ? position[-a - 1] : lo[a - 1];
      a_hi[k] = a < 0 ? position[-a - 1] : hi[a - 1];
      b_lo[k] = b < 0 ? position[-b - 1] : lo[b - 1];
      b_hi[k] = b < 0 ? position[-b - 1] : hi[b - 1];
    }

    // Per-site correlation: for every site, the correlation between its
    // dissimilarities to the other n - 1 sites and its cophenetic distances to
    // them. It needs the means site by site, so one more pass first.
    std::vector<long double> mean_ds, mean_cs, s_dc, s_dd, s_cc;
    if (detail) {
      std::vector<long double> sum_ds(n, 0), sum_cs(n, 0);
      std::vector<double> d_ref(n, 0), c_ref(n, 0);
      std::vector<char> seen_ds(n, 0), seen_cs(n, 0), same_ds(n, 1), same_cs(n, 1);
      for (int k = 0; k < n_nodes; k++) {
        double h = height[k];
        double size_a = a_hi[k] - a_lo[k] + 1, size_b = b_hi[k] - b_lo[k] + 1;
        for (int p = a_lo[k]; p <= a_hi[k]; p++) {
          int leaf = site_at[p];
          sum_cs[leaf] += size_b * h;
          track_same(seen_cs, c_ref, same_cs, leaf, h);
        }
        for (int q = b_lo[k]; q <= b_hi[k]; q++) {
          int leaf = site_at[q];
          sum_cs[leaf] += size_a * h;
          track_same(seen_cs, c_ref, same_cs, leaf, h);
        }
        for (int p = a_lo[k]; p <= a_hi[k]; p++) {
          int leaf_p = site_at[p];
          int i = row[leaf_p];
          for (int q = b_lo[k]; q <= b_hi[k]; q++) {
            int leaf_q = site_at[q];
            double dij = d(i, row[leaf_q]);
            if (ISNAN(dij)) stop("The dissimilarity matrix contains missing values.");
            sum_ds[leaf_p] += dij;
            sum_ds[leaf_q] += dij;
            track_same(seen_ds, d_ref, same_ds, leaf_p, dij);
            track_same(seen_ds, d_ref, same_ds, leaf_q, dij);
          }
        }
      }
      mean_ds.resize(n); mean_cs.resize(n);
      for (int i = 0; i < n; i++) {
        mean_ds[i] = same_ds[i] ? d_ref[i] : sum_ds[i] / (n - 1);
        mean_cs[i] = same_cs[i] ? c_ref[i] : sum_cs[i] / (n - 1);
      }
      s_dc.assign(n, 0); s_dd.assign(n, 0); s_cc.assign(n, 0);
    }

    // the deviations from the means
    long double sum_dev_dc = 0, sum_dev_d2 = 0, sum_dev_c2 = 0, sum_err2 = 0;
    for (int k = 0; k < n_nodes; k++) {
      double h = height[k];
      long double dev_c = h - mean_c;   // the same for every pair of the node
      long double node_dev_d = 0;
      if (detail) {
        // the cophenetic deviation of a site is the same for all its pairs of
        // the node, there are as many pairs as sites on the other side
        double size_a = a_hi[k] - a_lo[k] + 1, size_b = b_hi[k] - b_lo[k] + 1;
        for (int p = a_lo[k]; p <= a_hi[k]; p++) {
          int leaf = site_at[p];
          long double dc = h - mean_cs[leaf];
          s_cc[leaf] += size_b * dc * dc;
        }
        for (int q = b_lo[k]; q <= b_hi[k]; q++) {
          int leaf = site_at[q];
          long double dc = h - mean_cs[leaf];
          s_cc[leaf] += size_a * dc * dc;
        }
      }
      for (int p = a_lo[k]; p <= a_hi[k]; p++) {
        int leaf_p = site_at[p];
        int i = row[leaf_p];
        for (int q = b_lo[k]; q <= b_hi[k]; q++) {
          int leaf_q = site_at[q];
          double dij = d(i, row[leaf_q]);
          if (ISNAN(dij)) stop("The dissimilarity matrix contains missing values.");
          if (want[M_CCC]) {
            long double dev_d = dij - mean_d;
            node_dev_d += dev_d;
            sum_dev_d2 += dev_d * dev_d;
          }
          if (want[M_MSD]) {
            double err = dij - h;
            sum_err2 += err * err;
          }
          if (detail) {
            long double dd_p = dij - mean_ds[leaf_p], dc_p = h - mean_cs[leaf_p];
            long double dd_q = dij - mean_ds[leaf_q], dc_q = h - mean_cs[leaf_q];
            s_dc[leaf_p] += dd_p * dc_p;
            s_dd[leaf_p] += dd_p * dd_p;
            s_dc[leaf_q] += dd_q * dc_q;
            s_dd[leaf_q] += dd_q * dd_q;
          }
        }
      }
      sum_dev_dc += dev_c * node_dev_d;
      sum_dev_c2 += pairs[k] * dev_c * dev_c;
    }

    // ccc is NA when the dissimilarities or the heights are all equal
    if (want[M_CCC] && sum_dev_d2 > 0 && sum_dev_c2 > 0) {
      ccc = (double) (sum_dev_dc / std::sqrt(sum_dev_d2 * sum_dev_c2));
      ccc = std::min(1.0, std::max(-1.0, ccc));   // as stats::cor()
    }
    if (want[M_MSD]) msd = (double) (sum_err2 / n_pairs);

    if (detail) {
      ccc_site = NumericVector(n, NA_REAL);
      for (int i = 0; i < n; i++) {
        if (s_dd[i] > 0 && s_cc[i] > 0) {
          double r = (double) (s_dc[i] / std::sqrt(s_dd[i] * s_cc[i]));
          ccc_site[i] = std::min(1.0, std::max(-1.0, r));
        }
      }
    }
  }

  // ---- the requested metrics, in the order of the mask ------------------------
  const char* names[N_METRICS] = {"ccc", "msd", "sdr", "ac", "cc", "tb"};
  double values[N_METRICS] = {ccc, msd, sdr, ac, cc, tb};
  std::vector<double> out_values;
  std::vector<std::string> out_names;
  for (int i = 0; i < N_METRICS; i++) {
    if (want[i]) { out_values.push_back(values[i]); out_names.push_back(names[i]); }
  }
  NumericVector out(out_values.begin(), out_values.end());
  out.names() = CharacterVector(out_names.begin(), out_names.end());

  if (!detail) return List::create(_["metrics"] = out);
  return List::create(_["metrics"] = out, _["ccc_site"] = ccc_site,
                      _["first_merge"] = first_merge);
}
