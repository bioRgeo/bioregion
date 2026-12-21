#ifndef BIOREGION_TREE_BLOCKS_H
#define BIOREGION_TREE_BLOCKS_H

#include <Rcpp.h>
#include <vector>

// Depth-first walk of a tree, left child first. It places the sites in a
// left-to-right order in which the sites of every node form a contiguous block:
// node k covers the positions block_lo[k] to block_hi[k], leaf j sits at
// position leaf_pos[j], and site_at gives the leaf at each position.
inline void tree_blocks(const Rcpp::IntegerMatrix& merge, std::vector<int>& block_lo,
                        std::vector<int>& block_hi, std::vector<int>& leaf_pos,
                        std::vector<int>& site_at) {
  int n_nodes = merge.nrow();
  std::vector<int> stack;
  std::vector<int> state(n_nodes, 0);   // 0: not started, 1: left done, 2: finished
  int next_pos = 0;
  stack.push_back(n_nodes - 1);         // the root is the last row
  while (!stack.empty()) {
    int k = stack.back();
    if (state[k] == 0) {
      block_lo[k] = next_pos;
      state[k] = 1;
      int a = merge(k, 0);
      if (a < 0) { leaf_pos[-a - 1] = next_pos; site_at[next_pos++] = -a - 1; }
      else stack.push_back(a - 1);
    } else if (state[k] == 1) {
      state[k] = 2;
      int b = merge(k, 1);
      if (b < 0) { leaf_pos[-b - 1] = next_pos; site_at[next_pos++] = -b - 1; }
      else stack.push_back(b - 1);
    } else {
      block_hi[k] = next_pos - 1;
      stack.pop_back();
    }
  }
  
}

#endif