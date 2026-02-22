#include "maxclique.h"

#include <algorithm>
#include <numeric>
#include <vector>

// Simple greedy clique: repeatedly pick a highest-degree vertex among candidates.
int greedyCliqueLowerBound(const Graph& g) {
  const int n = g.numVertices();
  if (n == 0) return 0;

  std::vector<int> candidates(static_cast<size_t>(n));
  std::iota(candidates.begin(), candidates.end(), 0);

  std::vector<int> clique;
  clique.reserve(64);

  while (!candidates.empty()) {
    auto bestIt = std::max_element(candidates.begin(), candidates.end(),
                                  [&](int a, int b) { return g.degree(a) < g.degree(b); });
    int v = *bestIt;
    clique.push_back(v);

    std::vector<int> next;
    next.reserve(candidates.size());
    const auto& nbrs = g.neighbors(v);
    for (int u : candidates) {
      if (u == v) continue;
      if (std::binary_search(nbrs.begin(), nbrs.end(), u)) next.push_back(u);
    }
    candidates.swap(next);
  }

  return static_cast<int>(clique.size());
}