#ifndef COLORRTNS_H
#define COLORRTNS_H

#include "graph.h"

#include <vector>

struct ColoringResult {
  // color[v] in [1..k], 0 means uncolored
  std::vector<int> color;
  int numColors = 0;
};

// Fast greedy coloring used as an initial upper bound.
ColoringResult greedyColoring(const Graph& g);

// Verifies that adjacent vertices have different colors and that colors are in range.
bool verifyColoring(const Graph& g, const std::vector<int>& color, int numColors);

#endif