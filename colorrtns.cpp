#include "colorrtns.h"

#include <algorithm>
#include <numeric>

ColoringResult greedyColoring(const Graph& g) {
  const int n = g.numVertices();
  std::vector<int> order(static_cast<size_t>(n));
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return g.degree(a) > g.degree(b);
  });

  std::vector<int> color(static_cast<size_t>(n), 0);
  int usedColors = 0;
  std::vector<int> forbidden(static_cast<size_t>(n + 1), 0);
  int stamp = 1;

  for (int v : order) {
    ++stamp;
    for (int u : g.neighbors(v)) {
      int c = color[static_cast<size_t>(u)];
      if (c > 0) forbidden[static_cast<size_t>(c)] = stamp;
    }
    int c = 1;
    while (c <= usedColors && forbidden[static_cast<size_t>(c)] == stamp) ++c;
    if (c > usedColors) usedColors = c;
    color[static_cast<size_t>(v)] = c;
  }

  ColoringResult r;
  r.color = std::move(color);
  r.numColors = usedColors;
  return r;
}

bool verifyColoring(const Graph& g, const std::vector<int>& color, int numColors) {
  if (static_cast<int>(color.size()) != g.numVertices()) return false;
  for (int v = 0; v < g.numVertices(); ++v) {
    const int cv = color[static_cast<size_t>(v)];
    if (cv < 1 || cv > numColors) return false;
    for (int u : g.neighbors(v)) {
      if (u < 0 || u >= g.numVertices()) return false;
      if (cv == color[static_cast<size_t>(u)]) return false;
    }
  }
  return true;
}